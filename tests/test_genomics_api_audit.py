"""Audit tests for scripts/lib/genomics.py, api_client.py and constants.py.

Each fix in those files has a test here, plus tests for branches nothing else covered. Strict xfail tests pin
behaviour that looks wrong but changes what gets reported medically; they wait on an owner decision.
All data is synthetic; HTTP is mocked (no network).
"""

from __future__ import annotations

import datetime
import gzip
import json
import sys
from pathlib import Path
from typing import Any

import pysam
import pytest

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import lib.api_client as api_client  # noqa: E402
from lib.api_client import CachedAnnotationClient, format_af  # noqa: E402
from lib.constants import (  # noqa: E402
    ACMG_SF_GENES,
    AD_BS1_AF,
    BA1_COMMON_AF,
    CARRIER_AND_BLINDSPOT_GENES,
    CLINVAR_STARS,
    NOVEL_LOF_MAX_AF,
    PRIMARY_CHROMS,
    PRIMARY_CHROMS_SET,
    TARGETED_MARKERS,
)
from lib.genomics import (  # noqa: E402
    classify_clnsig,
    compute_gene_gvcf_coverage,
    derive_apoe_diplotype,
    extract_genes,
    get_reference_metadata,
    is_strong_conflicting,
    load_gencc_moi,
    load_gencode_cds,
    normalize_gt_unphased,
    parse_revstat_stars,
    reciprocal_overlap,
    record_effective_min_dp,
    resolve_gene_moi,
)


# =========================================================================== HTTP fakes


class _Resp:
    def __init__(self, status: int, payload: Any = None, bad_json: bool = False) -> None:
        self.status_code = status
        self._payload = payload
        self._bad_json = bad_json

    def json(self) -> Any:
        if self._bad_json:
            raise ValueError("not json")
        return self._payload


class _Http:
    """Replays queued responses for requests.post / requests.get and records each call and sleep."""

    def __init__(self, post: list[Any] | None = None, get: list[Any] | None = None) -> None:
        self.post_q = list(post or [])
        self.get_q = list(get or [])
        self.posts: list[dict] = []
        self.gets: list[str] = []
        self.sleeps: list[float] = []

    @staticmethod
    def _next(q: list[Any]) -> Any:
        if not q:
            raise AssertionError("unexpected HTTP call")
        item = q.pop(0)
        if isinstance(item, Exception):
            raise item
        return item

    def post(self, url, json=None, **_kw):
        self.posts.append({"url": url, "json": json})
        return self._next(self.post_q)

    def get(self, url, **_kw):
        self.gets.append(url)
        return self._next(self.get_q)

    def backoffs(self) -> list[float]:
        """Backoff sleeps only (the per-request throttle is 0 in these tests; VEP's is a fixed 0.25)."""
        return [s for s in self.sleeps if s >= 1]


@pytest.fixture
def http(monkeypatch: pytest.MonkeyPatch):
    def install(post: list[Any] | None = None, get: list[Any] | None = None) -> _Http:
        fake = _Http(post, get)
        monkeypatch.setattr(api_client.requests, "post", fake.post)
        monkeypatch.setattr(api_client.requests, "get", fake.get)
        monkeypatch.setattr(api_client.time, "sleep", fake.sleeps.append)
        return fake

    return install


def _client(tmp_path: Path, **kw: Any) -> CachedAnnotationClient:
    kw.setdefault("refresh", False)
    return CachedAnnotationClient(tmp_path / "cache" / "api.json", sleep_sec=0, **kw)


def _variant(exome: dict | None, genome: dict | None = None) -> dict:
    return {"data": {"variant": {"variant_id": "1-100-A-G", "exome": exome, "genome": genome}}}


# =========================================================================== api_client: fixes


def test_gnomad_gene_garbled_200_is_not_cached(tmp_path: Path, http) -> None:
    # A 200 whose body is not JSON used to set got_response before parsing, so an empty entry got cached
    # for the cache's whole lifetime even though no service ever answered.
    http(post=[_Resp(200, bad_json=True), _Resp(503), _Resp(503)], get=[_Resp(503)] * 3)
    client = _client(tmp_path)
    assert client.query_gnomad_gene("GENEA")["gene_name"] == ""
    assert client._cache["gnomad_genes"] == {}
    assert client._dirty is False


def test_ensembl_lookup_garbled_200_is_not_cached(tmp_path: Path, http) -> None:
    http(post=[_Resp(503)] * 3, get=[_Resp(200, bad_json=True), _Resp(503), _Resp(503)])
    client = _client(tmp_path)
    assert client.query_gnomad_gene("GENEA")["gene_name"] == ""
    assert client._cache["gnomad_genes"] == {}


def test_gnomad_gene_garbled_200_then_good_answer_is_used(tmp_path: Path, http) -> None:
    gene = {"data": {"gene": {"gene_id": "ENSG000001", "name": "gene a", "gnomad_constraint": None}}}
    fake = http(post=[_Resp(200, bad_json=True), _Resp(200, gene)])
    client = _client(tmp_path)
    assert client.query_gnomad_gene("GENEA") == {"gene_name": "gene a", "ensembl_id": "ENSG000001",
                                                 "pLI": None, "LOEUF": None}
    assert len(fake.posts) == 2 and fake.gets == []
    assert "GENEA" in client._cache["gnomad_genes"]


def test_backoff_does_not_sleep_after_the_last_attempt(tmp_path: Path, http) -> None:
    # The final failed attempt used to sleep 12 s (gnomAD variant / VEP) or 6 s (gene lookups) for nothing.
    fake = http(post=[_Resp(503)] * 4)
    assert _client(tmp_path).query_gnomad_variant("1-9-C-T")["gnomad_status"] == "api_error"
    assert fake.backoffs() == [1.5, 3.0, 6.0]

    fake = http(post=[ConnectionError("offline")] * 4)
    assert _client(tmp_path).query_gnomad_variant("1-9-C-T")["gnomad_status"] == "api_error"
    assert fake.backoffs() == [1.5, 3.0, 6.0]

    fake = http(post=[_Resp(503)] * 3, get=[ConnectionError("offline")] * 3)
    _client(tmp_path).query_gnomad_gene("GENEA")
    assert fake.backoffs() == [1.5, 3.0, 1.5, 3.0]

    fake = http(post=[_Resp(502)] * 4)
    res = _client(tmp_path).query_ensembl_vep_batch([("v1", "GENEA", "1", 100, "A", "G")])
    assert res["v1"]["vep_status"] == "api_error"
    assert fake.backoffs() == [1.5, 3.0, 6.0]


def test_backoff_still_waits_between_retries(tmp_path: Path, http) -> None:
    payload = _variant({"ac": 1, "an": 1000, "homozygote_count": 0, "populations": []})
    fake = http(post=[_Resp(429), _Resp(500), _Resp(200, payload)])
    assert _client(tmp_path).query_gnomad_variant("1-100-A-G")["gnomad_status"] == "ok"
    assert fake.backoffs() == [1.5, 3.0]


def test_gnomad_null_homozygote_count_keeps_the_af(tmp_path: Path, http) -> None:
    # A null homozygote_count used to raise TypeError, which discarded a valid AF as api_error.
    payload = _variant({"ac": 2, "an": 1000, "homozygote_count": None, "populations": []},
                       {"ac": 3, "an": 1000, "homozygote_count": 1, "populations": []})
    http(post=[_Resp(200, payload)])
    client = _client(tmp_path)
    res = client.query_gnomad_variant("1-100-A-G")
    assert res["gnomad_status"] == "ok"
    assert res["gnomad_af"] == 0.0025
    assert res["gnomad_hom"] is None  # unknown, not a made-up 0
    assert client._cache["gnomad_variants"]["1-100-A-G"]["gnomad_status"] == "ok"


def test_gnomad_missing_homozygote_key_still_counts_as_zero(tmp_path: Path, http) -> None:
    http(post=[_Resp(200, _variant({"ac": 1, "an": 100, "populations": []}))])
    res = _client(tmp_path).query_gnomad_variant("1-100-A-G")
    assert res["gnomad_status"] == "ok" and res["gnomad_hom"] == 0 and res["gnomad_source"] == "exome"


def test_gnomad_population_without_id_is_skipped(tmp_path: Path, http) -> None:
    # A population entry without an id used to raise after status was already "ok", returning an
    # uncached half-filled result.
    pops = [{"id": None, "ac": 5, "an": 500}, {"ac": 5, "an": 500}, {"id": "afr", "ac": 3, "an": 300}]
    http(post=[_Resp(200, _variant({"ac": 3, "an": 1000, "homozygote_count": 0, "populations": pops}))])
    client = _client(tmp_path)
    res = client.query_gnomad_variant("1-100-A-G")
    assert res["gnomad_popmax_pop"] == "afr" and res["gnomad_popmax_af"] == 0.01
    assert "1-100-A-G" in client._cache["gnomad_variants"]


def test_cache_without_created_at_gets_one_and_can_expire(tmp_path: Path) -> None:
    # A cache file whose _meta lacked created_at used to be loaded forever: the TTL check never ran.
    cache = tmp_path / "cache" / "api.json"
    cache.parent.mkdir()
    cache.write_text(json.dumps({
        "_meta": {"updated_at": "2020-01-01T00:00:00+00:00"},
        "gnomad_variants": {"1-100-A-G": {"gnomad_af": 0.001, "gnomad_status": "ok"}},
    }), encoding="utf-8")
    client = _client(tmp_path)
    assert "1-100-A-G" in client._cache["gnomad_variants"]  # data kept
    assert client._dirty is True
    client.save()
    meta = json.loads(cache.read_text(encoding="utf-8"))["_meta"]
    created = datetime.datetime.fromisoformat(meta["created_at"])
    assert (datetime.datetime.now(datetime.timezone.utc) - created).total_seconds() < 60

    # Once stamped, the TTL applies like any other cache
    old = (datetime.datetime.now(datetime.timezone.utc) - datetime.timedelta(days=30)).isoformat()
    data = json.loads(cache.read_text(encoding="utf-8"))
    data["_meta"]["created_at"] = old
    cache.write_text(json.dumps(data), encoding="utf-8")
    assert _client(tmp_path, max_age_days=10)._cache["gnomad_variants"] == {}


def test_cache_without_meta_block_is_stamped(tmp_path: Path) -> None:
    cache = tmp_path / "cache" / "api.json"
    cache.parent.mkdir()
    cache.write_text(json.dumps({"gnomad_genes": {"GENEA": {"gene_name": "a"}}}), encoding="utf-8")
    client = _client(tmp_path)
    assert client._cache["gnomad_genes"] == {"GENEA": {"gene_name": "a"}}
    client.save()
    assert "created_at" in json.loads(cache.read_text(encoding="utf-8"))["_meta"]


# =========================================================================== api_client: untested branches


def test_cache_with_created_at_is_not_rewritten(tmp_path: Path) -> None:
    cache = tmp_path / "cache" / "api.json"
    cache.parent.mkdir()
    now = datetime.datetime.now(datetime.timezone.utc).isoformat()
    cache.write_text(json.dumps({"_meta": {"created_at": now}, "gnomad_variants": {}}), encoding="utf-8")
    client = _client(tmp_path)
    assert client._dirty is False and client._cache["_meta"]["created_at"] == now


def test_corrupt_or_odd_cache_files_load_empty(tmp_path: Path) -> None:
    cache = tmp_path / "cache" / "api.json"
    cache.parent.mkdir()
    for text in ("{not json", "[1, 2]"):
        cache.write_text(text, encoding="utf-8")
        client = _client(tmp_path)
        assert client._cache["gnomad_variants"] == {} and client._dirty is False
    # A section of the wrong type is ignored; the others still load
    created = datetime.datetime.now(datetime.timezone.utc).isoformat()
    cache.write_text(json.dumps({"_meta": {"created_at": created}, "gnomad_variants": [],
                                 "ensembl_vep": {"v|G": {"vep_status": "ok"}}}), encoding="utf-8")
    client = _client(tmp_path)
    assert client._cache["gnomad_variants"] == {} and client._cache["ensembl_vep"] == {"v|G": {"vep_status": "ok"}}


def test_refresh_env_var_and_explicit_override(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    cache = tmp_path / "cache" / "api.json"
    cache.parent.mkdir()
    created = datetime.datetime.now(datetime.timezone.utc).isoformat()
    cache.write_text(json.dumps({"_meta": {"created_at": created},
                                 "gnomad_genes": {"GENEA": {"gene_name": "a"}}}), encoding="utf-8")
    monkeypatch.setenv("REFRESH_API_CACHE", "yes")
    refreshed = CachedAnnotationClient(cache, sleep_sec=0)
    assert refreshed._cache["gnomad_genes"] == {} and refreshed._dirty is True
    # An explicit refresh=False beats the environment
    assert "GENEA" in CachedAnnotationClient(cache, sleep_sec=0, refresh=False)._cache["gnomad_genes"]
    monkeypatch.setenv("REFRESH_API_CACHE", "0")
    assert "GENEA" in CachedAnnotationClient(cache, sleep_sec=0)._cache["gnomad_genes"]


def test_cached_api_error_variant_is_retried(tmp_path: Path, http) -> None:
    fake = http(post=[_Resp(200, _variant({"ac": 1, "an": 100, "homozygote_count": 0, "populations": []}))])
    client = _client(tmp_path)
    client._cache["gnomad_variants"]["1-100-A-G"] = {"gnomad_status": "api_error"}
    assert client.query_gnomad_variant("1-100-A-G")["gnomad_status"] == "ok"
    assert len(fake.posts) == 1


def test_gnomad_variant_garbled_200_is_api_error_and_uncached(tmp_path: Path, http) -> None:
    http(post=[_Resp(200, bad_json=True)])
    client = _client(tmp_path)
    assert client.query_gnomad_variant("1-100-A-G")["gnomad_status"] == "api_error"
    assert client._cache["gnomad_variants"] == {}


def test_gnomad_genome_only_and_small_populations(tmp_path: Path, http) -> None:
    payload = _variant(None, {"ac": 4, "an": 400, "homozygote_count": 0,
                              "populations": [{"id": "amr", "ac": 4, "an": 99}]})
    http(post=[_Resp(200, payload)])
    res = _client(tmp_path).query_gnomad_variant("1-100-A-G")
    assert res["gnomad_source"] == "genome" and res["gnomad_af"] == 0.01
    assert res["gnomad_popmax_af"] is None and res["gnomad_popmax_pop"] == ""  # no population reaches AN 100


def test_gnomad_gene_non_retryable_status_falls_back_to_ensembl(tmp_path: Path, http) -> None:
    fake = http(post=[_Resp(400)], get=[_Resp(404)])
    client = _client(tmp_path)
    assert client.query_gnomad_gene("NOSUCH")["gene_name"] == ""
    assert len(fake.posts) == 1 and len(fake.gets) == 1
    # Neither service gave a 200, so nothing is cached and the next run asks again
    assert client._cache["gnomad_genes"] == {}


def test_vep_empty_input_makes_no_call(tmp_path: Path, http) -> None:
    fake = http()
    client = _client(tmp_path)
    assert client.query_ensembl_vep_batch([]) == {}
    assert fake.posts == [] and client._dirty is False


def test_vep_retries_then_succeeds(tmp_path: Path, http) -> None:
    item = {"id": "v1", "transcript_consequences": [
        {"gene_symbol": "GENEA", "canonical": 1, "impact": "HIGH", "consequence_terms": None}]}
    fake = http(post=[ConnectionError("reset"), _Resp(429), _Resp(200, [item])])
    res = _client(tmp_path).query_ensembl_vep_batch([("v1", "GENEA", "1", 100, "A", "G")])
    assert res["v1"] == {"impact": "HIGH", "consequence": "", "hgvsc": "", "hgvsp": "", "vep_status": "ok"}
    assert len(fake.posts) == 3


def test_format_af_edges() -> None:
    assert format_af(0, "ok") == "0"
    assert format_af(0.0001, "ok") == "0.0100%"
    assert format_af(0.5, None) == "50.0000%"
    assert format_af(0.01, "api_error") == "API error"  # status wins over a stale value


# =========================================================================== genomics: fixes


def test_load_gencc_moi_blank_gene_is_not_a_gene_called_nan(tmp_path: Path) -> None:
    tsv = tmp_path / "gencc.tsv"
    tsv.write_text(
        "gene_symbol\tclassification_title\tmoi_title\tdisease_title\n"
        "\tDefinitive\tAutosomal recessive\tOrphan row\n"
        "GENEA\tStrong\t\t\n"
        "GENEB\tDefinitive\tAutosomal dominant\tDisease b\n",
        encoding="utf-8",
    )
    moi = load_gencc_moi(tsv)
    assert set(moi) == {"GENEA", "GENEB"}
    assert moi["GENEA"] == {"moi": "UNKNOWN", "mois_raw": "UNKNOWN", "gencc_diseases": ""}
    assert moi["GENEB"]["moi"] == "AD"


def test_load_gencode_cds_keeps_par_copies_apart(tmp_path: Path) -> None:
    # A gene with CDS on X and Y (pseudoautosomal copy) used to get the Y coordinates merged into its X
    # interval list, so the coverage audit fetched chrX at chrY positions.
    bed = tmp_path / "cds.bed.gz"
    with gzip.open(bed, "wt", encoding="utf-8") as fh:
        fh.write("#comment\ttrack\t1\tx\n")
        fh.write("track name=cds\n")
        fh.write("X\t1000\t1100\tPARGENE\nX\t1200\t1300\tPARGENE\nY\t5000\t5100\tPARGENE\n1\t10\t20\tGENEA\n")
    by_chrom, by_gene = load_gencode_cds(bed)
    assert by_gene["PARGENE"] == ("X", [(1000, 1100), (1200, 1300)])
    assert by_chrom["Y"] == [(5000, 5100, "PARGENE")]  # the SV/CNV overlap index keeps both copies
    assert by_gene["GENEA"] == ("1", [(10, 20)])
    assert set(by_chrom) == {"X", "Y", "1"}


# =========================================================================== genomics: untested branches


def test_parse_revstat_stars_inputs() -> None:
    assert parse_revstat_stars(None) == ("", 0)
    # pysam splits CLNREVSTAT on commas; the pieces join back into the dictionary key
    assert parse_revstat_stars(("criteria_provided", "_multiple_submitters", "_no_conflicts")) == (
        "criteria_provided,_multiple_submitters,_no_conflicts", 2)
    assert parse_revstat_stars(["reviewed_by_expert_panel"]) == ("reviewed_by_expert_panel", 3)
    assert parse_revstat_stars("some_future_status") == ("some_future_status", 0)


def test_classify_clnsig_more_inputs() -> None:
    assert classify_clnsig("") is None
    assert classify_clnsig("Pathogenic,_low_penetrance") == "PLP"
    assert classify_clnsig("Conflicting_classifications_of_pathogenicity") is None  # no detail given
    assert classify_clnsig("risk_factor") == "RISK_OR_DRUG"
    assert classify_clnsig("Benign|protective") == "RISK_OR_DRUG"
    assert classify_clnsig("Uncertain_significance") is None


def test_extract_genes_dedupes_and_trims() -> None:
    assert extract_genes("GENEA:1|GENEA:1| GENEB :2|") == ["GENEA", "GENEB"]


def test_resolve_gene_moi_edges() -> None:
    assert resolve_gene_moi([], {}, "1") == ("", "UNKNOWN", "")
    gencc = {"GENEA": {"moi": "UNKNOWN", "gencc_diseases": "Disease a"}}
    # No gene with a curated MOI: the first gene stays primary and keeps its diseases
    assert resolve_gene_moi(["GENEA", "GENEB"], gencc, "1") == ("GENEA", "UNKNOWN", "Disease a")
    # A curated MOI is never overridden by the chromosome fallback
    assert resolve_gene_moi(["GENEC"], {"GENEC": {"moi": "AR"}}, "X") == ("GENEC", "AR", "")


def test_normalize_gt_unphased_edges() -> None:
    assert normalize_gt_unphased("") == ""
    assert normalize_gt_unphased(None) == ""  # type: ignore[arg-type]
    assert normalize_gt_unphased(" 0|1 ") == "0/1"
    assert normalize_gt_unphased("2|1") == "1/2"
    assert normalize_gt_unphased(".|1") == "./1"
    assert normalize_gt_unphased("0|1|1") == "0/1/1"


def test_is_strong_conflicting_missing_field() -> None:
    assert is_strong_conflicting({}) is False
    assert is_strong_conflicting({"clnsigconf": None}) is False


def test_reciprocal_overlap_zero_length_interval() -> None:
    assert reciprocal_overlap(10, 10, 0, 100) == 0.0
    assert reciprocal_overlap(0, 10, 5, 100) == pytest.approx(5 / 95)


def test_get_reference_metadata_unreadable_clinvar_falls_back_to_mtime(tmp_path: Path) -> None:
    bad = tmp_path / "clinvar_GRCh38.vcf.gz"
    bad.write_bytes(b"this is not a vcf")
    meta = get_reference_metadata(tmp_path)
    assert meta["clinvar_date"] == datetime.date.fromtimestamp(bad.stat().st_mtime).isoformat()
    assert meta["acmg_sf_version"].endswith(f"({len(ACMG_SF_GENES)} genes)")


def _gvcf(tmp_path: Path, body: list[str]) -> Path:
    head = [
        "##fileformat=VCFv4.2",
        '##FILTER=<ID=PASS,Description="All filters passed">',
        '##FILTER=<ID=LowQual,Description="Low quality">',
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
        "##contig=<ID=1,length=10000>",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
    ]
    raw = tmp_path / "g.vcf"
    raw.write_text("\n".join(head + body) + "\n", encoding="utf-8")
    out = tmp_path / "g.vcf.gz"
    pysam.tabix_compress(str(raw), str(out), force=True)
    pysam.tabix_index(str(out), preset="vcf", force=True)
    return out


def test_effective_min_dp_with_minimal_header(tmp_path: Path) -> None:
    # A header without INFO MinDP / FORMAT MIN_DP / INFO DP used to raise ValueError("Invalid header").
    gvcf = _gvcf(tmp_path, ["1\t101\t.\tA\t<NON_REF>\t.\tPASS\tEND=150\tGT:DP\t0/0:12",
                            "1\t151\t.\tA\t<NON_REF>\t.\tPASS\tEND=160\tGT\t0/0"])
    with pysam.VariantFile(str(gvcf)) as vf:
        recs = list(vf)
    assert [record_effective_min_dp(r, next(iter(r.samples.values()))) for r in recs] == [12, 0]


def test_compute_gene_gvcf_coverage_overlaps_filters_and_empty(tmp_path: Path) -> None:
    gvcf = _gvcf(tmp_path, [
        "1\t101\t.\tA\t<NON_REF>\t.\tPASS\tEND=150\tGT:DP\t0/0:30",     # [100,150) deep, PASS
        "1\t141\t.\tA\t<NON_REF>\t.\tPASS\tEND=160\tGT:DP\t0/0:30",     # overlaps the first block
        "1\t161\t.\tA\t<NON_REF>\t.\tLowQual\tEND=180\tGT:DP\t0/0:30",  # deep but not PASS
        "1\t181\t.\tA\t<NON_REF>\t.\tPASS\tEND=190\tGT:DP\t0/0:3",      # PASS but shallow
    ])
    with pysam.VariantFile(str(gvcf)) as vf:
        cov = compute_gene_gvcf_coverage(vf, "1", [(100, 200)])
        assert cov == {"cds_bp": 100, "pct_ge_10x": 60.0, "pct_ge_1x": 90.0, "pct_0x_nocall": 10.0}
        assert compute_gene_gvcf_coverage(vf, "1", []) == {
            "cds_bp": 0, "pct_ge_10x": 0.0, "pct_ge_1x": 0.0, "pct_0x_nocall": 100.0}


# =========================================================================== constants consistency


def test_constants_are_internally_consistent() -> None:
    assert PRIMARY_CHROMS_SET == frozenset(PRIMARY_CHROMS) and len(PRIMARY_CHROMS) == 25
    assert set(CLINVAR_STARS.values()) <= {0, 1, 2, 3, 4}
    assert 0 < NOVEL_LOF_MAX_AF < AD_BS1_AF < BA1_COMMON_AF < 1
    assert set(CARRIER_AND_BLINDSPOT_GENES.values()) <= {
        "Carrier_Core", "BlindSpot_Homology", "BlindSpot_Repeat", "BlindSpot_Pseudogene", "BlindSpot_PGx"}
    for marker in TARGETED_MARKERS:
        category, gene, rsid, chrom, pos, ref, alt, desc = marker
        assert category in {"clinical", "pgx", "common_trait"}
        assert gene and desc and rsid.startswith("rs")
        assert chrom in PRIMARY_CHROMS_SET
        assert isinstance(pos, int) and pos > 0
        assert ref and alt and ref != alt and set(ref + alt) <= set("ACGT")


# =========================================================================== pinned: wait on the owner


def test_is_strong_conflicting_reads_clinvar_vcf_format() -> None:
    # ClinVar's GRCh38 VCF (2026-11-22 release) writes an underscore before each count, '|'-separated; the
    # counts here are synthetic. The underscore is optional, so the form without it counts the same.
    assert is_strong_conflicting({"clnsigconf": "Pathogenic_(2)|Uncertain_significance_(1)"}) is True
    assert is_strong_conflicting({"clnsigconf": "Pathogenic(2)|Uncertain_significance(1)"}) is True
    assert is_strong_conflicting({"clnsigconf": "Likely_pathogenic(1)|Pathogenic_(1)|Likely_benign(1)"}) is True
    assert is_strong_conflicting({"clnsigconf": "Pathogenic_(2)|Benign(1)|Likely_benign_(2)"}) is False
    assert is_strong_conflicting({"clnsigconf": "Likely_pathogenic_(1)|Uncertain_significance_(4)"}) is False


@pytest.mark.xfail(strict=True, reason=(
    "normalize_gt_unphased sorts phased alleles ('1|0' -> '0/1') but leaves an unphased '1/0' as is, so "
    "derive_apoe_diplotype reports it as Unresolved. Fixing it changes a shown APOE result: owner decision."
))
def test_unphased_reversed_heterozygote_is_normalized() -> None:
    assert normalize_gt_unphased("1/0") == "0/1"
    assert derive_apoe_diplotype("1/0", "0/0") == "ε3/ε4"
