"""Unit tests for scripts/lib helpers that no other test calls directly. All data is synthetic; HTTP is mocked."""

from __future__ import annotations

import contextlib
import datetime
import gzip
import json
import os
import sys
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import pysam
import pytest

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import lib.alignment as alignment  # noqa: E402
import lib.api_client as api_client  # noqa: E402
import lib.ugt1a1 as ugt1a1  # noqa: E402
from lib.api_client import CachedAnnotationClient  # noqa: E402
from lib.genomics import (  # noqa: E402
    get_reference_metadata,
    load_gencc_moi,
    load_gencode_cds,
    parse_info_str,
    read_sample_sex,
    record_effective_min_dp,
    record_is_pass,
)
from lib.identity import alignment_fingerprint, identity_line, load_identity_qc  # noqa: E402
from lib.pgx import hla_slots  # noqa: E402
from lib.pharmcat import phenotype_class, write_outside_calls  # noqa: E402


def _bgzip_vcf(path: Path, head: list[str], body: list[str], index: bool = True) -> Path:
    raw = path.with_suffix("")
    raw.write_text("\n".join(head + body) + "\n", encoding="utf-8")
    pysam.tabix_compress(str(raw), str(path), force=True)
    if index:
        pysam.tabix_index(str(path), preset="vcf", force=True)
    return path


# =========================================================================== lib.genomics


def test_parse_info_str() -> None:
    assert parse_info_str(None) == ""
    assert parse_info_str(("a", "b")) == "a,b"
    assert parse_info_str([1, 2.5]) == "1,2.5"
    assert parse_info_str(7) == "7"
    assert parse_info_str("x") == "x"


def test_read_sample_sex(tmp_path: Path) -> None:
    reg = tmp_path / "registry.tsv"
    reg.write_text("label\tsex\tvcf\nalpha\t f \t/x.vcf\nbeta\tM\t/y.vcf\ngamma\t\t/z.vcf\n", encoding="utf-8")
    assert read_sample_sex(reg, "alpha") == "F"
    assert read_sample_sex(reg, "beta") == "M"
    assert read_sample_sex(reg, "gamma") == ""
    assert read_sample_sex(reg, "delta") == ""
    assert read_sample_sex(tmp_path / "missing.tsv", "alpha") == ""


def test_load_gencc_moi_aggregates_per_gene(tmp_path: Path) -> None:
    rows = [
        ("GENE1", "Definitive", "Autosomal recessive", "Disease one"),
        ("GENE1", "Strong", "Autosomal dominant", "Disease two"),
        ("GENE2", "Moderate", "Autosomal dominant inheritance", "Disease three"),
        ("GENE2", "Refuted Evidence", "Autosomal recessive", "Ignored disease"),
        ("GENE3", "Limited", "X-linked recessive", ""),
        ("GENE4", "Supportive", "Semidominant", "Disease four"),
        ("GENE5", "Limited", "Unknown", "Disease five"),
        ("GENE6", "Disputed Evidence", "Autosomal dominant", "Disease six"),
        ("GENE7", "Definitive", "Mitochondrial", "Disease seven"),
        ("GENE8", "Definitive", "Y-linked inheritance", "Disease eight"),
        *[("GENE9", "Definitive", "Autosomal recessive", f"Disease 9{c}") for c in "fedcba"],
        ("", "Definitive", "Autosomal recessive", "No gene"),
    ]
    tsv = tmp_path / "gencc.tsv"
    tsv.write_text(
        "gene_symbol\tclassification_title\tmoi_title\tdisease_title\n" + "".join("\t".join(r) + "\n" for r in rows),
        encoding="utf-8",
    )
    moi = load_gencc_moi(tsv)
    assert moi["GENE1"] == {"moi": "AD/AR", "mois_raw": "AD,AR", "gencc_diseases": "Disease one; Disease two"}
    assert moi["GENE2"]["moi"] == "AD"
    assert moi["GENE2"]["gencc_diseases"] == "Disease three"
    assert moi["GENE3"] == {"moi": "XL", "mois_raw": "XL", "gencc_diseases": ""}
    assert moi["GENE4"]["moi"] == "AD/AR"
    assert moi["GENE5"] == {"moi": "UNKNOWN", "mois_raw": "UNKNOWN", "gencc_diseases": "Disease five"}
    assert "GENE6" not in moi
    assert moi["GENE7"]["moi"] == "MT"
    assert moi["GENE8"]["moi"] == "YL"
    assert moi["GENE9"]["gencc_diseases"] == "; ".join(f"Disease 9{c}" for c in "abcde")  # sorted, first five
    assert "" not in moi
    assert load_gencc_moi(tmp_path / "missing.tsv") == {}


def test_load_gencode_cds(tmp_path: Path) -> None:
    bed = tmp_path / "cds.bed.gz"
    with gzip.open(bed, "wt", encoding="utf-8") as fh:
        fh.write("1\t100\t200\tGENEA\n1\t150\t250\tGENEA\n1\t400\t450\tGENEA\n2\t10\t20\tGENEB\nshort\tline\n")
    by_chrom, by_gene = load_gencode_cds(bed)
    assert by_chrom["1"] == [(100, 200, "GENEA"), (150, 250, "GENEA"), (400, 450, "GENEA")]
    assert by_chrom["2"] == [(10, 20, "GENEB")]
    assert by_gene == {"GENEA": ("1", [(100, 250), (400, 450)]), "GENEB": ("2", [(10, 20)])}


def test_record_is_pass_and_effective_min_dp(tmp_path: Path) -> None:
    head = [
        "##fileformat=VCFv4.2",
        '##FILTER=<ID=PASS,Description="All filters passed">',
        '##FILTER=<ID=LowQual,Description="Low quality">',
        '##INFO=<ID=MinDP,Number=1,Type=Integer,Description="Min DP">',
        '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
        '##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="Min DP">',
        "##contig=<ID=1,length=10000>",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
    ]
    body = [
        "1\t10\t.\tA\t.\t.\tPASS\tMinDP=12\tGT:DP\t0/0:30",    # INFO MinDP below DP
        "1\t20\t.\tA\t.\t.\t.\t.\tGT:DP:MIN_DP\t0/0:30:8",     # FORMAT MIN_DP, FILTER '.'
        "1\t30\t.\tA\tG\t.\tLowQual\tDP=17\tGT\t0/1",          # only INFO DP
        "1\t40\t.\tA\tG\t.\tPASS\tMinDP=40\tGT:DP\t0/1:25",    # DP below MinDP
        "1\t50\t.\tA\tG\t.\tPASS\t.\tGT\t0/1",                 # no depth at all
        "1\t60\t.\tA\t.\t.\t.\tMinDP=5\tGT\t0/0",              # MinDP only
    ]
    vcf = _bgzip_vcf(tmp_path / "g.vcf.gz", head, body)
    with pysam.VariantFile(str(vcf)) as vf:
        recs = list(vf)
    samples = [next(iter(r.samples.values())) for r in recs]
    assert [record_is_pass(r) for r in recs] == [True, True, False, True, True, True]
    assert [record_effective_min_dp(r, s) for r, s in zip(recs, samples)] == [12, 8, 17, 25, 0, 5]


def test_get_reference_metadata(tmp_path: Path) -> None:
    meta = get_reference_metadata(tmp_path)
    assert meta["run_date"] == datetime.date.today().isoformat()
    assert meta["clinvar_date"] == "unknown" and meta["gencc_date"] == "unknown"
    assert meta["gencode_release"] == "v50"
    assert "genes)" in meta["acmg_sf_version"]

    head = ["##fileformat=VCFv4.2", "##contig=<ID=1,length=1000>", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"]
    plain = _bgzip_vcf(tmp_path / "clinvar_GRCh38.vcf.gz", head, [], index=False)
    ts = datetime.datetime(2024, 3, 15, 12, 0).timestamp()
    os.utime(plain, (ts, ts))
    gencc = tmp_path / "gencc_submissions.tsv"
    gencc.write_text("gene_symbol\n", encoding="utf-8")
    os.utime(gencc, (ts, ts))
    meta = get_reference_metadata(tmp_path)
    assert meta["clinvar_date"] == datetime.date.fromtimestamp(ts).isoformat()  # no fileDate -> file mtime
    assert meta["gencc_date"] == datetime.date.fromtimestamp(ts).isoformat()

    # The normalized ClinVar wins over the plain one, and its fileDate header is used
    _bgzip_vcf(tmp_path / "clinvar_GRCh38.norm.vcf.gz", [head[0], "##fileDate=20250102", *head[1:]], [], index=False)
    assert get_reference_metadata(tmp_path)["clinvar_date"] == "20250102"


# =========================================================================== lib.pgx / lib.identity / lib.pharmcat


def test_hla_slots_normalizes_ties_and_qualities() -> None:
    hla = {
        "genotypes": {"HLA-B": ["B*57:01:01", "B*44:02:01,HLA-B*44:02,B*44:03", ".", "B*99"]},
        "qualities": {"HLA-B": [31.5, 2.0]},
    }
    assert hla_slots(hla, "HLA-B") == [
        (["HLA-B*57:01"], 31.5),
        (["HLA-B*44:02", "HLA-B*44:03"], 2.0),  # duplicates collapse after normalization
    ]
    assert hla_slots({"genotypes": {"HLA-A": ["A*02:01"]}}, "HLA-A") == [(["HLA-A*02:01"], None)]  # no qualities saved
    assert hla_slots({"genotypes": None, "qualities": None}, "HLA-A") == []
    assert hla_slots({}, "HLA-C") == []


def test_alignment_fingerprint(tmp_path: Path) -> None:
    bam = tmp_path / "synthetic.bam"
    bam.write_bytes(b"x" * 123)
    os.utime(bam, (1_700_000_000, 1_700_000_000))
    assert alignment_fingerprint(bam) == {
        "alignment": "synthetic.bam",
        "alignment_target": os.path.realpath(bam),
        "size": 123,
        "mtime": 1_700_000_000,
    }


def test_load_identity_qc_and_identity_line(tmp_path: Path) -> None:
    assert load_identity_qc(tmp_path) is None
    (tmp_path / "sample_identity_qc.json").write_text("{not json", encoding="utf-8")
    unreadable = load_identity_qc(tmp_path)
    assert unreadable is not None and unreadable["status"] == "FAIL" and unreadable["unreadable"] is True
    qc = {"status": "PASS", "summary": "synthetic summary"}
    (tmp_path / "sample_identity_qc.json").write_text(json.dumps(qc), encoding="utf-8")
    assert load_identity_qc(tmp_path) == qc
    assert identity_line(qc) == "Sample identity QC: **PASS** — synthetic summary"
    assert identity_line({"status": "FAIL"}) == "Sample identity QC: **FAIL** — "
    assert identity_line(None) == "Sample identity QC: not run."
    assert identity_line({}) == "Sample identity QC: not run."


def test_write_outside_calls(tmp_path: Path) -> None:
    out = tmp_path / "outside.tsv"
    write_outside_calls(out, {"CYP2D6": "*1/*2", "CYP2C19": "*1/*1"})
    lines = out.read_text(encoding="utf-8").splitlines()
    assert lines[0].startswith("# gene\tdiplotype")
    assert lines[1:] == ["CYP2C19\t*1/*1", "CYP2D6\t*1/*2"]
    write_outside_calls(out, {})
    assert len(out.read_text(encoding="utf-8").splitlines()) == 1


@pytest.mark.parametrize(
    ("text", "cls"),
    [
        ("Ultrarapid Metabolizer", "Ultrarapid"),
        ("Rapid Metabolizer (RM)", "Rapid"),
        ("Poor Metabolizer", "Poor metabolizer"),
        ("Poor Function", "Poor function"),
        ("Likely Intermediate Metabolizer", "Intermediate"),
        ("Normal Metabolizer (AS=2.0)", "Normal metabolizer"),
        ("Decreased Function", "Decreased function"),
        ("Increased Function", "Increased function"),
        ("Normal Function", "Normal function"),
        ("Deficient", "Deficient"),
        ("Variable", "Variable"),
        ("positive", "Positive"),
        ("Negative", "Negative"),
        ("Normal", "Normal"),
        (None, None),
        ("", None),
        ("  n/a ", None),
        ("No Result", None),
        ("Indeterminate (BAM T1K)", None),
        ("Unknown/Unknown", None),
        ("Something else", None),
    ],
)
def test_phenotype_class(text: str | None, cls: str | None) -> None:
    assert phenotype_class(text) == cls


# =========================================================================== lib.ugt1a1


def test_summarize_fragments() -> None:
    s = ugt1a1.summarize_fragments([6, 6, 7, "noncanonical", "mate_conflict", 7, 6], partial_reads=3)
    assert s == {
        "counts": {6: 3, 7: 2},
        "spanning_fragments": 5,
        "noncanonical_fragments": 1,
        "mate_conflict_fragments": 1,
        "partial_reads": 3,
    }
    assert ugt1a1.summarize_fragments([])["spanning_fragments"] == 0


def test_star_and_labels() -> None:
    assert [ugt1a1.star_for_ta(n) for n in (5, 6, 7, 8, 9)] == ["*36", "*1", "*28", "*37", "TA9"]
    assert ugt1a1.ta_label([6, 7]) == "TA6/TA7 (*1/*28)"
    assert ugt1a1.ta_label([9, 9]) == "TA9/TA9 (TA9/TA9)"
    assert ugt1a1.ta_label(None) == "" and ugt1a1.ta_label([]) == ""
    assert ugt1a1.counts_label({"7": 10, 6: 12}) == "TA6 x12, TA7 x10"  # JSON round-trips keys as strings
    assert ugt1a1.counts_label(None) == ""


def test_analyze_ta_repeat(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    seen: list[tuple] = []

    def fake_counts(bam_path, has_chr=False, reference=None):
        seen.append((bam_path, has_chr, reference))
        return ugt1a1.summarize_fragments([6] * 12 + [7] * 10)

    monkeypatch.setattr(ugt1a1, "count_ta_repeats", fake_counts)
    res = ugt1a1.analyze_ta_repeat(tmp_path / "s.bam", has_chr=True)
    assert seen == [(tmp_path / "s.bam", True, None)]
    assert res["status"] == "OK"
    assert res["alleles"] == [6, 7]
    assert res["diplotype"] == "TA6/TA7 (*1/*28)"
    assert res["locus"] == f"2:{ugt1a1.UGT1A1_TA_POS} (rs3064744)"
    assert res["spanning_fragments"] == 22
    assert len(res["candidate_labels"]) == 2

    monkeypatch.setattr(ugt1a1, "count_ta_repeats", lambda *a, **k: ugt1a1.summarize_fragments([6, 6, 6]))
    low = ugt1a1.analyze_ta_repeat(tmp_path / "s.bam")
    assert low["status"] == "LOW_DEPTH"
    assert low["diplotype"] == "" and low["candidate_labels"] == []

    def boom(*_a, **_k):
        raise OSError("cannot open synthetic file")

    monkeypatch.setattr(ugt1a1, "count_ta_repeats", boom)
    assert ugt1a1.analyze_ta_repeat(tmp_path / "s.bam") == {"status": "ERROR", "error": "cannot open synthetic file"}


# =========================================================================== lib.alignment.t1k_input_bam


def _fake_alignment(contigs: list[tuple[str, int]]):
    @contextlib.contextmanager
    def opener(path, reference=None):
        yield SimpleNamespace(references=[c for c, _ in contigs], lengths=[n for _, n in contigs])

    return opener


def test_t1k_input_bam_builds_regions_and_runs_samtools(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    coord = tmp_path / "coord.fa"
    coord.write_text(">GENE1*01 6 1000 2000\nACGT\n>GENE2*01 6 50000 51000\nACGT\n>GENE3*01 9 10 20\n", encoding="utf-8")
    monkeypatch.setattr(alignment, "open_alignment", _fake_alignment([("6", 100_000), ("1", 5000), ("chrUn_x", 500)]))
    cmds: list[list[str]] = []

    def fake_run(cmd, **_kw):
        cmds.append(cmd)
        if "-o" in cmd:
            Path(cmd[cmd.index("-o") + 1]).write_bytes(b"")
        return SimpleNamespace(returncode=0, stderr="")

    monkeypatch.setattr(alignment.subprocess, "run", fake_run)
    out_dir = tmp_path / "t1k"
    final = alignment.t1k_input_bam(tmp_path / "s.cram", coord, out_dir, threads=2, samtools="fake-samtools")

    assert final == out_dir / "t1k_input.bam"
    assert (out_dir / "t1k_input_regions.bed").read_text(encoding="utf-8").splitlines() == [
        "6\t0\t3000", "6\t49000\t52000", "chrUn_x\t0\t500",
    ]
    assert [c[:2] for c in cmds] == [["fake-samtools", "view"], ["fake-samtools", "view"],
                                     ["fake-samtools", "cat"], ["fake-samtools", "index"]]
    assert "-L" in cmds[0] and "-T" not in cmds[0]
    assert cmds[1][-1] == "*"  # unmapped reads
    assert not (out_dir / "t1k_mapped.bam").exists() and not (out_dir / "t1k_unmapped.bam").exists()

    # A reference that exists is passed to samtools view
    ref = tmp_path / "ref.fa"
    ref.write_text(">1\nA\n", encoding="utf-8")
    cmds.clear()
    alignment.t1k_input_bam(tmp_path / "s.cram", coord, out_dir, reference=ref, samtools="fake-samtools")
    assert cmds[0][cmds[0].index("-T") + 1] == str(ref)


def test_t1k_input_bam_raises_on_samtools_failure(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    coord = tmp_path / "coord.fa"
    coord.write_text(">GENE1*01 6 1000 2000\n", encoding="utf-8")
    monkeypatch.setattr(alignment, "open_alignment", _fake_alignment([("6", 100_000)]))
    monkeypatch.setattr(alignment.subprocess, "run", lambda cmd, **_k: SimpleNamespace(returncode=1, stderr="synthetic failure"))
    with pytest.raises(RuntimeError, match="fake-samtools view failed.*synthetic failure"):
        alignment.t1k_input_bam(tmp_path / "s.cram", coord, tmp_path / "t1k", samtools="fake-samtools")


# =========================================================================== lib.api_client (HTTP mocked)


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
    """Replays queued responses for requests.post / requests.get and records each call."""

    def __init__(self, post: list[Any] | None = None, get: list[Any] | None = None) -> None:
        self.post_q = list(post or [])
        self.get_q = list(get or [])
        self.posts: list[dict] = []
        self.gets: list[str] = []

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


@pytest.fixture
def http(monkeypatch: pytest.MonkeyPatch):
    def install(post: list[Any] | None = None, get: list[Any] | None = None) -> _Http:
        fake = _Http(post, get)
        monkeypatch.setattr(api_client.requests, "post", fake.post)
        monkeypatch.setattr(api_client.requests, "get", fake.get)
        return fake

    monkeypatch.setattr(api_client.time, "sleep", lambda _s: None)
    return install


def _client(tmp_path: Path) -> CachedAnnotationClient:
    return CachedAnnotationClient(tmp_path / "cache" / "api.json", sleep_sec=0, refresh=False)


def _variant_payload() -> dict:
    return {"data": {"variant": {
        "variant_id": "1-100-A-G",
        "exome": {"ac": 10, "an": 1000, "homozygote_count": 1, "populations": [
            {"id": "nfe", "ac": 8, "an": 600},
            {"id": "afr", "ac": 2, "an": 400},
            {"id": "XX", "ac": 9, "an": 500},       # sex strata are skipped
            {"id": "nfe_swe", "ac": 5, "an": 100},  # sub-populations are skipped
        ]},
        "genome": {"ac": 5, "an": 500, "homozygote_count": 0, "populations": [
            {"id": "nfe", "ac": 4, "an": 300},
            {"id": "ami", "ac": 5, "an": 50},       # too few alleles for popmax
        ]},
    }}}


def test_gnomad_variant_ok_popmax_and_cache(tmp_path: Path, http) -> None:
    fake = http(post=[_Resp(200, _variant_payload())])
    client = _client(tmp_path)
    res = client.query_gnomad_variant("1-100-A-G")
    assert res == {
        "gnomad_af": 0.01,
        "gnomad_popmax_af": round(12 / 900, 6),
        "gnomad_popmax_pop": "nfe",
        "gnomad_hom": 1,
        "gnomad_source": "exome+genome",
        "gnomad_status": "ok",
    }
    assert fake.posts[0]["json"]["variables"] == {"variantId": "1-100-A-G", "datasetId": "gnomad_r4"}
    assert client.query_gnomad_variant("1-100-A-G") == res  # served from cache, no second call
    assert len(fake.posts) == 1

    client.save()
    saved = json.loads((tmp_path / "cache" / "api.json").read_text(encoding="utf-8"))
    assert saved["gnomad_variants"]["1-100-A-G"]["gnomad_status"] == "ok"
    reloaded = _client(tmp_path)
    assert reloaded.query_gnomad_variant("1-100-A-G") == res


def test_gnomad_variant_mt_is_not_queried(tmp_path: Path, http) -> None:
    http()
    assert _client(tmp_path).query_gnomad_variant("MT-100-A-G")["gnomad_status"] == "not_applicable"


def test_gnomad_variant_not_found_is_cached_as_absent(tmp_path: Path, http) -> None:
    http(post=[_Resp(200, {"errors": [{"message": "Variant not found"}], "data": {"variant": None}})])
    client = _client(tmp_path)
    assert client.query_gnomad_variant("1-5-C-T")["gnomad_status"] == "absent"
    assert client._cache["gnomad_variants"]["1-5-C-T"]["gnomad_status"] == "absent"


def test_gnomad_variant_not_found_with_null_data(tmp_path: Path, http) -> None:
    # GraphQL may send "data": null next to the error; that used to raise AttributeError and read as api_error
    http(post=[_Resp(200, {"errors": [{"message": "Variant not found"}], "data": None})])
    assert _client(tmp_path).query_gnomad_variant("1-5-C-T")["gnomad_status"] == "absent"


def test_gnomad_variant_other_graphql_error_is_not_cached(tmp_path: Path, http) -> None:
    http(post=[_Resp(200, {"errors": [{"message": "Internal error"}], "data": {"variant": None}})])
    client = _client(tmp_path)
    assert client.query_gnomad_variant("1-5-C-T")["gnomad_status"] == "api_error"
    assert client._cache["gnomad_variants"] == {}


def test_gnomad_variant_zero_an_and_null_variant(tmp_path: Path, http) -> None:
    zero = {"data": {"variant": {"exome": {"ac": 0, "an": 0, "populations": []}, "genome": None}}}
    http(post=[_Resp(200, zero), _Resp(200, {"data": {"variant": None}})])
    client = _client(tmp_path)
    r1 = client.query_gnomad_variant("1-6-C-T")
    assert r1["gnomad_status"] == "absent" and r1["gnomad_af"] is None
    assert client.query_gnomad_variant("1-7-C-T")["gnomad_status"] == "absent"


def test_gnomad_variant_retries_then_gives_up(tmp_path: Path, http) -> None:
    fake = http(post=[_Resp(429), _Resp(200, _variant_payload())])
    assert _client(tmp_path).query_gnomad_variant("1-100-A-G")["gnomad_status"] == "ok"
    assert len(fake.posts) == 2

    fake = http(post=[_Resp(404)])
    client = _client(tmp_path)
    assert client.query_gnomad_variant("1-8-C-T")["gnomad_status"] == "api_error"
    assert client._cache["gnomad_variants"] == {}

    fake = http(post=[ConnectionError("offline")] * 4)
    assert _client(tmp_path).query_gnomad_variant("1-9-C-T")["gnomad_status"] == "api_error"
    assert len(fake.posts) == 4


def test_gnomad_gene_constraint_and_ensembl_fallback(tmp_path: Path, http) -> None:
    gene = {"data": {"gene": {"symbol": "GENEA", "gene_id": "ENSG000001", "name": "gene a",
                              "gnomad_constraint": {"pLI": 0.98765, "oe_lof_upper": 0.12345}}}}
    fake = http(
        post=[_Resp(200, gene), _Resp(200, {"data": {"gene": None}})],
        get=[_Resp(200, {"id": "ENSG000002", "description": "gene b [Source:HGNC Symbol;Acc:HGNC:1]"})],
    )
    client = _client(tmp_path)
    assert client.query_gnomad_gene("GENEA") == {"gene_name": "gene a", "ensembl_id": "ENSG000001",
                                                 "pLI": 0.988, "LOEUF": 0.123}
    assert client.query_gnomad_gene("GENEA")["pLI"] == 0.988  # cached
    assert client.query_gnomad_gene("GENEB") == {"gene_name": "gene b", "ensembl_id": "ENSG000002",
                                                 "pLI": None, "LOEUF": None}
    assert fake.gets[0].endswith("/lookup/symbol/homo_sapiens/GENEB")
    assert len(fake.posts) == 2
    assert client.query_gnomad_gene("") == {"gene_name": "", "ensembl_id": "", "pLI": None, "LOEUF": None}


def test_gnomad_gene_total_failure_is_not_cached(tmp_path: Path, http) -> None:
    http(post=[_Resp(503)] * 3, get=[_Resp(503)] * 3)
    client = _client(tmp_path)
    assert client.query_gnomad_gene("GENEC")["gene_name"] == ""
    assert client._cache["gnomad_genes"] == {}


def test_vep_batch_picks_canonical_target_transcript(tmp_path: Path, http) -> None:
    payload = [
        {"id": "v1", "transcript_consequences": [
            {"gene_symbol": "OTHER", "canonical": 1, "impact": "LOW", "consequence_terms": ["intron_variant"]},
            {"gene_symbol": "GENEA", "impact": "MODERATE", "consequence_terms": ["missense_variant"],
             "hgvsc": "T2:c.2A>G", "hgvsp": "P2:p.X"},
            {"gene_symbol": "GENEA", "canonical": 1, "impact": "HIGH",
             "consequence_terms": ["stop_gained", "splice_region_variant"], "hgvsc": "T1:c.1A>G", "hgvsp": "P1:p.Y"},
        ]},
        {"id": "v2", "transcript_consequences": [
            {"gene_symbol": "GENEB", "impact": "MODIFIER", "consequence_terms": ["intron_variant"]},
        ]},
        {"id": "v4", "transcript_consequences": [{"gene_symbol": "OTHER", "impact": "LOW"}]},
    ]
    fake = http(post=[_Resp(200, payload)])
    client = _client(tmp_path)
    client._cache["ensembl_vep"]["v0|GENEZ"] = {"impact": "LOW", "consequence": "synonymous_variant",
                                               "hgvsc": "", "hgvsp": ""}
    res = client.query_ensembl_vep_batch([
        ("v0", "GENEZ", "1", 50, "A", "G"),
        ("v1", "GENEA", "1", 100, "A", "G"),
        ("v2", "GENEB", "1", 200, "C", "T"),
        ("v3", "GENEC", "1", 300, "G", "A"),
        ("v4", "GENED", "1", 400, "T", "C"),
    ])
    assert fake.posts[0]["json"]["variants"] == [
        "1 100 v1 A G . . .", "1 200 v2 C T . . .", "1 300 v3 G A . . .", "1 400 v4 T C . . .",
    ]
    assert res["v0"]["vep_status"] == "ok" and res["v0"]["consequence"] == "synonymous_variant"  # cache hit
    assert res["v1"] == {"impact": "HIGH", "consequence": "stop_gained,splice_region_variant",
                         "hgvsc": "T1:c.1A>G", "hgvsp": "P1:p.Y", "vep_status": "ok"}
    assert res["v2"]["impact"] == "MODIFIER" and res["v2"]["hgvsc"] == ""
    # VEP left v3 out of its reply: not checked (api_error), never an "ok" with empty impact (W-29)
    assert res["v3"] == {"impact": "", "consequence": "", "hgvsc": "", "hgvsp": "", "vep_status": "api_error"}
    assert res["v4"]["impact"] == ""  # only another gene's transcripts
    assert set(client._cache["ensembl_vep"]) == {"v0|GENEZ", "v1|GENEA", "v2|GENEB", "v4|GENED"}


def test_vep_batch_errors_and_batching(tmp_path: Path, http) -> None:
    variants = [(f"v{i}", "GENEA", "1", 1000 + i, "A", "G") for i in range(101)]
    fake = http(post=[_Resp(400), _Resp(200, bad_json=True)])
    client = _client(tmp_path)
    res = client.query_ensembl_vep_batch(variants)
    assert len(fake.posts) == 2  # 100 + 1
    assert len(fake.posts[0]["json"]["variants"]) == 100
    assert {r["vep_status"] for r in res.values()} == {"api_error"}
    assert len(res) == 101
    assert client._cache["ensembl_vep"] == {}

    # A cached api_error is retried rather than reused
    client._cache["ensembl_vep"]["v0|GENEA"] = {"vep_status": "api_error"}
    fake = http(post=[_Resp(200, [])])
    # The reply is empty, so VEP left v0 out: still api_error (W-29), but the call itself shows it was retried
    assert client.query_ensembl_vep_batch(variants[:1])["v0"]["vep_status"] == "api_error"
    assert len(fake.posts) == 1


def test_save_only_writes_when_dirty(tmp_path: Path) -> None:
    client = _client(tmp_path)
    client.save()
    assert not (tmp_path / "cache" / "api.json").exists()
    client._dirty = True
    client.save()
    assert (tmp_path / "cache" / "api.json").exists()
    assert client._dirty is False
