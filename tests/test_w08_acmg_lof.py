"""W-08: Step 5's unreported ACMG loss-of-function list follows ACMG's biallelic-only genes.

- In a gene ACMG reports only when biallelic (MUTYH here), one heterozygous LoF candidate is a carrier candidate:
  it leaves section 2b and `novel_acmg_lof` (which Step 8 counts as medically actionable) and shows in section 4.
- Two hits in that gene (two LoF candidates, a homozygous call, or a clean ClinVar P/LP call) stay in section 2b.
- HFE is never scanned: ACMG reports it only for p.C282Y homozygotes.

Every VCF/BED is built in tmp_path from made-up positions; the annotation API is a fake, so nothing touches the network.
"""

from __future__ import annotations

import gzip
import importlib.util
import json
import sys
from pathlib import Path
from typing import Any

import pysam
import pytest

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))


def _load_script_module(filename: str, mod_name: str):
    spec = importlib.util.spec_from_file_location(mod_name, SCRIPT_DIR / filename)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


step5 = _load_script_module("05_annotate_candidates.py", "step05_w08_under_test")
step8 = _load_script_module("08_couple_carrier_screen.py", "step08_w08_under_test")

_HEADER = [
    "##fileformat=VCFv4.2",
    '##FILTER=<ID=PASS,Description="All filters passed">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
    '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">',
    "##contig=<ID=1,length=100000>",
    "##contig=<ID=6,length=100000>",
]
_FMT = "GT:DP:GQ:AD"
_HET = "0/1:30:99:15,15"
_HOM = "1/1:30:99:0,30"

# BED is 0-based half-open; the synthetic CDS blocks cover 1-based 1001-1100 (MUTYH), 3001-3100 (BRCA1), 6:5001-5100 (HFE)
_CDS = [("1", 1000, 1100, "MUTYH"), ("1", 3000, 3100, "BRCA1"), ("6", 5000, 5100, "HFE")]


def _write_vcf(path: Path, body: list[str]) -> Path:
    raw = path.with_suffix("")
    cols = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1"
    raw.write_text("\n".join([*_HEADER, cols, *body]) + "\n", encoding="utf-8")
    pysam.tabix_compress(str(raw), str(path), force=True)
    pysam.tabix_index(str(path), preset="vcf", force=True)
    raw.unlink()
    return path


def _write_cds_bed(path: Path) -> Path:
    with gzip.open(path, "wt", encoding="utf-8") as f:
        for chrom, start, end, gene in _CDS:
            f.write(f"{chrom}\t{start}\t{end}\t{gene}\n")
    return path


def _call(chrom: str, pos: int, fmt_values: str = _HET) -> str:
    return f"{chrom}\t{pos}\t.\tC\tT\t50\tPASS\t.\t{_FMT}\t{fmt_values}"


class FakeAnnotationClient:
    """Every call is rare (absent from gnomAD) and HIGH impact; records what VEP was asked."""

    instances: list["FakeAnnotationClient"] = []

    def __init__(self, cache_path: Path | None = None, refresh: bool | None = None) -> None:
        self.vep_calls: list[tuple[str, str, str, int, str, str]] = []
        FakeAnnotationClient.instances.append(self)

    def query_gnomad_variant(self, variant_id: str) -> dict[str, Any]:
        return {"gnomad_af": None, "gnomad_popmax_af": None, "gnomad_popmax_pop": "", "gnomad_hom": None,
                "gnomad_status": "absent"}

    def query_gnomad_gene(self, gene_symbol: str) -> dict[str, Any]:
        return {"gene_name": gene_symbol, "ensembl_id": "ENSG_SYN", "pLI": 0.5, "LOEUF": 0.9}

    def query_ensembl_vep_batch(self, variants: list[tuple[str, str, str, int, str, str]]) -> dict[str, dict[str, Any]]:
        self.vep_calls.extend(variants)
        return {v[0]: {"impact": "HIGH", "consequence": "stop_gained", "hgvsc": "c.1C>T", "hgvsp": "p.Syn1Ter",
                       "vep_status": "ok"} for v in variants}

    def save(self) -> None:
        pass


# ---------------------------------------------------------------- the scan itself

def test_scan_never_lists_hfe(tmp_path: Path) -> None:
    personal = _write_vcf(tmp_path / "personal.vcf.gz", [_call("1", 3050), _call("6", 5050, _HOM)])
    api = FakeAnnotationClient()

    novel = step5.scan_novel_acmg_lof(personal, _write_cds_bed(tmp_path / "cds.bed.gz"), set(), api)

    assert [r["gene"] for r in novel] == ["BRCA1"]
    assert all(v[1] != "HFE" for v in api.vep_calls)  # HFE is not even sent to VEP
    assert "HFE" not in step5.LOF_SCAN_GENES
    assert set(step5.LOF_SCAN_GENES) == step5.ACMG_SF_GENES - {"HFE"}


# ---------------------------------------------------------------- split_biallelic_lofs

def _lof(gene: str, pos: int, gt: str = "0/1") -> dict[str, Any]:
    return {"gene": gene, "variant_id": f"1-{pos}-C-T", "chrom": "1", "pos": pos, "ref": "C", "alt": "T", "gt": gt}


def _vids(rows: list[dict[str, Any]]) -> list[str]:
    return [r["variant_id"] for r in rows]


def test_one_het_in_a_biallelic_gene_is_a_carrier_candidate() -> None:
    reportable, carriers = step5.split_biallelic_lofs([_lof("MUTYH", 1050)], [])
    assert reportable == [] and _vids(carriers) == ["1-1050-C-T"]


def test_two_hets_in_a_biallelic_gene_stay_reportable() -> None:
    reportable, carriers = step5.split_biallelic_lofs([_lof("MUTYH", 1050), _lof("MUTYH", 1070)], [])
    assert _vids(reportable) == ["1-1050-C-T", "1-1070-C-T"] and carriers == []


@pytest.mark.parametrize("gt", ["1/1", "1|1", "1/2"])
def test_a_biallelic_call_stays_reportable(gt: str) -> None:
    reportable, carriers = step5.split_biallelic_lofs([_lof("MUTYH", 1050, gt)], [])
    assert _vids(reportable) == ["1-1050-C-T"] and carriers == []


def test_a_clean_clinvar_plp_call_in_the_gene_is_the_second_hit() -> None:
    plp = [{"gene": "MUTYH", "variant_id": "1-1090-G-A", "artifact_flag": "OK"}]
    reportable, carriers = step5.split_biallelic_lofs([_lof("MUTYH", 1050)], plp)
    assert _vids(reportable) == ["1-1050-C-T"] and carriers == []


def test_an_artifact_flagged_plp_call_is_not_a_second_hit() -> None:
    plp = [{"gene": "MUTYH", "variant_id": "1-1090-G-A", "artifact_flag": "LIKELY_ARTIFACT_OR_COMMON"},
           {"gene": "GENEA", "variant_id": "1-9000-G-A", "artifact_flag": "OK"}]
    reportable, carriers = step5.split_biallelic_lofs([_lof("MUTYH", 1050)], plp)
    assert reportable == [] and _vids(carriers) == ["1-1050-C-T"]


@pytest.mark.parametrize("conflicting", [
    {"primary_bucket": "conflicting_plp"},
    {"clinvar_category": "CONFLICTING_PLP"},
])
def test_a_conflicting_clinvar_call_is_not_a_second_hit(conflicting: dict[str, Any]) -> None:
    plp = [{"gene": "MUTYH", "variant_id": "1-1090-G-A", "artifact_flag": "OK", **conflicting}]
    reportable, carriers = step5.split_biallelic_lofs([_lof("MUTYH", 1050)], plp)
    assert reportable == [] and _vids(carriers) == ["1-1050-C-T"]


def test_one_het_in_a_dominant_acmg_gene_stays_reportable() -> None:
    reportable, carriers = step5.split_biallelic_lofs([_lof("BRCA1", 3050)], [])
    assert _vids(reportable) == ["1-3050-C-T"] and carriers == []


# ---------------------------------------------------------------- main() end to end, and what Step 8 reads

def _raw_summary() -> dict[str, Any]:
    return {
        "sample": "sample_a",
        "reference_metadata": {"run_date": "2026-01-01", "clinvar_date": "20260101", "gencc_date": "2026-01-01",
                               "gencode_release": "v46", "acmg_sf_version": "v3.3 (84 genes)"},
        "personal_stats": {"total_variant_records": 100},
        "counts": {"incidental_ad_acmg": 0, "hom_hemi_comphet": 0, "carrier_ar_xl": 0, "plp_unknown_moi": 0,
                   "conflicting_plp": 0, "risk_or_drug": 0},
        "buckets": {"incidental_ad_acmg": [], "hom_hemi_comphet": [], "carrier_ar_xl": [], "plp_unknown_moi": [],
                    "conflicting_plp": [], "risk_or_drug": []},
        "cnv_sv_overlaps": [],
    }


def _run_main(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, body: list[str], conflicting: list[dict[str, Any]] | None = None,
) -> tuple[dict[str, Any], str, Path]:
    sample = "sample_a"
    raw = _raw_summary()
    raw["buckets"]["conflicting_plp"] = conflicting or []
    ref_dir = tmp_path / "data" / "reference"
    reports = tmp_path / "results" / "reports" / sample
    proc = tmp_path / "data" / "processed" / sample
    for d in (ref_dir, reports, proc):
        d.mkdir(parents=True)
    (reports / "carrier_screen_raw.json").write_text(json.dumps(raw), encoding="utf-8")
    _write_vcf(proc / "snp_indel.variants.norm.vcf.gz", body)
    _write_cds_bed(ref_dir / "gencode.v46.cds.nochr.bed.gz")
    monkeypatch.setattr(step5, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(step5, "REFERENCE_DIR", ref_dir)
    monkeypatch.setattr(step5, "CachedAnnotationClient", FakeAnnotationClient)
    monkeypatch.setattr(sys, "argv", ["05_annotate_candidates.py", "--sample", sample])

    step5.main()

    enriched = reports / "carrier_screen_enriched.json"
    md = (reports / "carrier_screening_report.md").read_text(encoding="utf-8")
    return json.loads(enriched.read_text(encoding="utf-8")), md, enriched


def _section(md: str, start: str, end: str) -> str:
    return md.split(start)[1].split(end)[0]


def test_main_moves_one_mutyh_hit_to_the_carrier_section(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    data, md, enriched = _run_main(tmp_path, monkeypatch, [_call("1", 1050), _call("6", 5050, _HOM)])

    assert data["novel_acmg_lof"] == []
    assert _vids(data["novel_acmg_lof_carrier"]) == ["1-1050-C-T"]
    sec2b = _section(md, "### 2b.", "## 3.")
    sec4 = _section(md, "## 4.", "## 5.")
    assert "MUTYH" not in sec2b and "_None identified._" in sec2b
    assert (
        "- Possible carrier: one rare high-impact variant in **MUTYH** (ACMG reports this gene only when two "
        "variants are found): `1:1050 C>T` `0/1`, stop_gained, p.Syn1Ter, gnomAD v4 AF "
    ) in sec4
    assert "HFE" not in md
    assert "Unreported rare `HIGH`-impact LoF variants in ACMG SF v3.3 genes:** 0" in md

    # Step 8 reads novel_acmg_lof as its medically actionable LoF list: the carrier candidate is not in it
    _, _, step8_lofs = step8.collect_partner_clinical_hits(enriched)
    assert step8_lofs == []


def test_main_keeps_two_mutyh_hits_in_section_2b(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    data, md, enriched = _run_main(tmp_path, monkeypatch, [_call("1", 1050), _call("1", 1070), _call("6", 5050, _HOM)])

    assert _vids(data["novel_acmg_lof"]) == ["1-1050-C-T", "1-1070-C-T"]
    assert data["novel_acmg_lof_carrier"] == []
    sec2b = _section(md, "### 2b.", "## 3.")
    assert sec2b.count("| **MUTYH** |") == 2
    assert "Possible carrier" not in md and "HFE" not in md
    _, _, step8_lofs = step8.collect_partner_clinical_hits(enriched)
    assert _vids(step8_lofs) == ["1-1050-C-T", "1-1070-C-T"]


def test_main_a_conflicting_clinvar_call_in_mutyh_leaves_the_lof_a_carrier_candidate(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
) -> None:
    conflicting = {
        "gene": "MUTYH", "variant_id": "1-1090-C-T", "chrom": "1", "pos": 1090, "ref": "C", "alt": "T", "rsid": ".",
        "gt": "0/1", "zygosity": "HET", "qc_tier": "HIGH", "dp": 30, "gq": 99, "ab": 0.5,
        "clnsig": "Conflicting_classifications_of_pathogenicity", "clinvar_stars": 1, "clinvar_category":
        "CONFLICTING_PLP", "moi": "AR", "clndn": "Synthetic_disorder", "acmg_sf": True,
    }
    data, md, enriched = _run_main(tmp_path, monkeypatch, [_call("1", 1050), _call("1", 1090)], [conflicting])

    # The conflicting call is not scanned as a novel LoF and does not count as the second MUTYH hit
    assert data["novel_acmg_lof"] == []
    assert _vids(data["novel_acmg_lof_carrier"]) == ["1-1050-C-T"]
    assert "MUTYH" not in _section(md, "### 2b.", "## 3.")
    assert "Possible carrier: one rare high-impact variant in **MUTYH**" in _section(md, "## 4.", "## 5.")
    _, _, step8_lofs = step8.collect_partner_clinical_hits(enriched)
    assert step8_lofs == []
