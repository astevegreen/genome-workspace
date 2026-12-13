"""F-10 (D-11): Step 5 lists an unreported LoF in section 2b only where loss of function is the gene's known mechanism.

- Section 2b keeps genes with ClinGen haploinsufficiency score 3 (BRCA1 here); TTN only in exons with PSI >= 90%.
- ACMG's biallelic-only genes (MUTYH) keep W-08's two-hit rule.
- Every other rare HIGH-impact variant (MYH7, a low-PSI TTN exon) goes to the appendix, which is not counted as a
  finding: not in `novel_acmg_lof` (Step 8's medically actionable list) and not in the bottom line's section 2 count.

Gene-level facts (ClinGen HI scores, TTN exon coordinates) come from the vendored `lib/lof_mechanism.py`. Every
VCF/BED is built in tmp_path from made-up calls; the annotation API is a fake, so nothing touches the network.
"""

from __future__ import annotations

import gzip
import importlib.util
import json
import re
import sys
from pathlib import Path
from typing import Any

import pysam
import pytest

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from lib import lof_mechanism  # noqa: E402
from lib.constants import ACMG_SF_GENES  # noqa: E402


def _load_script_module(filename: str, mod_name: str):
    spec = importlib.util.spec_from_file_location(mod_name, SCRIPT_DIR / filename)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


step5 = _load_script_module("05_annotate_candidates.py", "step05_f10_under_test")
step8 = _load_script_module("08_couple_carrier_screen.py", "step08_f10_under_test")

# TTN exon 2 (PSI 100) and exon 45 (PSI 1), GRCh38 1-based, from the vendored table's source
_TTN_EX2 = (178804552, 178804655)
_TTN_EX45 = (178757542, 178757916)

_HEADER = [
    "##fileformat=VCFv4.2",
    '##FILTER=<ID=PASS,Description="All filters passed">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
    '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">',
    "##contig=<ID=1,length=100000>",
    "##contig=<ID=2,length=242193529>",
]
_FMT = "GT:DP:GQ:AD"
_HET = "0/1:30:99:15,15"

# BED is 0-based half-open
_CDS = [
    ("1", 1000, 1100, "MUTYH"), ("1", 3000, 3100, "BRCA1"), ("1", 5000, 5100, "MYH7"),
    ("2", _TTN_EX45[0] - 1, _TTN_EX45[1], "TTN"), ("2", _TTN_EX2[0] - 1, _TTN_EX2[1], "TTN"),
]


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


def _call(chrom: str, pos: int) -> str:
    return f"{chrom}\t{pos}\t.\tC\tT\t50\tPASS\t.\t{_FMT}\t{_HET}"


class FakeAnnotationClient:
    """Every call is rare (absent from gnomAD) and HIGH impact."""

    def __init__(self, cache_path: Path | None = None, refresh: bool | None = None) -> None:
        pass

    def query_gnomad_variant(self, variant_id: str) -> dict[str, Any]:
        return {"gnomad_af": None, "gnomad_popmax_af": None, "gnomad_popmax_pop": "", "gnomad_hom": None,
                "gnomad_status": "absent"}

    def query_gnomad_gene(self, gene_symbol: str) -> dict[str, Any]:
        return {"gene_name": gene_symbol, "ensembl_id": "ENSG_SYN", "pLI": 0.5, "LOEUF": 0.9}

    def query_ensembl_vep_batch(self, variants: list[tuple[str, str, str, int, str, str]]) -> dict[str, dict[str, Any]]:
        return {v[0]: {"impact": "HIGH", "consequence": "stop_gained", "hgvsc": "c.1C>T", "hgvsp": "p.Syn1Ter",
                       "vep_status": "ok"} for v in variants}

    def save(self) -> None:
        pass


def _lof(gene: str, pos: int, chrom: str = "1") -> dict[str, Any]:
    return {"gene": gene, "variant_id": f"{chrom}-{pos}-C-T", "chrom": chrom, "pos": pos, "ref": "C", "alt": "T",
            "gt": "0/1"}


def _vids(rows: list[dict[str, Any]]) -> list[str]:
    return sorted(r["variant_id"] for r in rows)


# ---------------------------------------------------------------- the vendored table

def test_vendored_hi_scores_cover_only_acmg_genes_and_carry_a_retrieval_date() -> None:
    assert set(lof_mechanism.CLINGEN_HI_SCORES) <= ACMG_SF_GENES
    assert set(lof_mechanism.CLINGEN_HI_SCORES.values()) <= {"0", "1", "2", "3", "30", "40"}
    assert lof_mechanism.LOF_MECHANISM_GENES == {
        g for g, s in lof_mechanism.CLINGEN_HI_SCORES.items() if s == "3"} - set(lof_mechanism.LOF_MECHANISM_EXCEPTIONS)
    for date in (lof_mechanism.CLINGEN_HI_RETRIEVED, lof_mechanism.TTN_PSI_RETRIEVED):
        assert re.fullmatch(r"\d{4}-\d{2}-\d{2}", date)


def test_vendored_ttn_exons_are_ordered_disjoint_and_above_the_psi_cut() -> None:
    exons = lof_mechanism.TTN_PSI_EXONS
    assert exons and all(start <= end and psi >= lof_mechanism.TTN_PSI_MIN for _, start, end, psi in exons)
    # TTN is on the minus strand: LRG exon numbers rise as coordinates fall
    assert [e[0] for e in exons] == sorted(e[0] for e in exons)
    assert all(nxt[2] < cur[1] for cur, nxt in zip(exons, exons[1:]))


# ---------------------------------------------------------------- lof_mechanism_reason

def test_reason_none_for_a_haploinsufficient_gene() -> None:
    assert lof_mechanism.lof_mechanism_reason("BRCA1", 3050) is None


def test_apob_goes_to_the_appendix_with_its_reason() -> None:
    # ClinGen scores APOB HI 3, but for low cholesterol; ACMG lists it for high cholesterol (owner decision, 12 Dec)
    assert lof_mechanism.CLINGEN_HI_SCORES["APOB"] == "3"
    assert "APOB" not in lof_mechanism.LOF_MECHANISM_GENES
    reason = lof_mechanism.lof_mechanism_reason("APOB", 5050)
    assert reason is not None and "hypobetalipoproteinemia" in reason


def test_reason_names_the_hi_score_or_its_absence() -> None:
    assert lof_mechanism.lof_mechanism_reason("MYH7", 5050) == "ClinGen HI score 0"
    assert lof_mechanism.lof_mechanism_reason("DES", 5050) == "not curated by ClinGen"


def test_ttn_counts_only_psi_exons_and_their_splice_sites() -> None:
    start, end = _TTN_EX2
    assert lof_mechanism.ttn_psi_exon(start + 10) == 2
    assert lof_mechanism.lof_mechanism_reason("TTN", start - 2) is None
    assert lof_mechanism.lof_mechanism_reason("TTN", end + 2) is None
    assert lof_mechanism.lof_mechanism_reason("TTN", end + 3) == "TTN: not in an exon with PSI ≥ 90%"
    assert lof_mechanism.lof_mechanism_reason("TTN", _TTN_EX45[0] + 50) == "TTN: not in an exon with PSI ≥ 90%"


# ---------------------------------------------------------------- split_lof_mechanism

def test_split_keeps_hi3_and_biallelic_genes_and_moves_the_rest() -> None:
    listed, other = step5.split_lof_mechanism([
        _lof("BRCA1", 3050), _lof("MUTYH", 1050), _lof("MUTYH", 1070), _lof("MYH7", 5050),
        _lof("TTN", _TTN_EX2[0] + 10, "2"), _lof("TTN", _TTN_EX45[0] + 50, "2"),
    ])
    assert [(r["gene"], r["pos"]) for r in listed] == [
        ("BRCA1", 3050), ("MUTYH", 1050), ("MUTYH", 1070), ("TTN", _TTN_EX2[0] + 10),
    ]
    assert [(r["gene"], r["mechanism_reason"]) for r in other] == [
        ("MYH7", "ClinGen HI score 0"), ("TTN", "TTN: not in an exon with PSI ≥ 90%"),
    ]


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


def _run_main(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, body: list[str]) -> tuple[dict[str, Any], str, Path]:
    sample = "sample_a"
    ref_dir = tmp_path / "data" / "reference"
    reports = tmp_path / "results" / "reports" / sample
    proc = tmp_path / "data" / "processed" / sample
    for d in (ref_dir, reports, proc):
        d.mkdir(parents=True)
    (reports / "carrier_screen_raw.json").write_text(json.dumps(_raw_summary()), encoding="utf-8")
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


def test_main_lists_mechanism_genes_in_2b_and_the_rest_in_the_appendix(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
) -> None:
    ttn_psi, ttn_low = _TTN_EX2[0] + 10, _TTN_EX45[0] + 50
    data, md, enriched = _run_main(
        tmp_path, monkeypatch, [_call("1", 3050), _call("1", 5050), _call("2", ttn_low), _call("2", ttn_psi)],
    )

    assert _vids(data["novel_acmg_lof"]) == ["1-3050-C-T", f"2-{ttn_psi}-C-T"]
    assert _vids(data["novel_acmg_lof_other"]) == ["1-5050-C-T", f"2-{ttn_low}-C-T"]

    sec2b = md.split("### 2b.")[1].split("## 3.")[0]
    assert "| **BRCA1** |" in sec2b and f"`2:{ttn_psi} C>T`" in sec2b
    assert "MYH7" not in sec2b and f"`2:{ttn_low} C>T`" not in sec2b
    assert step5.LOF_MECHANISM_NOTE in sec2b

    appendix = md.split(step5.LOF_APPENDIX_HEADING)[1]
    assert "| **MYH7** |" in appendix and "| ClinGen HI score 0 |" in appendix
    assert f"`2:{ttn_low} C>T`" in appendix and "| TTN: not in an exon with PSI ≥ 90% |" in appendix
    assert "BRCA1" not in appendix

    # Counted as findings: only the two 2b rows; the appendix is listed in the run summary but not counted
    assert "2 findings to discuss with a clinician (section 2)" in md
    assert "Unreported rare `HIGH`-impact LoF variants in ACMG SF v3.3 genes:** 2" in md
    assert "(not counted as findings; Appendix):** 2" in md

    # Step 8 reads novel_acmg_lof as its medically actionable LoF list: the appendix rows are not in it
    _, _, step8_lofs = step8.collect_partner_clinical_hits(enriched)
    assert _vids(step8_lofs) == ["1-3050-C-T", f"2-{ttn_psi}-C-T"]


def test_main_appendix_says_none_when_every_candidate_is_listed(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
) -> None:
    data, md, _ = _run_main(tmp_path, monkeypatch, [_call("1", 3050)])

    assert data["novel_acmg_lof_other"] == []
    assert md.split(step5.LOF_APPENDIX_HEADING)[1].strip().endswith("_None identified._")
