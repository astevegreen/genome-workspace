"""Step 8 plain summary wording (F-04, owner decision D-5).

(a) the all-clear headline and what gates it, (b) count lines that name gene, partner and condition,
(c) no bash block and the renamed section 4, (d) section 3B from each partner's medication card.

Sample labels are generic (sampleA = male partner, sampleB = female partner); every result below is
synthetic, and nothing calls the annotation services.
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path
from typing import Any

import pandas as pd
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


step8 = _load_script_module("08_couple_carrier_screen.py", "step8_f04_under_test")

ALL_CLEAR = (
    "No shared carrier gene, X-linked, mitochondrial or new ACMG finding in what this screen could check. "
    "This lowers the risk but does not rule it out; section 5 lists what the screen cannot see."
)
NOT_ASSESSED = "Some sections could not be fully assessed (listed below), so no overall statement is made."
NEUTRAL = "Summary of the joint comparison"

_REF_META = {"run_date": "2000-01-01", "clinvar_date": "c-date", "gencc_date": "g-date",
             "acmg_sf_version": "v3.3 (84 genes)", "gencode_release": "v46"}


def _bam(**over: Any) -> dict[str, Any]:
    b: dict[str, Any] = {
        "smn": {"status": "OK", "smn1_cn": 2, "smn2_cn": 2, "is_carrier": False, "interpretation": "typical",
                "g27134tg": False},
        "expansion_hunter": {"status": "OK", "n_loci": 31, "n_flagged": 0, "n_no_call": 0, "no_call": [],
                             "flagged": [], "loci": [], "fmr1": {"genotype": "30/30", "ci": "29-31/29-31",
                                                                 "classification": "Normal"}},
        "cyrius_cyp2d6": {"status": "OK", "genotype": "*1/*1", "filter": "PASS", "cpic_phenotype": "Normal"},
    }
    b.update(over)
    return b


def _tm_merged() -> pd.DataFrame:
    return pd.DataFrame([
        {"category": "clinical", "gene": "APOE", "rsid": r, "locus": "19:1 T>C", "description": "apoe",
         "gt_sampleA": "0/0 (REF)", "dp_sampleA": 30, "gt_sampleB": "0/0 (REF)", "dp_sampleB": 30}
        for r in ("rs429358", "rs7412")
    ] + [
        {"category": "pgx", "gene": "GENEPGX", "rsid": "rs1", "locus": "1:1 A>G", "description": "pgx-note",
         "gt_sampleA": "0/1", "dp_sampleA": 30, "gt_sampleB": "1/1", "dp_sampleB": 30},
    ])


def _rescue_row(**over: Any) -> dict[str, Any]:
    r: dict[str, Any] = {
        "carrier_partner": "sampleA", "checked_partner": "sampleB", "gene": "GENEAR", "moi": "AR",
        "carrier_variant": "1-1050-A-G", "carrier_rsid": ".", "carrier_evidence": "CLINVAR_PLP (Pathogenic)",
        "partner_cds_bp": 100, "partner_pct_ge_10x": 100.0, "partner_min_pass_dp": 10,
        "partner_rare_coding_count": 0, "partner_rare_coding_variants": [], "partner_exonic_sv_count": 0,
    }
    r.update(over)
    return r


def _hit(gene: str, condition: str, chrom: str = "1", **over: Any) -> dict[str, Any]:
    h: dict[str, Any] = {"gene": gene, "chrom": chrom, "variant_id": f"{chrom}-1000-A-G", "rsid": ".",
                         "moi": "AR", "clndn": condition}
    h.update(over)
    return h


def _summary(**overrides: Any) -> str:
    kwargs: dict[str, Any] = dict(
        male_lbl="sampleA", fem_lbl="sampleB", ref_meta=_REF_META,
        shared_snv_matches=[], shared_sv_only=[], partner_rescue_rows=[_rescue_row()],
        maternal_x_snv=[], maternal_x_sv=[], maternal_mt_snv=[], ad_acmg_hits=[],
        novel_acmg_lofs=[], filtered_artifacts=[], tm_merged=_tm_merged(),
        male_bam=_bam(), fem_bam=_bam(), male_x_snv=[],
    )
    kwargs.update(overrides)
    return step8.render_plain_language_summary(**kwargs)


def _headline_block(md: str) -> list[str]:
    lines = md.splitlines()
    start = lines.index("## Executive Summary (The Bottom Line)") + 2
    end = next(i for i in range(start, len(lines)) if lines[i].startswith("1. "))
    return [ln for ln in lines[start:end] if ln]


def _line(md: str, prefix: str) -> str:
    (ln,) = [x for x in md.splitlines() if x.startswith(prefix)]
    return ln


# ---------------------------------------------------------------------------
# (a) The all-clear headline and its gate
# ---------------------------------------------------------------------------

def test_all_clear_headline_is_the_owner_approved_text() -> None:
    assert step8.ALL_CLEAR_HEADLINE == ALL_CLEAR


def test_every_section_assessed_and_nothing_found_gives_the_all_clear_headline() -> None:
    md = _summary()
    assert _headline_block(md) == [f"**{ALL_CLEAR}**"]
    assert "very reassuring" not in md


def test_polymorphic_shared_sv_only_overlap_does_not_block_the_headline() -> None:
    sv = {"gene": "GENEHLA", "is_known_polymorphic": True, "note": "n", "sampleA_sv": [], "sampleB_sv": []}
    assert _headline_block(_summary(shared_sv_only=[sv])) == [f"**{ALL_CLEAR}**"]


@pytest.mark.parametrize("override", [
    {"shared_snv_matches": [{"gene": "GENEAR", "sampleA_snv": [_hit("GENEAR", "c")], "sampleB_snv": []}]},
    {"shared_sv_only": [{"gene": "GENESV", "is_known_polymorphic": False, "note": "n",
                         "sampleA_sv": [], "sampleB_sv": []}]},
    {"partner_rescue_rows": [_rescue_row(partner_rare_coding_count=1)]},
    {"partner_rescue_rows": [_rescue_row(partner_exonic_sv_count=1)]},
    {"maternal_x_snv": [_hit("GENEX", "c", chrom="X")]},
    {"maternal_x_sv": [{"cds_genes": "GENEX", "chrom": "X"}]},
    {"maternal_mt_snv": [_hit("MT-GENE", "c", chrom="MT")]},
    {"male_x_snv": [_hit("GENEX", "c", chrom="X", moi="XL")]},
    {"ad_acmg_hits": [{"partner": "sampleA", **_hit("GENEAD", "c", moi="AD")}]},
    {"novel_acmg_lofs": [{"partner": "sampleB", "gene": "GENELOF"}]},
], ids=["shared-gene", "shared-sv", "partner-rare-variant", "partner-exonic-sv", "maternal-x", "maternal-x-sv",
        "maternal-mt", "male-x", "acmg-dominant", "novel-lof"])
def test_any_finding_keeps_the_neutral_headline(override: dict[str, Any]) -> None:
    md = _summary(**override)
    assert ALL_CLEAR not in md and NOT_ASSESSED not in md
    assert _headline_block(md)[0].startswith(NEUTRAL)


def test_low_coverage_partner_gene_is_not_assessed_and_listed() -> None:
    md = _summary(partner_rescue_rows=[_rescue_row(), _rescue_row(gene="GENELOW", partner_pct_ge_10x=80.0)])
    assert ALL_CLEAR not in md
    assert _headline_block(md) == [NOT_ASSESSED, "- Partner check: GENELOW in Sampleb (not cleared: low coverage)"]


@pytest.mark.parametrize(("male_bam", "fem_bam"), [(_bam(), None), (None, _bam()), (None, None)])
def test_missing_bam_results_withhold_the_headline(male_bam: Any, fem_bam: Any) -> None:
    md = _summary(male_bam=male_bam, fem_bam=fem_bam)
    assert ALL_CLEAR not in md and _headline_block(md)[0] == NOT_ASSESSED


def test_not_checked_and_vep_gaps_still_withhold_the_headline() -> None:
    nc = _rescue_row(gene="GENENOCDS", partner_pct_ge_10x=None, partner_rare_coding_count=None,
                     partner_exonic_sv_count=None, not_checked="no GENCODE CDS entry")
    assert _headline_block(_summary(partner_rescue_rows=[nc]))[0] == NOT_ASSESSED
    md = _summary(partner_rescue_rows=[_rescue_row(partner_vep_not_assessed=2)],
                  not_assessed_extra=["Partner rare-variant scan: Sampleb (VEP unavailable for 2 variants)"])
    assert ALL_CLEAR not in md and _headline_block(md)[0] == NOT_ASSESSED


# ---------------------------------------------------------------------------
# (b) Count lines name gene, partner and condition
# ---------------------------------------------------------------------------

def test_shared_gene_count_line_names_gene_partners_and_condition() -> None:
    m = {"gene": "GENEAR", "sampleA_snv": [_hit("GENEAR", "Disorder_one|not_provided")],
         "sampleB_snv": [_hit("GENEAR", "Disorder_one|Disorder_two")], "sampleA_sv": [], "sampleB_sv": []}
    line = _line(_summary(shared_snv_matches=[m]), "1. ")
    assert ("**1** shared SNV/indel or SNV+SV carrier gene(s) found "
            "(*GENEAR*, Samplea and Sampleb: Disorder one / Disorder two).") in line


def test_maternal_and_acmg_count_lines_name_gene_partner_and_condition() -> None:
    md = _summary(
        maternal_x_snv=[_hit("GENEX", "X_disorder", chrom="X")],
        maternal_x_sv=[{"cds_genes": "GENEXA,GENEXB", "chrom": "X"}],
        maternal_mt_snv=[_hit("MT-GENE", "Mito_disorder", chrom="MT")],
        ad_acmg_hits=[{"partner": "sampleA", **_hit("GENEAD", "Dominant_disorder", moi="AD")}],
        novel_acmg_lofs=[{"partner": "sampleB", "gene": "GENELOF"}],
    )
    assert _line(md, "2. ").endswith(
        "**1** X-linked SNV/indel(s) (*GENEX*, Sampleb: X disorder), "
        "**1** X-linked exonic SV(s) (*GENEXA, GENEXB*, Sampleb: condition not listed), and "
        "**1** mitochondrial disease variant(s) (*MT-GENE*, Sampleb: Mito disorder) found."
    )
    assert _line(md, "3. ").endswith(
        "**1** ClinVar/conflicting hit(s) (*GENEAD*, Samplea: Dominant disorder) and "
        "**1** unreported rare loss-of-function candidate(s) (*GENELOF*, Sampleb: condition not listed) "
        "found across both partners."
    )


def test_zero_counts_name_nothing() -> None:
    md = _summary()
    assert "carrier gene(s) found." in _line(md, "1. ")
    assert _line(md, "2. ").endswith("**0** X-linked SNV/indel(s), **0** X-linked exonic SV(s), and "
                                     "**0** mitochondrial disease variant(s) found.")


def test_shared_repeat_locus_and_male_x_name_partner_and_condition() -> None:
    def _eh(gt: str) -> dict[str, Any]:
        loci = [{"locus": "LOCUSAR", "condition": "Repeat disorder", "moi": "AR", "genotype": gt,
                 "alleles_expanded": 1}]
        return {**_bam()["expansion_hunter"], "loci": loci}
    md = _summary(male_bam=_bam(expansion_hunter=_eh("9/700")), fem_bam=_bam(expansion_hunter=_eh("700/9")),
                  male_x_snv=[_hit("GENEX", "X_disorder", chrom="X", moi="XL")])
    assert ("**1** shared recessive repeat-expansion locus/loci found (*LOCUSAR*, Samplea and Sampleb: "
            "Repeat disorder): both partners") in _line(md, "1. ")
    assert "| **1 SNV** (*GENEX*, Samplea: X disorder) |" in md


def test_long_condition_text_is_cut() -> None:
    long = "Disorder_" + "x" * 120
    line = _line(_summary(ad_acmg_hits=[{"partner": "sampleA", **_hit("GENEAD", long, moi="AD")}]), "3. ")
    assert "(*GENEAD*, Samplea: Disorder xxx" in line and "...)" in line


# ---------------------------------------------------------------------------
# (c) Section 4 title, no bash block, disclaimer points at section 5
# ---------------------------------------------------------------------------

def test_section_4_title_and_no_workflow_block() -> None:
    md = _summary()
    assert "## 4. Technical false alarms filtered out automatically" in md
    assert "Ruled Out" not in md
    assert "```" not in md and "Annual Checkup Workflow" not in md and "run_annual_checkup" not in md
    assert "listed in Section 5" in md and "Section 6" not in md
    # Section 5 is the one that lists what the screen cannot see
    assert "## 5. BAM-Resolved Blind Spots & Remaining Next Steps" in md


# ---------------------------------------------------------------------------
# (d) Section 3B from the medication cards
# ---------------------------------------------------------------------------

_CARDS = {
    "sampleA": [
        {"gene": "GENEPGX", "diplotype": "*1/*2", "phenotype": "Intermediate Metabolizer", "tier": "ACTIONABLE",
         "drugs": "drug-one"},
        {"gene": "GENEHLA", "diplotype": "x", "phenotype": "Negative for allele-one", "tier": "NORMAL",
         "drugs": "drug-two"},
        {"gene": "GENEHLA", "diplotype": "y", "phenotype": "Negative for allele-two", "tier": "NORMAL",
         "drugs": "drug-two"},
    ],
    "sampleB": [
        {"gene": "GENEPGX", "diplotype": "*2/*2", "phenotype": "Poor Metabolizer", "tier": "ACTIONABLE",
         "drugs": "drug-one"},
    ],
}


def _section_3b(md: str) -> list[str]:
    lines = md.splitlines()
    start = lines.index("### B. Pharmacogenomics (Medication Processing — CPIC Tier-1 Markers)") + 1
    end = lines.index("### C. Other Canonical Clinical & Common Traits")
    return [ln for ln in lines[start:end] if ln]


def test_section_3b_shows_card_phenotypes_not_genotypes() -> None:
    assert _section_3b(_summary(pgx_cards=_CARDS)) == [
        "_Phenotypes as each partner's medication card (`pgx_medication_card.md`) gives them._",
        "| Gene | Samplea | Sampleb | Medicines |",
        "|---|---|---|---|",
        "| **GENEPGX** | Intermediate Metabolizer | Poor Metabolizer | drug-one |",
        "| **GENEHLA** | Negative for allele-one / Negative for allele-two | Not on card | drug-two |",
    ]


def test_section_3b_one_card_missing() -> None:
    rows = _section_3b(_summary(pgx_cards={"sampleA": None, "sampleB": _CARDS["sampleB"]}))
    assert "| **GENEPGX** | No medication card | Poor Metabolizer | drug-one |" in rows


def test_section_3b_no_cards() -> None:
    assert _section_3b(_summary()) == [
        "_No medication card was found for either partner (Step 7 writes `pgx_medication_card.md`)._"
    ]


def test_main_rerender_reads_each_partners_card(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    out = tmp_path / "results" / "reports" / "couple"
    out.mkdir(parents=True)
    sex = {"expected_sex": "M", "inferred_sex": "M", "concordant": True, "non_par_x_het": 0,
           "non_par_x_hom_hemi": 10, "non_par_x_het_ratio": 0.0, "y_variant_count": 5}
    payload = {
        "reference_metadata": dict(_REF_META), "failed_runs": [],
        "sex_qc": {"sampleA": sex, "sampleB": {**sex, "expected_sex": "F", "inferred_sex": "F"}},
        "shared_clinical_matches": [], "shared_sv_only_matches": [], "partner_rescue": [_rescue_row()],
        "maternal_x_snv": [], "maternal_x_sv": [], "maternal_mt_snv": [], "ad_acmg_hits": [],
        "novel_acmg_lofs": [], "filtered_artifacts": [],
    }
    (out / "couple_carrier_screen.json").write_text(json.dumps(payload), encoding="utf-8")
    _tm_merged().to_csv(out / "couple_targeted_markers.tsv", sep="\t", index=False)
    for lbl, rows in _CARDS.items():
        rep = tmp_path / "results" / "reports" / lbl
        rep.mkdir(parents=True)
        pd.DataFrame(rows).to_csv(rep / "pgx_medication_card.tsv", sep="\t", index=False)
    monkeypatch.setattr(step8, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(step8, "_load_bam_summary", lambda rep_dir: _bam())
    monkeypatch.setattr(sys, "argv", ["08", "--male", "sampleA", "--female", "sampleB", "--from-existing-json"])
    step8.main()
    md = (out / "plain_language_summary.md").read_text(encoding="utf-8")
    assert "| **GENEPGX** | Intermediate Metabolizer | Poor Metabolizer | drug-one |" in _section_3b(md)
    assert _headline_block(md) == [f"**{ALL_CLEAR}**"]
