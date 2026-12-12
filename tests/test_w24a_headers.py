"""Steps 5, 7 and 8 reports open with the versions header and Step 3's identity line (W-24a).

Synthetic only: labels are generic, identity QC files are made up, and `versions=` is passed so no tool runs.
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

from lib.identity import QC_JSON  # noqa: E402


def _load_script_module(filename: str, mod_name: str):
    spec = importlib.util.spec_from_file_location(mod_name, SCRIPT_DIR / filename)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


step5 = _load_script_module("05_annotate_candidates.py", "step5_w24a_under_test")
step7 = _load_script_module("07_deep_analysis.py", "step7_w24a_under_test")
step8 = _load_script_module("08_couple_carrier_screen.py", "step8_w24a_under_test")

VERSIONS: dict[str, Any] = {
    "pipeline_commit": "abc1234",
    "tools": {"bcftools": "1.99", "samtools": "1.99"},
    "conda": {},
    "reference": {"clinvar_date": "2000-01-01", "gencc_date": "2000-01-02", "gencode_release": "v99"},
    "hla_database": "v9.99",
    "pgs_files": {"PGS000001": "x"},
}
PREFIX = "IDENTITY CHECK FAILED - "


def _qc(vcf_status: str = "PASS", bam_status: str = "PASS", status: str = "PASS") -> dict[str, Any]:
    return {
        "status": status,
        "summary": "synthetic summary",
        "sex_check": {"vcf": {"status": vcf_status}},
        "bam_check": {"status": bam_status},
    }


def _write_qc(rep_dir: Path, qc: dict[str, Any] | None) -> Path:
    rep_dir.mkdir(parents=True, exist_ok=True)
    if qc is not None:
        (rep_dir / QC_JSON).write_text(json.dumps(qc), encoding="utf-8")
    return rep_dir


STEP_HEADINGS = [pytest.param(step5, id="step5"), pytest.param(step7, id="step7")]


@pytest.mark.parametrize("step", STEP_HEADINGS)
def test_header_sits_under_the_title(step: Any, tmp_path: Path) -> None:
    rep = _write_qc(tmp_path / "sample_a", _qc())
    lines = step.report_heading("Synthetic Report (Sample_A)", "sample_a", rep, "2001-02-03", versions=VERSIONS)
    md = [ln.rstrip() for ln in "\n".join(lines).splitlines()]  # without the markdown line-break spaces
    assert md[0] == "# Synthetic Report (Sample_A)"
    assert md[1] == ""
    assert md[2] == "**Sample:** sample_a"
    assert md[3] == "**Run date:** 2001-02-03 | **Pipeline commit:** abc1234"
    assert md[4].startswith("**Tools:** bcftools 1.99 | samtools 1.99")
    assert md[5].startswith("**Data:** ClinVar 2000-01-01 | GenCC 2000-01-02 | GENCODE v99")
    assert md[6] == "**Identity check:** Sample identity QC: **PASS** — synthetic summary"


@pytest.mark.parametrize("step", STEP_HEADINGS)
def test_missing_identity_qc_says_not_run(step: Any, tmp_path: Path) -> None:
    rep = _write_qc(tmp_path / "sample_a", None)
    lines = step.report_heading("T", "sample_a", rep, "2001-02-03", versions=VERSIONS)
    assert lines[0] == "# T"
    assert lines[-1].endswith("**Identity check:** Sample identity QC: not run.")


@pytest.mark.parametrize("step", STEP_HEADINGS)
@pytest.mark.parametrize(
    "qc, prefixed",
    [
        (_qc(vcf_status="MISMATCH", status="FAIL"), True),
        (_qc(vcf_status="PASS"), False),
        (_qc(vcf_status="WARN", status="WARN"), False),
        (_qc(vcf_status="PASS", bam_status="MISMATCH", status="FAIL"), False),
        ({"status": "FAIL", "summary": "s"}, False),
    ],
    ids=["vcf-mismatch", "pass", "warn", "bam-mismatch", "no-sex-check"],
)
def test_title_prefix_only_on_vcf_sex_mismatch(step: Any, qc: dict[str, Any], prefixed: bool, tmp_path: Path) -> None:
    rep = _write_qc(tmp_path / "sample_a", qc)
    title = step.report_heading("Synthetic Report", "sample_a", rep, "2001-02-03", versions=VERSIONS)[0]
    assert title == (f"# {PREFIX}Synthetic Report" if prefixed else "# Synthetic Report")


def test_steps_share_the_prefix_rule() -> None:
    assert step5.IDENTITY_FAILED_PREFIX == step7.IDENTITY_FAILED_PREFIX == PREFIX
    assert step5.report_heading is step7.report_heading


# ---------------------------------------------------------------- Step 8: two partners, one header


def _partners(tmp_path: Path, qc_a: dict[str, Any] | None, qc_b: dict[str, Any] | None) -> list[tuple[str, Path]]:
    return [
        ("sample_a", _write_qc(tmp_path / "sample_a", qc_a)),
        ("partner_b", _write_qc(tmp_path / "partner_b", qc_b)),
    ]


def test_couple_heading_has_one_header_and_both_identity_lines(tmp_path: Path) -> None:
    partners = _partners(tmp_path, _qc(), None)
    heading = "\n".join(step8.couple_heading("Couple Report", partners, "2001-02-03", versions=VERSIONS))
    lines = [ln.rstrip() for ln in heading.splitlines()]
    # every header line but the last ends in a markdown line break, the partner identity lines included
    assert all(ln.endswith("  ") for ln in heading.splitlines()[2:-1])
    assert lines[0] == "# Couple Report"
    assert lines[1] == ""
    assert lines[2] == "**Run date:** 2001-02-03 | **Pipeline commit:** abc1234"
    assert not any(line.startswith("**Sample:**") for line in lines)
    assert not any(line.startswith("**Identity check:**") for line in lines)
    assert lines[-2] == "**Identity check (Sample_A):** Sample identity QC: **PASS** — synthetic summary"
    assert lines[-1] == "**Identity check (Partner_B):** Sample identity QC: not run."


@pytest.mark.parametrize(
    "qc_a, qc_b, prefixed",
    [
        (_qc(), _qc(vcf_status="MISMATCH", status="FAIL"), True),
        (_qc(vcf_status="MISMATCH", status="FAIL"), _qc(), True),
        (_qc(vcf_status="WARN"), _qc(bam_status="MISMATCH", status="FAIL"), False),
        (None, None, False),
    ],
    ids=["second-mismatch", "first-mismatch", "warn-and-bam", "not-run"],
)
def test_couple_prefix_when_either_partner_vcf_mismatch(
    qc_a: dict[str, Any] | None, qc_b: dict[str, Any] | None, prefixed: bool, tmp_path: Path
) -> None:
    title = step8.couple_heading("Couple Report", _partners(tmp_path, qc_a, qc_b), "d", versions=VERSIONS)[0]
    assert title == (f"# {PREFIX}Couple Report" if prefixed else "# Couple Report")


def _tm_merged() -> pd.DataFrame:
    rows = []
    for rsid in ("rs429358", "rs7412"):
        row: dict[str, Any] = {"category": "apoe", "gene": "APOE", "rsid": rsid, "locus": "19:1 T>C", "description": "x"}
        for who in ("sample_a", "partner_b"):
            row.update({f"gt_{who}": "0/0 (REF)", f"dp_{who}": 30, f"status_{who}": "REF"})
        rows.append(row)
    return pd.DataFrame(rows)


def test_plain_summary_opens_with_the_couple_heading(tmp_path: Path) -> None:
    heading = step8.couple_heading(
        "Genetic Carrier Screening & Genome Comparison Summary (Sample_A & Partner_B)",
        _partners(tmp_path, _qc(), _qc(vcf_status="MISMATCH", status="FAIL")),
        "2001-02-03",
        versions=VERSIONS,
    )
    md = step8.render_plain_language_summary(
        male_lbl="sample_a", fem_lbl="partner_b",
        ref_meta={"run_date": "2001-02-03", "clinvar_date": "c", "gencc_date": "g",
                  "acmg_sf_version": "v", "gencode_release": "v46"},
        shared_snv_matches=[], shared_sv_only=[], partner_rescue_rows=[], maternal_x_snv=[], maternal_x_sv=[],
        maternal_mt_snv=[], ad_acmg_hits=[], novel_acmg_lofs=[], filtered_artifacts=[], tm_merged=_tm_merged(),
        heading=heading,
    )
    assert md.startswith("\n".join(heading) + "\n\n**Analysis Date:** 2001-02-03")
    assert md.startswith(f"# {PREFIX}Genetic Carrier Screening")
    assert "**Identity check (Sample_A):**" in md and "**Identity check (Partner_B):**" in md


def test_step8_main_rerender_writes_the_heading_into_both_reports(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    out = tmp_path / "results" / "reports" / "couple"
    out.mkdir(parents=True)
    _write_qc(tmp_path / "results" / "reports" / "sampleA", _qc())
    _write_qc(tmp_path / "results" / "reports" / "sampleB", _qc(vcf_status="MISMATCH", status="FAIL"))
    sex = {"expected_sex": "M", "inferred_sex": "M", "concordant": True, "non_par_x_het": 0,
           "non_par_x_hom_hemi": 10, "non_par_x_het_ratio": 0.0, "y_variant_count": 5}
    payload = {
        "reference_metadata": {"run_date": "2000-01-01", "clinvar_date": "c", "gencc_date": "g",
                               "acmg_sf_version": "v", "gencode_release": "v46"},
        "failed_runs": [],
        "sex_qc": {"sampleA": sex, "sampleB": {**sex, "expected_sex": "F", "inferred_sex": "F"}},
        "shared_clinical_matches": [], "shared_sv_only_matches": [], "partner_rescue": [],
        "maternal_x_snv": [], "maternal_x_sv": [], "maternal_mt_snv": [], "ad_acmg_hits": [],
        "novel_acmg_lofs": [], "filtered_artifacts": [],
    }
    (out / "couple_carrier_screen.json").write_text(json.dumps(payload), encoding="utf-8")
    pd.DataFrame([
        {"category": "clinical", "gene": "APOE", "rsid": r, "locus": "19:1 T>C", "description": "apoe",
         "gt_sampleA": "0/0 (REF)", "dp_sampleA": 30, "gt_sampleB": "0/0 (REF)", "dp_sampleB": 30}
        for r in ("rs429358", "rs7412")
    ]).to_csv(out / "couple_targeted_markers.tsv", sep="\t", index=False)

    real_header_block = step8.header_block
    monkeypatch.setattr(step8, "header_block", lambda *a, **kw: real_header_block(*a, **{**kw, "versions": VERSIONS}))
    monkeypatch.setattr(step8, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(step8, "_load_bam_summary", lambda rep_dir: None)
    monkeypatch.setattr(sys, "argv", ["08", "--male", "sampleA", "--female", "sampleB", "--from-existing-json"])
    step8.main()

    for name, title in [
        ("couple_carrier_screening_report.md", "Couple Reproductive Carrier Screening Report (Samplea + Sampleb)"),
        ("plain_language_summary.md", "Genetic Carrier Screening & Genome Comparison Summary (Samplea & Sampleb)"),
    ]:
        lines = [ln.rstrip() for ln in (out / name).read_text(encoding="utf-8").splitlines()]
        assert lines[0] == f"# {PREFIX}{title}"
        assert lines[2].startswith("**Run date:** ") and "**Pipeline commit:** abc1234" in lines[2]
        assert lines[5] == "**Identity check (Samplea):** Sample identity QC: **PASS** — synthetic summary"
        assert lines[6] == "**Identity check (Sampleb):** Sample identity QC: **FAIL** — synthetic summary"
