"""W-24c: the medication card and Step 11's cross-check open with header_block and the identity title prefix.

Synthetic data only (sample_a, made-up versions); no tool runs: every render gets `versions=` or a patched
collect_versions.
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

import lib.versions as versions_mod  # noqa: E402
from lib.identity import QC_JSON  # noqa: E402
from lib.pgx import identity_title_prefix, render_pgx_medication_card  # noqa: E402
from lib.pharmcat import render_crosscheck_report  # noqa: E402

_spec = importlib.util.spec_from_file_location("step11_w24c_under_test", SCRIPT_DIR / "11_pharmcat_crosscheck.py")
assert _spec and _spec.loader
step11 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(step11)

LABEL = "sample_a"
RUN_DATE = "2000-01-02"
PREFIX = "IDENTITY CHECK FAILED - "
FAKE_VERSIONS: dict[str, Any] = {
    "pipeline_commit": "abc1234",
    "tools": {"bcftools": "1.99", "samtools": "1.98"},
    "conda": {"pharmcat": "9.9.9"},
    "reference": {"clinvar_date": "2000-01-01", "gencc_date": "2000-01-01", "gencode_release": "99"},
    "hla_database": "IPD-IMGT/HLA 9.99.0",
    "pgs_files": {"PGS000001": "x"},
}
ENTRY = {"tier": "NORMAL", "gene": "CYP2C19", "diplotype": "*1/*1", "phenotype": "Normal Metabolizer",
         "drugs": "clopidogrel", "guidance": "Standard dosing."}
CC_ROW = {"gene": "CYP2C19", "status": "AGREE", "card_diplotype": "*1/*1", "card_phenotype": "Normal Metabolizer",
          "pharmcat_diplotype": "*1/*1", "pharmcat_phenotype": "Normal Metabolizer", "pharmcat_activity_score": "",
          "pharmcat_missing_positions": "no", "note": ""}


def _qc(vcf_status: str, status: str = "PASS") -> dict[str, Any]:
    return {"status": status, "summary": "synthetic summary",
            "sex_check": {"declared": "F", "vcf": {"inferred": "F", "status": vcf_status}}}


def _card(**kw: Any) -> str:
    return render_pgx_medication_card(LABEL, {"run_date": RUN_DATE}, [dict(ENTRY)], versions=FAKE_VERSIONS, **kw)


def _report(**kw: Any) -> str:
    return render_crosscheck_report(LABEL, [dict(CC_ROW)], {"run_date": RUN_DATE}, versions=FAKE_VERSIONS, **kw)


def _header_right_under_title(md: str, title: str) -> list[str]:
    lines = [ln.rstrip() for ln in md.splitlines()]
    assert lines[0] == title and lines[1] == ""
    return lines[2:]


@pytest.mark.parametrize("render,title", [
    (_card, f"# Personal Pharmacogenomics (PGx) Medication Card — {LABEL.title()}"),
    (_report, f"# PharmCAT Cross-Check of the Medication Card — {LABEL.title()}"),
])
def test_header_block_sits_under_each_title(render, title) -> None:
    rest = _header_right_under_title(render(identity_qc=_qc("MATCH")), title)
    assert rest[0] == f"**Sample:** {LABEL}"
    assert rest[1] == f"**Run date:** {RUN_DATE} | **Pipeline commit:** abc1234"
    assert rest[2].startswith("**Tools:** bcftools 1.99 | samtools 1.98 |") and "PharmCAT 9.9.9" in rest[2]
    assert rest[3].startswith("**Data:** ClinVar 2000-01-01 |")
    assert rest[4] == "**Identity check:** Sample identity QC: **PASS** — synthetic summary"


@pytest.mark.parametrize("render", [_card, _report])
def test_prefix_only_on_vcf_sex_mismatch(render) -> None:
    assert render(identity_qc=_qc("MISMATCH", status="FAIL")).startswith(f"# {PREFIX}")
    for status in ("MATCH", "UNDETERMINED", "NOT_CHECKED", "LOW_EVIDENCE"):
        assert PREFIX not in render(identity_qc=_qc(status))
    # an overall FAIL from the BAM check alone, without a VCF sex mismatch, gets no prefix
    assert PREFIX not in render(identity_qc=_qc("MATCH", status="FAIL"))
    # a BAM-only sex mismatch gets none either
    bam_only = {"status": "FAIL", "summary": "s", "sex_check": {"vcf": {"status": "MATCH"}, "bam": {"status": "MISMATCH"}}}
    assert PREFIX not in render(identity_qc=bam_only)


def test_prefix_rule_tolerates_missing_fields() -> None:
    for qc in (None, {}, {"sex_check": None}, {"sex_check": {}}, {"sex_check": {"vcf": None}}):
        assert identity_title_prefix(qc) == ""
    assert identity_title_prefix({"sex_check": {"vcf": {"status": "MISMATCH"}}}) == PREFIX


def test_card_renders_without_identity_qc() -> None:
    md = _card()
    assert md.startswith("# Personal Pharmacogenomics")
    assert f"**Run date:** {RUN_DATE} |" in md and "**Identity check:**" not in md
    assert f"**Generated:** {RUN_DATE} |" in md  # the card's own lines are unchanged


def test_report_says_not_run_for_empty_qc() -> None:
    assert "**Identity check:** Sample identity QC: not run." in _report(identity_qc={})


def test_default_versions_come_from_collect_versions(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(versions_mod, "collect_versions", lambda *a, **k: FAKE_VERSIONS)
    md = render_pgx_medication_card(LABEL, {"run_date": RUN_DATE}, [dict(ENTRY)])
    assert "**Pipeline commit:** abc1234" in md


def test_step11_card_refresh_reads_identity_qc(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(versions_mod, "collect_versions", lambda *a, **k: FAKE_VERSIONS)
    card = render_pgx_medication_card(LABEL, {"run_date": RUN_DATE}, [dict(ENTRY)])
    (tmp_path / "pgx_medication_card.md").write_text(card, encoding="utf-8")
    pd.DataFrame([ENTRY]).to_csv(tmp_path / "pgx_medication_card.tsv", sep="\t", index=False)

    # no identity QC file: the re-render is Step 7's card, with no identity line
    assert step11.refresh_card(LABEL, tmp_path, None)
    assert (tmp_path / "pgx_medication_card.md").read_text(encoding="utf-8") == card

    (tmp_path / QC_JSON).write_text(json.dumps(_qc("MISMATCH", status="FAIL")), encoding="utf-8")
    assert step11.refresh_card(LABEL, tmp_path, None, bam_withheld=True)
    md = (tmp_path / "pgx_medication_card.md").read_text(encoding="utf-8")
    assert md.startswith(f"# {PREFIX}Personal Pharmacogenomics")
    assert "**Identity check:** Sample identity QC: **FAIL** — synthetic summary" in md
    assert f"**Run date:** {RUN_DATE} |" in md and f"**Generated:** {RUN_DATE} |" in md
