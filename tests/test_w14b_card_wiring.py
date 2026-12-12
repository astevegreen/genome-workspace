"""W-14b: Steps 3, 7, 10 and 11 pass the BAM run date, the withheld reason and the medium-confidence label to the card.

Synthetic data only: sample_a, reference markers everywhere, a made-up Step 10 payload (bam_blind_spots.json shape)
from an earlier BAM run, and made-up identity QC files. No caller, BAM, VCF or real report is read: Step 7's
upstream work (CDS, coverage, marker genotyping) is stubbed, and it stops right after writing the card.
"""

from __future__ import annotations

import contextlib
import importlib.util
import json
import sys
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import pandas as pd
import pytest

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from lib.identity import bam_target_changed  # noqa: E402
from lib.pgx import BAM_WITHHELD_IDENTITY_QC  # noqa: E402


def _load(filename: str, name: str):
    spec = importlib.util.spec_from_file_location(name, SCRIPT_DIR / filename)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


step3 = _load("03_sample_identity_qc.py", "step03_w14b_under_test")
step7 = _load("07_deep_analysis.py", "step07_w14b_under_test")
step10 = _load("10_bam_blind_spots.py", "step10_w14b_under_test")
step11 = _load("11_pharmcat_crosscheck.py", "step11_w14b_under_test")

LABEL = "sample_a"
TODAY = "2000-06-30"  # the card's Generated date (this run)
OLD = "2000-01-02"  # the BAM run the stored results come from
RSIDS = (
    "rs4244285", "rs4986893", "rs28399504", "rs12248560", "rs4149056", "rs1799853", "rs1057910", "rs9923231",
    "rs2108622", "rs3918290", "rs55886062", "rs67376798", "rs75017182", "rs1800462", "rs1800460", "rs1142345",
    "rs116855232", "rs776746", "rs3745274", "rs4148323", "rs1803274", "rs1799807", "rs3892097",
)
BAM_GENES = ("CYP2D6", "HLA-A", "HLA-B", "UGT1A1")
DATED = f"from the {OLD} BAM run"
WITHHELD = f"withheld: {BAM_WITHHELD_IDENTITY_QC}"


def _markers() -> list[dict[str, Any]]:
    return [{"rsid": rs, "status": "REF_CONFIRMED", "gt": "0/0 (REF)", "ab": None, "dp": 30} for rs in RSIDS]


def _payload(**changes: Any) -> dict[str, Any]:
    """A Step 10 payload re-rendered offline today from an earlier BAM run."""
    p: dict[str, Any] = {
        "sample": LABEL,
        "run_date": TODAY,
        "bam_run_date": OLD,
        "rerendered_from_cache": True,
        "sex": "F",
        "cyrius_cyp2d6": {"status": "OK", "genotype": "*1/*2", "filter": "PASS"},
        "hla_t1k": {"status": "OK", "genotypes": {"HLA-A": ["HLA-A*02:01", "HLA-A*03:01"], "HLA-B": ["HLA-B*07:02"]},
                    "qualities": {}},
        "ugt1a1_ta_repeat": {"status": "OK", "alleles": [6, 7], "spanning_fragments": 20, "counts": {6: 11, 7: 9}},
    }
    p.update(changes)
    return p


def _table(md: str) -> dict[str, list[str]]:
    """{gene: cells} from the section 2 table."""
    table = md.split("## 2. Complete CPIC Tier-1 Gene Summary", 1)[1].split("## 3.", 1)[0]
    rows = {}
    for line in table.splitlines():
        if line.startswith("| **"):
            cells = [c.strip() for c in line.strip().strip("|").split("|")]
            rows[cells[1].strip("*")] = cells
    return rows


# --------------------------------------------------------------------------- Step 7


class _CardWritten(Exception):
    """Raised by the stub that follows the card in Step 7: the rest of the deep-dive report is not under test."""


@pytest.fixture
def s7(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """A tmp repo for Step 7 with its upstream work stubbed; returns the sample's reports folder."""
    (tmp_path / "config").mkdir()
    (tmp_path / "config" / "samples.tsv").write_text(f"label\tsex\n{LABEL}\tF\n", encoding="utf-8")
    rep = tmp_path / "results" / "reports" / LABEL
    rep.mkdir(parents=True)
    monkeypatch.setattr(step7, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(step7, "REFERENCE_DIR", tmp_path / "data" / "reference")
    monkeypatch.setattr(step7, "get_reference_metadata", lambda d: {"run_date": TODAY, "clinvar_date": TODAY})
    monkeypatch.setattr(step7, "load_gencode_cds", lambda bed: ({}, {}))
    monkeypatch.setattr(step7, "load_clinvar_plp_genes", lambda vcf: set())
    monkeypatch.setattr(step7, "run_exonic_cnv_sv_filter", lambda *a, **k: [])
    monkeypatch.setattr(step7, "run_gvcf_coverage_audit", lambda *a, **k: [])
    monkeypatch.setattr(step7, "run_targeted_marker_genotyping", lambda gvcf, norm: (_markers(), ""))

    def stop(*a: Any, **k: Any) -> None:
        raise _CardWritten

    monkeypatch.setattr(step7, "summarize_risk_and_drug", stop)
    monkeypatch.setattr(sys, "argv", ["07_deep_analysis.py", "--sample", LABEL])
    return rep


def _write_json(path: Path, data: dict[str, Any]) -> None:
    path.write_text(json.dumps(data), encoding="utf-8")


def _run_step7(rep: Path) -> str:
    with pytest.raises(_CardWritten):
        step7.main()
    return (rep / "pgx_medication_card.md").read_text(encoding="utf-8")


def test_step7_dates_the_bam_rows_with_the_stored_bam_run(s7: Path) -> None:
    _write_json(s7 / "bam_blind_spots.json", _payload())
    md = _run_step7(s7)
    rows = _table(md)
    assert f"**Generated:** {TODAY} |" in md
    assert rows["CYP2D6"][2] == f"`*1/*2 (BAM Cyrius, {DATED})`"
    assert rows["HLA-A"][2] == f"`A*02:01/A*03:01 (BAM T1K, {DATED})`"
    assert rows["HLA-B"][2].endswith(f"(BAM T1K, {DATED})`")
    assert rows["UGT1A1"][2] == f"`*1/*28 (BAM TA-repeat count, {DATED})`"
    assert all("BAM run" not in cells[2] for gene, cells in rows.items() if gene not in BAM_GENES)
    assert "medium confidence" not in md and "withheld" not in md
    # The TSV carries the date, so Step 11 can re-render it
    tsv = pd.read_csv(s7 / "pgx_medication_card.tsv", sep="\t", dtype=str, keep_default_na=False)
    assert set(tsv.loc[tsv["gene"].isin(BAM_GENES), "bam_run_date"]) == {OLD}


def test_step7_payload_from_before_bam_run_date_uses_its_run_date(s7: Path) -> None:
    payload = _payload(run_date=OLD)
    del payload["bam_run_date"]
    _write_json(s7 / "bam_blind_spots.json", payload)
    assert f"`*1/*2 (BAM Cyrius, {DATED})`" in _run_step7(s7)


def test_step7_names_withheld_results_when_the_identity_qc_failed(s7: Path) -> None:
    _write_json(s7 / "bam_blind_spots.json", _payload())
    _write_json(s7 / "sample_identity_qc.json", {"status": "FAIL", "bam_check": {"status": "MISMATCH"}})
    md = _run_step7(s7)
    rows = _table(md)
    assert rows["HLA-A"][2] == f"`{WITHHELD}`" and rows["HLA-B"][2] == f"`{WITHHELD}`"
    assert f"BAM Cyrius call {WITHHELD}." in rows["CYP2D6"][5]
    assert f"BAM TA-repeat count {WITHHELD}." in rows["UGT1A1"][5]
    assert "BAM run" not in md and "medium confidence" not in md


def test_step7_labels_results_from_a_swapped_alignment_target_medium_confidence(s7: Path) -> None:
    _write_json(s7 / "bam_blind_spots.json", _payload())
    _write_json(s7 / "sample_identity_qc.json", {
        "status": "PASS", "bam_check": {"status": "NOT_CHECKED", "reason": "x", "target_changed": True}})
    md = _run_step7(s7)
    rows = _table(md)
    assert rows["CYP2D6"][2] == f"`*1/*2 (BAM Cyrius, {DATED}, medium confidence)`"
    assert rows["HLA-A"][2] == f"`A*02:01/A*03:01 (BAM T1K, {DATED}, medium confidence)`"
    assert rows["UGT1A1"][2] == f"`*1/*28 (BAM TA-repeat count, {DATED}, medium confidence)`"
    assert rows["CYP2D6"][0] == "**NORMAL**"  # labelled, not withheld
    assert "withheld" not in md


def test_step7_without_a_payload_has_no_bam_labels(s7: Path) -> None:
    _write_json(s7 / "sample_identity_qc.json", {
        "status": "PASS", "bam_check": {"status": "NOT_CHECKED", "reason": "x", "target_changed": True}})
    md = _run_step7(s7)
    assert "BAM run" not in md and "medium confidence" not in md and "withheld" not in md


# --------------------------------------------------------------------------- Step 11 keeps what Step 7 rendered


@pytest.mark.parametrize("qc", [
    None,
    {"status": "FAIL", "bam_check": {"status": "MISMATCH"}},
    {"status": "PASS", "bam_check": {"status": "NOT_CHECKED", "target_changed": True}},
], ids=["dated", "withheld", "medium"])
def test_step11_refresh_keeps_the_step7_labels(s7: Path, qc: dict[str, Any] | None) -> None:
    _write_json(s7 / "bam_blind_spots.json", _payload())
    if qc is not None:
        _write_json(s7 / "sample_identity_qc.json", qc)
    original = _run_step7(s7)
    withheld = not step11.bam_results_usable(s7)
    assert step11.refresh_card(LABEL, s7, None, bam_withheld=withheld)
    # Step 11 adds the W-24c header's identity line from the QC file, which this Step 7 render was not given
    refreshed = (s7 / "pgx_medication_card.md").read_text(encoding="utf-8")
    assert "\n".join(ln for ln in refreshed.split("\n") if not ln.startswith("**Identity check:**")) == original

    # With the PharmCAT column the labels stay, in the same cells
    assert step11.refresh_card(LABEL, s7, [{"gene": "CYP2C19", "status": "AGREE"}], bam_withheld=withheld)
    with_column = _table((s7 / "pgx_medication_card.md").read_text(encoding="utf-8"))
    for gene, cells in _table(original).items():
        assert with_column[gene][:6] == cells


# --------------------------------------------------------------------------- Step 10


def test_step10_card_refresh_dates_rows_with_the_payloads_bam_run(tmp_path: Path, monkeypatch) -> None:
    rep = tmp_path / "rep"
    rep.mkdir()
    pd.DataFrame(_markers()).to_csv(rep / "targeted_markers.tsv", sep="\t", index=False)
    monkeypatch.setattr(step10, "get_reference_metadata", lambda d: {"run_date": TODAY})
    monkeypatch.setattr(step10, "render_bam_report", lambda *a, **k: "report\n")
    payload = {
        **_payload(),  # a re-render without the alignment, so the BAM run is the earlier one
        "expansion_hunter": {"status": "NOT_RUN"}, "smn": {"status": "NOT_RUN"},
        "sv_verification": [], "phasing_checks": [], "hla_associations": [],
    }
    step10.write_step10_outputs(LABEL, rep, tmp_path / "sample_a.bam", payload, None,
                                rerender={"bam_run_date": OLD, "stored": []})
    rows = _table((rep / "pgx_medication_card.md").read_text(encoding="utf-8"))
    assert rows["CYP2D6"][2] == f"`*1/*2 (BAM Cyrius, {DATED})`"
    assert rows["UGT1A1"][2] == f"`*1/*28 (BAM TA-repeat count, {DATED})`"

    # A live run reads the BAM today, and says so
    step10.write_step10_outputs(LABEL, rep, tmp_path / "sample_a.bam", {**payload, "bam_run_date": TODAY}, None)
    rows = _table((rep / "pgx_medication_card.md").read_text(encoding="utf-8"))
    assert rows["CYP2D6"][2] == f"`*1/*2 (BAM Cyrius, from the {TODAY} BAM run)`"


# --------------------------------------------------------------------------- Step 3 records the swapped target


def _touch(path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(b"x")
    return path


@pytest.fixture
def s3(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> dict[str, Any]:
    """A tmp repo for Step 3; the BAM reader, bcftools and sex inference are faked, every check is a MATCH."""
    samples = tmp_path / "config" / "samples.tsv"
    samples.parent.mkdir(parents=True)
    samples.write_text(f"label\tsample_id\tsex\n{LABEL}\tSID_A\tF\n", encoding="utf-8")
    monkeypatch.setattr(step3, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(step3, "SAMPLES_TSV", samples)
    _touch(step3.variants_vcf(LABEL))
    monkeypatch.setattr(step3, "vcf_chrx_metrics", lambda vcf: {})
    monkeypatch.setattr(step3, "sex_from_vcf", lambda m: "F")
    monkeypatch.setattr(step3, "index_stats", lambda bam: [])
    monkeypatch.setattr(step3, "coverage_ratios", lambda stats: {"x_ratio": 1.0, "y_ratio": 0.0})
    monkeypatch.setattr(step3, "sex_from_coverage", lambda x, y: "F")
    header = SimpleNamespace(to_dict=lambda: {"RG": [{"ID": "rg1", "SM": "SID_A"}]})
    monkeypatch.setattr(step3, "open_alignment",
                        lambda bam, ref: contextlib.nullcontext(SimpleNamespace(references=["chr1"], header=header)))
    monkeypatch.setattr(step3, "check_bam_against", lambda *a: {
        "compared": 1000, "matching": 996, "discordance": 0.004, "status": "MATCH"})
    rep = tmp_path / "results" / "reports" / LABEL
    bam = _touch(tmp_path / "data" / "alignments" / LABEL / "first.bam")
    return {"rep": rep, "bam": bam}


def _run_step3(monkeypatch: pytest.MonkeyPatch, bam: Path) -> dict[str, Any]:
    monkeypatch.setattr(step3, "find_alignment", lambda label: bam)
    monkeypatch.setattr(sys, "argv", ["03", "--sample", LABEL])
    step3.main()
    return json.loads((bam.parents[3] / "results" / "reports" / LABEL / "sample_identity_qc.json")
                      .read_text(encoding="utf-8"))


def test_step3_flags_a_swapped_target_until_the_new_file_is_checked(s3: dict[str, Any], monkeypatch) -> None:
    first = _run_step3(monkeypatch, s3["bam"])
    assert first["bam_check"]["status"] == "MATCH" and "target_changed" not in first["bam_check"]
    assert not bam_target_changed(s3["rep"])

    # The link now points at another file, which is not readable (its drive is unplugged)
    other = s3["bam"].with_name("second.bam")
    swapped = _run_step3(monkeypatch, other)
    assert swapped["status"] == "PASS"
    assert swapped["bam_check"]["status"] == "NOT_CHECKED" and swapped["bam_check"]["target_changed"] is True
    assert "different file" in swapped["bam_check"]["reason"]
    assert bam_target_changed(s3["rep"])

    # Still unreadable on the next run: the BAM results on disk are still from the first file
    again = _run_step3(monkeypatch, other)
    assert again["bam_check"]["target_changed"] is True and "different file" in again["bam_check"]["reason"]

    # Once the new file is readable it is checked, and the flag goes
    _touch(other)
    checked = _run_step3(monkeypatch, other)
    assert checked["bam_check"]["status"] == "MATCH" and "target_changed" not in checked["bam_check"]
    assert not bam_target_changed(s3["rep"])


def test_bam_target_changed_reads_only_a_true_flag(tmp_path: Path) -> None:
    assert not bam_target_changed(tmp_path)  # no QC file
    for check in ({}, {"target_changed": False}, {"target_changed": "yes"}):
        _write_json(tmp_path / "sample_identity_qc.json", {"status": "PASS", "bam_check": check})
        assert not bam_target_changed(tmp_path)
    (tmp_path / "sample_identity_qc.json").write_text("not json", encoding="utf-8")
    assert not bam_target_changed(tmp_path)
