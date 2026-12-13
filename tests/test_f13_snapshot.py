"""F-13 (D-14): same-day .prev copies, VUS sub-tier notes, Step 10 results in the snapshot (synthetic data only)."""

from __future__ import annotations

import importlib.util
import json
import sys
import types
from datetime import date
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from lib.snapshot import (
    build_snapshot,
    diff_snapshots,
    find_previous_snapshot,
    keep_previous_copy,
    load_snapshot,
    render_changes_report,
    step10_sections,
    variant_entry,
    write_snapshot,
)

_spec = importlib.util.spec_from_file_location("step13_f13", SCRIPT_DIR / "13_annual_snapshot.py")
step13 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(step13)

# A synthetic Step 10 bam_blind_spots.json, kept as text so it is written as-is
STEP10_TEXT = """{
 "expansion_hunter": {"status": "OK", "loci": [
   {"locus": "LOCUS_A", "genotype": "10/12", "classification": "NORMAL", "alleles_expanded": 0, "borderline": false},
   {"locus": "LOCUS_B", "genotype": "20/21", "classification": "NORMAL", "alleles_expanded": 0, "borderline": false}]},
 "smn": {"status": "OK", "smn1_cn": "2", "smn2_cn": "2", "interpretation": "NON_CARRIER_LOW_RISK (synthetic text)"},
 "sv_verification": [{"chrom": "chr1", "start": 1000, "end": 5000, "svtype": "DEL", "gt_or_cn": "0/1",
   "cds_genes": "GENEA", "bam_verdict": "CONFIRMED_HET_DEL"}]
}"""


def _step10(**changes) -> dict:
    payload = json.loads(STEP10_TEXT)
    for key, value in changes.items():
        payload[key] = value
    return payload


def _var(clnsig: str = "Uncertain_significance", stars_text: str = "criteria_provided,_single_submitter") -> dict:
    return variant_entry(clnsig, stars_text, "900000", "GENEA:1", "Synthetic_condition", "0/1", "PASS", "30", "99")


def _snap(run_date: str, variants: dict | None = None, step10: dict | None = None, **meta) -> dict:
    return build_snapshot("sample_a", run_date, {"clinvar_date": run_date, **meta}, variants or {}, [], [], [], [],
                          step10=step10)


# --- (c) Step 10 results in the snapshot -------------------------------------------------------------------------

def test_step10_sections_read_repeats_smn_and_svs():
    sec = step10_sections(_step10())
    assert sec["repeats"]["LOCUS_A"] == {"genotype": "10/12", "classification": "NORMAL", "alleles_expanded": "0",
                                         "borderline": "False"}
    assert sec["smn"] == {"SMN1/SMN2": {"smn1_cn": "2", "smn2_cn": "2", "call": "NON_CARRIER_LOW_RISK"}}
    # A verdict stored before D-8d is brought to today's name
    assert sec["sv_verification"] == {"chr1:1000-5000 DEL": {"genes": "GENEA", "gt_or_cn": "0/1",
                                                             "bam_verdict": "DEPTH_SUPPORTS_HET_DEL"}}


def test_step10_sections_without_a_result_are_none_not_empty():
    assert step10_sections(None) == {"repeats": None, "smn": None, "sv_verification": None}
    sec = step10_sections(_step10(expansion_hunter={"status": "ERROR"}, smn={"status": "NOT_RUN"}))
    assert sec["repeats"] is None and sec["smn"] is None
    assert step10_sections(_step10(sv_verification=[]))["sv_verification"] == {}  # assessed, none to check


def test_old_snapshot_without_step10_keys_compares_cleanly(tmp_path):
    old = _snap("2025-11-20")
    for key in ("repeats", "smn", "sv_verification"):
        del old[key]  # written before F-13
    write_snapshot(tmp_path / "old.json", old)
    old = load_snapshot(tmp_path / "old.json")
    assert old["repeats"] is None and old["smn"] is None and old["sv_verification"] is None
    new = _snap("2026-11-25", step10=_step10())
    rows = diff_snapshots(old, new)
    assert rows == []  # no flood of "added" rows
    md = render_changes_report("sample_a", old, new, rows)
    assert md.count("Not recorded in the last run's snapshot (not assessed then, or the snapshot predates these "
                    "results), so there is nothing to compare.") == 3
    assert "0 Step 10 (repeat, SMN, SV) change(s)." in md


def test_step10_changes_are_listed():
    old = _snap("2025-11-20", step10=_step10())
    changed = _step10()
    changed["expansion_hunter"]["loci"][1].update(genotype="20/80", classification="FULL_MUTATION")
    changed["smn"].update(smn1_cn="1", interpretation="SMA_CARRIER (synthetic text)")
    changed["sv_verification"].append({"chrom": "chr2", "start": 10, "end": 20, "svtype": "DUP", "gt_or_cn": "3",
                                       "cds_genes": "GENEB", "bam_verdict": "DEPTH_SUPPORTS_DUP_GAIN"})
    new = _snap("2026-11-25", step10=changed)
    rows = diff_snapshots(old, new)
    by = {r["section"]: r for r in rows}
    assert by["repeats"]["key"] == "LOCUS_B" and by["repeats"]["note"] == "changed: genotype, classification"
    assert by["smn"]["note"] == "changed: smn1_cn, call"
    assert by["sv_verification"]["gene"] == "GENEB" and by["sv_verification"]["note"] == "added"
    md = render_changes_report("sample_a", old, new, rows)
    assert "## Repeat expansions (Step 10, BAM)" in md
    assert "| LOCUS_B | 20/21 / NORMAL | 20/80 / FULL_MUTATION | changed: genotype, classification |" in md
    assert "| SMN1/SMN2 | 2 / 2 / NON_CARRIER_LOW_RISK | 1 / 2 / SMA_CARRIER | changed: smn1_cn, call |" in md
    assert "| Genes | SV | Last run | This run | Change |" in md
    assert "| GENEB | `chr2:10-20 DUP` | — | 3 / DEPTH_SUPPORTS_DUP_GAIN | added |" in md
    assert "3 Step 10 (repeat, SMN, SV) change(s)." in md
    assert diff_snapshots(new, json.loads(json.dumps(new))) == []


def test_step10_not_available_this_run_says_why():
    old = _snap("2025-11-20", step10=_step10())
    for meta, text in (({"identity_qc": "FAIL"}, "Not available this run: sample identity QC failed."),
                       ({}, "Not assessed in this run (no Step 10 result).")):
        new = _snap("2026-11-25", step10=None, **meta)
        rows = diff_snapshots(old, new)
        assert rows == []
        assert render_changes_report("sample_a", old, new, rows).count(text) == 3


# --- (b) VUS sub-tiers -------------------------------------------------------------------------------------------

def test_subtier_change_alone_is_noted_not_a_reclassification():
    old = _snap("2025-11-20", {"1-1000-A-G": _var("VUS-low")})
    new = _snap("2026-11-25", {"1-1000-A-G": _var("VUS-high")})
    rows = diff_snapshots(old, new)
    assert [(r["section"], r["direction"], r["note"]) for r in rows] == [
        ("review_status", "lateral", "VUS; VUS sub-tier: VUS-low → VUS-high")]
    assert rows[0]["old"] == rows[0]["new"]  # the review status itself did not change


def test_subtier_on_one_side_only_is_not_a_change():
    old = _snap("2025-11-20", {"1-1000-A-G": _var("Uncertain_significance")})  # a release before sub-tiers
    new = _snap("2026-11-25", {"1-1000-A-G": _var("VUS-mid")})
    assert diff_snapshots(old, new) == []


def test_subtier_shown_in_the_note_of_other_rows():
    old = _snap("2025-11-20", {"1-1000-A-G": _var("VUS-high"), "1-2000-C-T": _var("VUS-low")})
    new = _snap("2026-11-25", {"1-1000-A-G": _var("Likely_pathogenic"), "1-3000-G-A": _var("VUS-mid")})
    notes = {r["key"]: (r["section"], r["note"]) for r in diff_snapshots(old, new)}
    assert notes["1-1000-A-G"] == ("reclassification", "Synthetic condition; VUS sub-tier last run: VUS-high")
    assert notes["1-2000-C-T"] == ("dropped_finding", "Not in this snapshot.; VUS sub-tier last run: VUS-low")
    assert notes["1-3000-G-A"][0] == "new_finding" and notes["1-3000-G-A"][1].endswith(
        "Synthetic condition; VUS sub-tier: VUS-mid")


# --- (a) same-day re-run keeps the replaced snapshot -------------------------------------------------------------

def test_keep_previous_copy_numbers_copies_and_never_overwrites(tmp_path):
    path = tmp_path / "2026-11-25.json"
    assert keep_previous_copy(path) is None
    for n, text in enumerate(("first", "second", "third"), 1):
        path.write_text(text, encoding="utf-8")
        kept = keep_previous_copy(path)
        assert kept.name == ("2026-11-25.json.prev" if n == 1 else f"2026-11-25.json.prev.{n}")
    assert [(tmp_path / f).read_text(encoding="utf-8") for f in
            ("2026-11-25.json.prev", "2026-11-25.json.prev.2", "2026-11-25.json.prev.3")] == ["first", "second", "third"]
    assert path.read_text(encoding="utf-8") == "third"
    # A kept copy is never a comparison base
    assert find_previous_snapshot(tmp_path, "2026-12-01") is None


def _run_step13(root: Path, monkeypatch, argv: list[str], variants: dict) -> None:
    for d in ("data/processed/sample_a", "data/reference", "results/reports/sample_a"):
        (root / d).mkdir(parents=True, exist_ok=True)
    (root / "data/processed/sample_a/snp_indel.variants.norm.vcf.gz").write_bytes(b"")
    (root / "data/reference/clinvar_GRCh38.norm.vcf.gz").write_bytes(b"")
    monkeypatch.setattr(step13, "REPO_ROOT", root)
    monkeypatch.setattr(step13, "datetime", types.SimpleNamespace(date=type("D", (date,), {
        "today": classmethod(lambda cls: cls(2026, 11, 25))})))
    monkeypatch.setattr(step13, "extract_tracked_variants", lambda *a, **k: dict(variants))
    monkeypatch.setattr(step13, "make_lookup", lambda *a, **k: (lambda key: {"class": "", "carried": True}))
    monkeypatch.setattr(step13, "git_commit", lambda: "abc1234")
    monkeypatch.setattr(sys, "argv", ["13", "--sample", "sample_a", *argv])
    step13.main()


def test_step13_forced_rerun_keeps_the_replaced_snapshot(tmp_path, monkeypatch, capsys):
    snaps = tmp_path / "data/snapshots/sample_a"
    _run_step13(tmp_path, monkeypatch, [], {"1-1000-A-G": _var()})
    assert not list(snaps.glob("*.prev*"))
    _run_step13(tmp_path, monkeypatch, [], {"1-2000-C-T": _var()})  # reused, not replaced: no copy needed
    assert not list(snaps.glob("*.prev*"))
    _run_step13(tmp_path, monkeypatch, ["--force"], {"1-2000-C-T": _var()})
    assert "the earlier one is kept as 2026-11-25.json.prev" in capsys.readouterr().out
    assert list(load_snapshot(snaps / "2026-11-25.json.prev")["variants"]) == ["1-1000-A-G"]
    assert list(load_snapshot(snaps / "2026-11-25.json")["variants"]) == ["1-2000-C-T"]
    _run_step13(tmp_path, monkeypatch, ["--force"], {"1-3000-G-A": _var()})
    assert list(load_snapshot(snaps / "2026-11-25.json.prev")["variants"]) == ["1-1000-A-G"]
    assert list(load_snapshot(snaps / "2026-11-25.json.prev.2")["variants"]) == ["1-2000-C-T"]


def test_step13_rebuilding_a_failed_snapshot_keeps_it(tmp_path, monkeypatch):
    snaps = tmp_path / "data/snapshots/sample_a"
    write_snapshot(snaps / "2026-11-25.json", _snap("2026-11-25", {}, run_failed=True))
    _run_step13(tmp_path, monkeypatch, [], {"1-1000-A-G": _var()})
    assert load_snapshot(snaps / "2026-11-25.json.prev")["meta"]["run_failed"] is True
    assert not load_snapshot(snaps / "2026-11-25.json")["meta"]["run_failed"]


def test_step13_records_step10_results_unless_identity_failed(tmp_path, monkeypatch):
    rep = tmp_path / "results/reports/sample_a"
    rep.mkdir(parents=True)
    (rep / "bam_blind_spots.json").write_text(STEP10_TEXT, encoding="utf-8")
    snaps = tmp_path / "data/snapshots/sample_a"
    _run_step13(tmp_path, monkeypatch, [], {})
    snap = load_snapshot(snaps / "2026-11-25.json")
    assert set(snap["repeats"]) == {"LOCUS_A", "LOCUS_B"} and snap["smn"]["SMN1/SMN2"]["smn1_cn"] == "2"
    assert list(snap["sv_verification"]) == ["chr1:1000-5000 DEL"]

    (rep / "sample_identity_qc.json").write_text(json.dumps({"status": "FAIL"}), encoding="utf-8")
    _run_step13(tmp_path, monkeypatch, ["--force"], {})
    snap = load_snapshot(snaps / "2026-11-25.json")
    assert snap["repeats"] is None and snap["smn"] is None and snap["sv_verification"] is None
