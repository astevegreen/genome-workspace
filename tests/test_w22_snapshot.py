"""W-22: failed snapshots skipped, atomic writes, tolerant schema, VUS sub-tiers (synthetic data only)."""

from __future__ import annotations

import importlib.util
import json
import os
import sys
import types
from datetime import date
from pathlib import Path

import pytest

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from lib import snapshot as snapmod
from lib.snapshot import (
    build_snapshot,
    clinvar_class,
    diff_snapshots,
    find_previous_snapshot,
    is_tracked,
    load_snapshot,
    variant_entry,
    write_snapshot,
)

_spec = importlib.util.spec_from_file_location("step13_w22", SCRIPT_DIR / "13_annual_snapshot.py")
step13 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(step13)


def _var(clnsig: str = "Uncertain_significance") -> dict:
    return variant_entry(clnsig, "criteria_provided,_single_submitter", "900000", "GENEA:1", "Synthetic_condition",
                         "0/1", "PASS", "30", "99")


def _snap(run_date: str, variants: dict, failed: bool = False) -> dict:
    meta = {"clinvar_date": "2026-01-01", "run_failed": failed}
    return build_snapshot("sample_a", run_date, meta, variants, [], [], [], [])


def test_failed_snapshot_is_skipped_for_the_diff(tmp_path):
    good = _snap("2025-11-20", {"1-1000-A-G": _var("Likely_pathogenic")})
    failed = _snap("2026-06-01", {}, failed=True)
    write_snapshot(tmp_path / "2025-11-20.json", good)
    write_snapshot(tmp_path / "2026-06-01.json", failed)
    assert find_previous_snapshot(tmp_path, "2026-11-25").name == "2025-11-20.json"
    # A snapshot with no run_failed key (written before the field existed) counts as OK.
    legacy = _snap("2026-07-01", {})
    del legacy["meta"]["run_failed"]
    write_snapshot(tmp_path / "2026-07-01.json", legacy)
    assert find_previous_snapshot(tmp_path, "2026-11-25").name == "2026-07-01.json"


def _run_step13(root: Path, monkeypatch, argv: list[str], variants: dict) -> None:
    (root / "data/processed/sample_a").mkdir(parents=True, exist_ok=True)
    (root / "data/reference").mkdir(parents=True, exist_ok=True)
    (root / "results/reports/sample_a").mkdir(parents=True, exist_ok=True)
    (root / "data/processed/sample_a/snp_indel.variants.norm.vcf.gz").write_bytes(b"")
    (root / "data/reference/clinvar_GRCh38.norm.vcf.gz").write_bytes(b"")
    monkeypatch.setattr(step13, "REPO_ROOT", root)
    monkeypatch.setattr(step13, "datetime", types.SimpleNamespace(date=type("D", (date,), {
        "today": classmethod(lambda cls: cls(2026, 11, 25))})))
    monkeypatch.setattr(step13, "extract_tracked_variants", lambda *a, **k: variants)
    monkeypatch.setattr(step13, "make_lookup", lambda *a, **k: (lambda key: {"class": "", "carried": True}))
    monkeypatch.setattr(sys, "argv", ["13", "--sample", "sample_a", *argv])
    step13.main()


def test_same_day_rerun_after_a_failed_run_diffs_against_the_earlier_good_snapshot(tmp_path, monkeypatch):
    """ROB-2: today's failed snapshot is rebuilt, and a failed earlier one is not the comparison base."""
    snaps = tmp_path / "data/snapshots/sample_a"
    write_snapshot(snaps / "2025-11-20.json", _snap("2025-11-20", {"1-1000-A-G": _var("Uncertain_significance")}))
    write_snapshot(snaps / "2026-06-01.json", _snap("2026-06-01", {}, failed=True))
    write_snapshot(snaps / "2026-11-25.json", _snap("2026-11-25", {}, failed=True))  # today's failed run

    _run_step13(tmp_path, monkeypatch, [], {"1-1000-A-G": _var("Likely_pathogenic")})

    today = json.loads((snaps / "2026-11-25.json").read_text(encoding="utf-8"))
    assert not today["meta"]["run_failed"]
    assert "1-1000-A-G" in today["variants"]  # rebuilt, not reloaded
    report = (tmp_path / "results/reports/sample_a/changes_since_last_run.md").read_text(encoding="utf-8")
    assert "2025-11-20" in report and "2026-06-01" not in report
    assert "VUS (1 star)" in report and "Likely pathogenic (1 star)" in report  # the real reclassification shows


def test_truncated_snapshot_is_skipped_with_a_warning(tmp_path, capsys):
    write_snapshot(tmp_path / "2025-11-20.json", _snap("2025-11-20", {"1-1000-A-G": _var()}))
    (tmp_path / "2026-03-01.json").write_text('{"schema_version": 1, "variants": {"1-', encoding="utf-8")
    assert find_previous_snapshot(tmp_path, "2026-11-25").name == "2025-11-20.json"
    assert "2026-03-01.json" in capsys.readouterr().err


def test_atomic_write_leaves_no_temp_file_and_keeps_old_content_on_failure(tmp_path, monkeypatch):
    path = tmp_path / "2026-11-25.json"
    write_snapshot(path, _snap("2026-11-25", {}))
    assert [p.name for p in tmp_path.iterdir()] == ["2026-11-25.json"]
    before = path.read_bytes()

    def boom(src, dst):
        raise OSError("simulated crash before the rename")

    monkeypatch.setattr(snapmod.os, "replace", boom)
    with pytest.raises(OSError):
        write_snapshot(path, _snap("2026-11-25", {"1-1000-A-G": _var()}))
    assert path.read_bytes() == before
    assert [p.name for p in tmp_path.iterdir()] == ["2026-11-25.json"]


def test_schema_2_is_read_with_defaults_and_a_higher_version_is_refused(tmp_path):
    p = tmp_path / "2026-11-25.json"
    p.write_text(json.dumps({"schema_version": 2, "run_date": "2026-11-25",
                             "variants": {"1-1000-A-G": {"class": "Pathogenic"}}}), encoding="utf-8")
    snap = load_snapshot(p)
    v = snap["variants"]["1-1000-A-G"]
    assert (v["class"], v["stars"], v["gene"], v["condition"]) == ("Pathogenic", 0, "", "")
    assert snap["meta"] == {} and snap["pharmcat"] == {} and snap["lof_rescues"] == {}
    assert diff_snapshots(snap, snap) == []

    p.write_text(json.dumps({"schema_version": 3}), encoding="utf-8")
    with pytest.raises(ValueError, match="schema 3 is not supported"):
        load_snapshot(p)
    # An intact snapshot of an unknown newer schema is refused, not skipped like a corrupt one.
    with pytest.raises(ValueError, match="schema 3"):
        find_previous_snapshot(tmp_path, "2027-01-01")


@pytest.mark.parametrize("raw", ["VUS-low", "VUS-mid", "VUS-high"])
def test_vus_subtiers_map_to_vus_and_a_carried_one_is_not_a_change(raw):
    assert clinvar_class(raw) == "VUS" and is_tracked(clinvar_class(raw))
    new_entry = _var(raw)
    assert new_entry["class"] == "VUS" and new_entry["vus_subtier"] == raw
    # A snapshot written before the fix stored the sub-tier as "Other: VUS-high".
    old_entry = _var("Uncertain_significance")
    old_entry["class"] = f"Other: {raw}"
    old = _snap("2025-11-20", {"1-1000-A-G": old_entry})
    new = _snap("2026-11-25", {"1-1000-A-G": new_entry})
    assert diff_snapshots(old, new) == []


def test_stored_other_vus_subtier_is_mapped_when_loaded(tmp_path):
    entry = _var("Uncertain_significance")
    entry["class"] = "Other: VUS-high"
    write_snapshot(tmp_path / "a.json", _snap("2025-11-20", {"1-1000-A-G": entry}))
    v = load_snapshot(tmp_path / "a.json")["variants"]["1-1000-A-G"]
    assert v["class"] == "VUS" and v["vus_subtier"] == "VUS-high"
