"""W-11: an Ensembl VEP outage is reported as "not assessed", never as "none found".

Step 5's unreported-LoF scan, Step 8's partner rare-variant scan and the Step 13 snapshot each used to read VEP
api_error results as "nothing found". These tests run the real Steps 4, 5, 7, 8 and 13 on the synthetic inputs of
tests/test_chain_steps_04_13.py with an annotation API whose VEP calls fail. All data is synthetic.
"""

from __future__ import annotations

import importlib.util
import json
import shutil
import sys
import types
from datetime import date
from pathlib import Path
from typing import Any

import pandas as pd
import pytest

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from lib import api_client  # noqa: E402
from lib import snapshot as snaplib  # noqa: E402


def _load_chain_base():
    spec = importlib.util.spec_from_file_location("w11_chain_base", Path(__file__).resolve().parent / "test_chain_steps_04_13.py")
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


chain = _load_chain_base()
step4, step5, step7, step8, step13 = chain.step4, chain.step5, chain.step7, chain.step8, chain.step13
MALE, FEMALE = chain.MALE, chain.FEMALE
_VEP_ERROR = {"impact": "", "consequence": "", "hgvsc": "", "hgvsp": "", "vep_status": "api_error"}


class VepDownApi(chain.FakeApi):
    """The chain's FakeApi, but VEP answers api_error (as CachedAnnotationClient does after a failed request)
    for every variant not in `ok`."""

    def __init__(self, ok: tuple[str, ...] = ()) -> None:
        self.ok = set(ok)

    def query_ensembl_vep_batch(self, variants: list[tuple]) -> dict[str, dict[str, Any]]:
        answered = super().query_ensembl_vep_batch([v for v in variants if v[0] in self.ok])
        return {**{v[0]: dict(_VEP_ERROR) for v in variants if v[0] not in self.ok}, **answered}


def _run_steps(root: Path, mp: pytest.MonkeyPatch, api: chain.FakeApi, labels: tuple[str, ...]) -> None:
    for mod in (step4, step5, step7, step8):
        mp.setattr(mod, "REPO_ROOT", root)
        mp.setattr(mod, "REFERENCE_DIR", root / "data" / "reference")
    mp.setattr(step5, "CachedAnnotationClient", lambda *a, **k: api)
    mp.setattr(step8, "CachedAnnotationClient", lambda *a, **k: api)
    mp.setattr(step4, "GENCC_MIN_GENES", 1)
    for lbl in labels:
        with mp.context() as no_bcftools:  # Step 4 full scan; shutil is shared, so undo it afterwards
            no_bcftools.setattr(step4.shutil, "which", lambda _name: None)
            no_bcftools.setattr(sys, "argv", ["04", "--sample", lbl])
            step4.main()
        mp.setattr(sys, "argv", ["05", "--sample", lbl])
        step5.main()
        mp.setattr(sys, "argv", ["07", "--sample", lbl])
        step7.main()


@pytest.fixture(scope="module")
def vep_down_repo(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """Steps 4, 5, 7 for both partners and Step 8, with every VEP call failing."""
    root = tmp_path_factory.mktemp("w11_chain")
    chain._build_inputs(root)
    with pytest.MonkeyPatch.context() as mp:
        _run_steps(root, mp, VepDownApi(), (MALE, FEMALE))
        mp.setattr(sys, "argv", ["08", "--male", MALE, "--female", FEMALE])
        step8.main()
    return root


def _reports(root: Path, lbl: str) -> Path:
    return root / "results" / "reports" / lbl


def _section(md: str, start: str, end: str) -> str:
    return md.split(start, 1)[1].split(end, 1)[0]


# ------------------------------------------------------------------ Step 5


def test_step5_records_the_lof_scan_as_not_assessed(vep_down_repo: Path) -> None:
    enriched = json.loads((_reports(vep_down_repo, MALE) / "carrier_screen_enriched.json").read_text(encoding="utf-8"))
    assert enriched["novel_acmg_lof_status"] == "not_assessed"
    assert enriched["novel_acmg_lof_vep_unavailable"] == 1
    assert enriched["novel_acmg_lof"] == [] and enriched["novel_acmg_lof_carrier"] == []  # W-08's keys stay

    other = json.loads((_reports(vep_down_repo, FEMALE) / "carrier_screen_enriched.json").read_text(encoding="utf-8"))
    assert other["novel_acmg_lof_status"] == "assessed"  # no candidate call, so nothing was sent to VEP
    assert other["novel_acmg_lof_vep_unavailable"] == 0


def test_step5_report_says_not_assessed_instead_of_none_identified(vep_down_repo: Path) -> None:
    md = (_reports(vep_down_repo, MALE) / "carrier_screening_report.md").read_text(encoding="utf-8")
    summary_line = next(line for line in md.splitlines() if "Unreported rare `HIGH`-impact LoF variants" in line)
    assert summary_line.endswith(":** not assessed (VEP unavailable: 1 variant)")
    lof_section = _section(md, "### 2b.", "## 3.")
    assert "_Not assessed (VEP unavailable: 1 variant). Re-run Step 5 to retry._" in lof_section
    assert "None identified" not in lof_section


def test_step5_partial_vep_failure_lists_found_and_counts_the_rest(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    chain._build_inputs(tmp_path)
    proc = tmp_path / "data" / "processed" / MALE
    chain._vcf(proc / "snp_indel.variants.norm.vcf.gz", [
        "1\t1050\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ:AD\t0/1:30:99:15,15",
        "1\t3050\t.\tG\tA\t50\tPASS\t.\tGT:DP:GQ:AD\t0/1:30:99:15,15",
        "1\t3060\t.\tC\tT\t50\tPASS\t.\tGT:DP:GQ:AD\t0/1:30:99:15,15",
    ])
    _run_steps(tmp_path, monkeypatch, VepDownApi(ok=("1-3050-G-A",)), (MALE,))

    enriched = json.loads((_reports(tmp_path, MALE) / "carrier_screen_enriched.json").read_text(encoding="utf-8"))
    assert (enriched["novel_acmg_lof_status"], enriched["novel_acmg_lof_vep_unavailable"]) == ("partial", 1)
    assert [r["variant_id"] for r in enriched["novel_acmg_lof"]] == ["1-3050-G-A"]

    md = (_reports(tmp_path, MALE) / "carrier_screening_report.md").read_text(encoding="utf-8")
    summary_line = next(line for line in md.splitlines() if "Unreported rare `HIGH`-impact LoF variants" in line)
    assert summary_line.endswith(":** 1; not assessed (VEP unavailable: 1 variant)")
    lof_section = _section(md, "### 2b.", "## 3.")
    assert "`1:3050 G>A`" in lof_section
    assert "_Some calls were not assessed (VEP unavailable: 1 variant). Re-run Step 5 to retry._" in lof_section


def test_real_client_turns_a_raising_vep_request_into_a_not_assessed_count(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    chain._build_inputs(tmp_path)

    def refuse(*_a: Any, **_k: Any) -> None:
        raise ConnectionError("synthetic outage")

    monkeypatch.setattr(api_client.requests, "post", refuse)
    monkeypatch.setattr(api_client, "_backoff", lambda *_a: None)
    api = api_client.CachedAnnotationClient(tmp_path / "cache.json", refresh=True)
    stats: dict[str, int] = {}
    novel = step5.scan_novel_acmg_lof(
        tmp_path / "data" / "processed" / MALE / "snp_indel.variants.norm.vcf.gz",
        tmp_path / "data" / "reference" / "gencode.v46.cds.nochr.bed.gz",
        {"1-1050-A-G"}, api, scan_stats=stats,
    )
    assert novel == []
    assert stats == {"candidates": 1, "vep_unavailable": 1}
    assert step5.lof_scan_status(stats) == "not_assessed"


def test_lof_scan_status_values() -> None:
    assert step5.lof_scan_status({}) == "assessed"
    assert step5.lof_scan_status({"candidates": 3, "vep_unavailable": 0}) == "assessed"
    assert step5.lof_scan_status({"candidates": 3, "vep_unavailable": 1}) == "partial"
    assert step5.lof_scan_status({"candidates": 3, "vep_unavailable": 3}) == "not_assessed"
    assert step5.vep_not_assessed_text(2) == "not assessed (VEP unavailable: 2 variants)"


# ------------------------------------------------------------------ Step 8


def test_step8_plain_summary_lists_the_unassessed_scans(vep_down_repo: Path) -> None:
    plain = (vep_down_repo / "results/reports/couple/plain_language_summary.md").read_text(encoding="utf-8")
    assert step8.NOT_ASSESSED_HEADLINE in plain
    assert "- Partner rare-variant scan: Sample_A (VEP unavailable for 1 variant)" in plain
    assert "- Partner rare-variant scan: Partner_B (VEP unavailable for 1 variant)" in plain
    assert "- Unreported loss-of-function scan: Sample_A (VEP unavailable for 1 variant)" in plain
    assert "Unreported loss-of-function scan: Partner_B" not in plain
    assert "**Cleared**" not in plain
    assert "**Not fully checked:** 0 rare coding, 0 exonic SV(s); 1 variant not assessed (VEP unavailable)" in plain
    assert ("and scanned every coding exon and splice junction for rare unreported mutations; 2 variants in those "
            "genes could not be assessed because the annotation service (Ensembl VEP) was unavailable.") in plain
    assert "AND scanned every coding exon and splice junction for any rare unreported mutation." not in plain


def test_step8_technical_report_counts_the_unassessed_calls(vep_down_repo: Path) -> None:
    md = (vep_down_repo / "results/reports/couple/couple_carrier_screening_report.md").read_text(encoding="utf-8")
    audit = _section(md, "## 3. Reciprocal", "## 4.")
    assert "for any rare" not in audit
    assert "A call VEP could not annotate is not assessed and is counted in the table." in audit
    assert audit.count("None among the assessed calls; 1 variant not assessed (VEP unavailable)") == 2
    assert "_Partner rare-variant scan: 2 variants not assessed (VEP unavailable). Re-run Step 8 to retry._" in audit
    lof = _section(md, "### 5b.", "## 6.")
    assert "_None identified among the assessed calls._" in lof
    assert "- Sample_A: not assessed (VEP unavailable: 1 variant); see Step 5's carrier report." in lof

    payload = json.loads((vep_down_repo / "results/reports/couple/couple_carrier_screen.json").read_text(encoding="utf-8"))
    assert payload["lof_scan_vep_unavailable"] == {MALE: 1, FEMALE: 0}
    assert sorted(r["partner_vep_not_assessed"] for r in payload["partner_rescue"]) == [1, 1]
    tsv = pd.read_csv(vep_down_repo / "results/reports/couple/partner_gene_reciprocal_audit.tsv", sep="\t")
    assert list(tsv["partner_vep_not_assessed"]) == [1, 1]


def test_step8_rerender_from_json_keeps_the_not_assessed_entries(
    vep_down_repo: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(step8, "REPO_ROOT", vep_down_repo)
    monkeypatch.setattr(sys, "argv", ["08", "--male", MALE, "--female", FEMALE, "--from-existing-json"])
    step8.main()
    plain = (vep_down_repo / "results/reports/couple/plain_language_summary.md").read_text(encoding="utf-8")
    assert "- Partner rare-variant scan: Sample_A (VEP unavailable for 1 variant)" in plain
    assert "- Unreported loss-of-function scan: Sample_A (VEP unavailable for 1 variant)" in plain


def test_step8_scan_skips_and_counts_api_error_calls(tmp_path: Path) -> None:
    chain._build_inputs(tmp_path)
    vcf = tmp_path / "data" / "processed" / MALE / "snp_indel.variants.norm.vcf.gz"
    missed: list[str] = []
    out = step8.scan_partner_gene_for_rare_coding_variants(vcf, "BRCA1", "1", [(3000, 3100)], VepDownApi(),
                                                           not_assessed=missed)
    assert out == [] and missed == ["1-3050-G-A"]
    # VEP answering: found, nothing missed
    missed = []
    out = step8.scan_partner_gene_for_rare_coding_variants(vcf, "BRCA1", "1", [(3000, 3100)],
                                                           VepDownApi(ok=("1-3050-G-A",)), not_assessed=missed)
    assert [r["variant_id"] for r in out] == ["1-3050-G-A"] and missed == []


# ------------------------------------------------------------------ Snapshot (Step 13)


def _snap(run_date: str, lof: list[dict[str, Any]] | None) -> dict[str, Any]:
    return snaplib.build_snapshot(MALE, run_date, {"clinvar_date": run_date}, {}, lof, [], [], [])


_LOF = [{"variant_id": "1-3050-G-A", "gene": "BRCA1", "consequence": "stop_gained"}]


def test_snapshot_null_lof_on_either_side_gives_no_rows() -> None:
    assessed, unassessed = _snap("2026-01-15", _LOF), _snap("2027-01-15", None)
    assert unassessed["lof_rescues"] is None
    assert [r for r in snaplib.diff_snapshots(assessed, unassessed) if r["section"] == "lof_rescue"] == []
    assert [r for r in snaplib.diff_snapshots(unassessed, assessed) if r["section"] == "lof_rescue"] == []
    # Both assessed: the drop still shows
    rows = snaplib.diff_snapshots(assessed, _snap("2027-01-15", []))
    assert [(r["section"], r["note"]) for r in rows] == [("lof_rescue", "no longer a candidate")]


def test_changes_report_says_not_assessed() -> None:
    old, new = _snap("2026-01-15", _LOF), _snap("2027-01-15", None)
    md = snaplib.render_changes_report(MALE, old, new, snaplib.diff_snapshots(old, new))
    section = _section(md, "## Unreported loss-of-function candidates (Step 5)", "## Medication card")
    assert "Unreported loss-of-function scan not assessed in this run (VEP unavailable)." in section
    assert "no longer a candidate" not in md

    md = snaplib.render_changes_report(MALE, new, old, snaplib.diff_snapshots(new, old))
    section = _section(md, "## Unreported loss-of-function candidates (Step 5)", "## Medication card")
    assert ("Unreported loss-of-function scan not assessed in the last run (VEP unavailable), so there is nothing "
            "to compare.") in section
    assert "new candidate" not in md


@pytest.mark.parametrize("schema", [1, 2])
def test_load_snapshot_keeps_null_and_defaults_a_missing_key(tmp_path: Path, schema: int) -> None:
    snap = {**_snap("2027-01-15", None), "schema_version": schema}
    path = tmp_path / "null.json"
    snaplib.write_snapshot(path, snap)
    assert json.loads(path.read_text(encoding="utf-8"))["lof_rescues"] is None  # stored as JSON null
    assert snaplib.load_snapshot(path)["lof_rescues"] is None

    del snap["lof_rescues"]
    snaplib.write_snapshot(path, snap)
    assert snaplib.load_snapshot(path)["lof_rescues"] == {}  # an older file without the key: no candidates recorded


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="bcftools not installed (Step 13 needs it)")
def test_step13_stores_null_and_reports_no_removed_candidates(
    vep_down_repo: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    snap_dir = vep_down_repo / "data/snapshots" / MALE
    snaplib.write_snapshot(snap_dir / "2026-01-15.json", _snap("2026-01-15", _LOF))
    monkeypatch.setattr(step13, "REPO_ROOT", vep_down_repo)
    monkeypatch.setattr(step13, "datetime", types.SimpleNamespace(date=type("D", (date,), {
        "today": classmethod(lambda cls: cls(2027, 1, 15))})))
    monkeypatch.setattr(sys, "argv", ["13", "--sample", MALE, "--force"])
    step13.main()

    raw = json.loads((snap_dir / "2027-01-15.json").read_text(encoding="utf-8"))
    assert raw["lof_rescues"] is None
    tsv = pd.read_csv(_reports(vep_down_repo, MALE) / "changes_since_last_run.tsv", sep="\t")
    assert "lof_rescue" not in set(tsv["section"])
    md = (_reports(vep_down_repo, MALE) / "changes_since_last_run.md").read_text(encoding="utf-8")
    assert "Unreported loss-of-function scan not assessed in this run (VEP unavailable)." in md
