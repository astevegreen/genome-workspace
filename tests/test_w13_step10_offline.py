"""W-13: with the alignment link dangling (drive unplugged), Step 10 re-renders from its cached caller outputs.

Synthetic data only: made-up caller outputs, a symlink to a path that does not exist, and a stored JSON.
"""

from __future__ import annotations

import datetime
import importlib.util
import json
import os
import sys
from pathlib import Path
from typing import Any

import pytest

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

EARLIER = "2026-11-25"  # the synthetic date of the earlier BAM run


@pytest.fixture()
def step10():
    spec = importlib.util.spec_from_file_location("step10_w13_mod", SCRIPT_DIR / "10_bam_blind_spots.py")
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# Synthetic caller outputs, built up front under neutral names
EH_OUTPUT = {
    "SampleParameters": {"SampleId": "synthetic", "Sex": "Female"},
    "LocusResults": {
        "HTT": {"Coverage": 30.0, "Variants": {"HTT": {"Genotype": "17/19", "RepeatUnit": "CAG",
                                                       "ReferenceRegion": "4:1000-1030"}}},
        # 7 GCG units: classified with the current (W-02) cutoffs, not the stored run's
        "PABPN1": {"Coverage": 30.0, "Variants": {"PABPN1": {"Genotype": "6/7", "RepeatUnit": "GCG",
                                                             "ReferenceRegion": "14:2000-2018"}}},
    },
}
SMN_TABLE = "Sample\tisSMA\tisCarrier\tSMN1_CN\tSMN2_CN\nsynthetic\tFalse\tFalse\t2\t2\n"
CYRIUS_TABLE = "Sample\tGenotype\tFilter\nsynthetic\t*1/*2\tPASS\n"
T1K_TABLE = (
    "HLA-A\t2\tHLA-A*01:01\t10\t30\tHLA-A*02:01\t9\t30\t.\n"
    "HLA-B\t2\tHLA-B*07:02\t10\t30\tHLA-B*08:01\t9\t30\t.\n"
)


def _stored_payload(**over: Any) -> dict[str, Any]:
    """A bam_blind_spots.json as an earlier BAM run wrote it, with old wording in every caller section."""
    old = {"status": "OK", "tool": "old", "interpretation": "OLD SMN WORDING", "smn1_cn": "9", "smn2_cn": "9",
           "smn2_delta7_8_cn": "0", "is_sma": "False", "is_carrier": "False", "g27134tg": "x"}
    payload = {
        "sample": "sample_a",
        "run_date": EARLIER,
        "alignment_file": "s.bam",
        "sex": "F",
        "has_chr_contigs": False,
        "expansion_hunter": {"status": "OK", "n_loci": 1, "n_flagged": 0, "sex_used": "Female", "flagged": [],
                             "loci": [{"locus": "OLD_LOCUS", "condition": "", "repeat_unit": "CAG", "genotype": "1/1",
                                       "ci": "", "normal_max": 5, "classification": "OLD_CLASS", "coverage": 1.0}]},
        "smn": old,
        "cyrius_cyp2d6": {"status": "ERROR", "error": "old cyrius"},
        "hla_t1k": {"status": "ERROR", "error": "old t1k"},
        "hla_associations": [],
        "ugt1a1_ta_repeat": {"status": "OK", "diplotype": "STORED_DIPLOTYPE", "counts": {"6": 12, "7": 10},
                             "spanning_fragments": 22, "min_spanning": 8, "partial_reads": 0,
                             "noncanonical_fragments": 0, "mate_conflict_fragments": 0, "lod": 3.0, "min_lod": 2.0},
        "identity_qc": {"status": "PASS", "summary": "ok", "run_date": EARLIER},
        "sv_verification": [{"source": "synthetic", "chrom": "1", "start": 1000, "end": 5000, "length_bp": 4000,
                             "svtype": "DEL", "gt_or_cn": "0/1", "cds_genes": "GENE_X", "inside_dp": 15.0,
                             "flank_dp": 30.0, "depth_ratio": 0.5, "mapq_inside": 60.0, "clipped_reads": 3,
                             "discordant_pairs": 4, "bam_verdict": "STORED_VERDICT"}],
        "phasing_checks": [],
    }
    payload.update(over)
    return payload


def _setup(step10, tmp_path: Path, monkeypatch, *, cache: bool = True, stored: dict | None = None,
           callers: tuple[str, ...] = ("eh", "smn", "cyrius", "t1k")) -> dict[str, Path]:
    monkeypatch.setattr(step10, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(sys, "argv", ["step10", "--sample", "s"])
    monkeypatch.setattr(step10, "get_sample_sex", lambda label: "F")
    monkeypatch.setattr(step10, "load_identity_qc", lambda rep: {"status": "PASS", "summary": "ok", "run_date": "d"})
    monkeypatch.setattr(step10, "bam_verified", lambda rep, bam: (True, "ok"))
    align = tmp_path / "data" / "alignments" / "s"
    align.mkdir(parents=True)
    link = align / "s.bam"
    link.symlink_to(tmp_path / "unplugged_drive" / "s.bam")  # dangling: the drive is not mounted
    work = tmp_path / "data" / "processed" / "s" / "bam_callers"
    rep = tmp_path / "results" / "reports" / "s"
    rep.mkdir(parents=True)
    if stored is not None:
        (rep / "bam_blind_spots.json").write_text(json.dumps(stored), encoding="utf-8")
    (rep / "hla_disease_associations.tsv").write_text("stale\n", encoding="utf-8")
    if cache:
        work.mkdir(parents=True)
        (work / "alignment.json").write_text(json.dumps({"alignment_target": str(link.resolve()), "size": 9}),
                                             encoding="utf-8")
        files = {
            "eh": (work / "expansion_hunter" / "s.json", json.dumps(EH_OUTPUT)),
            "smn": (work / "smn_caller" / "s.tsv", SMN_TABLE),
            "cyrius": (work / "cyrius" / "s.tsv", CYRIUS_TABLE),
            "t1k": (work / "t1k" / "s_genotype.tsv", T1K_TABLE),
        }
        for name in callers:
            path, text = files[name]
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding="utf-8")
    return {"rep": rep, "work": work, "link": link}


def _normal_payload_keys(step10, tmp_path: Path, monkeypatch) -> set[str]:
    """The keys a normal (alignment readable) run writes, with every caller mocked."""
    monkeypatch.setattr(step10, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(sys, "argv", ["step10", "--sample", "s"])
    d = tmp_path / "data" / "alignments" / "s"
    d.mkdir(parents=True)
    (d / "s.bam").write_bytes(b"synthetic")
    monkeypatch.setattr(step10, "bam_verified", lambda rep, bam: (True, ""))
    monkeypatch.setattr(step10, "load_identity_qc", lambda rep: {"status": "PASS"})
    monkeypatch.setattr(step10, "get_sample_sex", lambda label: "F")
    monkeypatch.setattr(step10, "detect_bam_has_chr", lambda bam: False)
    off = {"status": "TOOL_NOT_FOUND", "error": "x"}
    for name in ("run_expansion_hunter", "run_smn_caller", "run_cyrius", "run_t1k_hla"):
        monkeypatch.setattr(step10, name, lambda *a: off)
    monkeypatch.setattr(step10, "analyze_ta_repeat", lambda *a, **k: {"status": "NO_READS"})
    step10.main()
    payload = json.loads((tmp_path / "results" / "reports" / "s" / "bam_blind_spots.json").read_text(encoding="utf-8"))
    assert payload["rerendered_from_cache"] is False
    assert payload["bam_run_date"] == payload["run_date"] == datetime.date.today().isoformat()
    return set(payload)


def test_dangling_link_rerenders_from_cached_caller_outputs(step10, tmp_path: Path, monkeypatch, capsys) -> None:
    p = _setup(step10, tmp_path, monkeypatch, stored=_stored_payload())
    step10.main()
    out = capsys.readouterr().out
    assert "points to a missing file" in out and f"cached caller outputs of the {EARLIER} BAM run" in out

    payload = json.loads((p["rep"] / "bam_blind_spots.json").read_text(encoding="utf-8"))
    assert payload["rerendered_from_cache"] is True and payload["bam_run_date"] == EARLIER
    assert payload["run_date"] == datetime.date.today().isoformat()
    # Caller outputs re-read with the current code
    by_locus = {r["locus"]: r for r in payload["expansion_hunter"]["loci"]}
    assert set(by_locus) == {"HTT", "PABPN1"}
    assert by_locus["PABPN1"]["classification"] == "EXPANDED_PATHOGENIC_RANGE"
    assert payload["smn"]["interpretation"].startswith("NON_CARRIER_LOW_RISK")
    assert payload["cyrius_cyp2d6"]["status"] == "OK" and payload["cyrius_cyp2d6"]["genotype"] == "*1/*2"
    assert payload["hla_t1k"]["status"] == "OK" and len(payload["hla_associations"]) == 2
    # Alignment-only parts as the earlier run stored them
    assert payload["sv_verification"][0]["bam_verdict"] == "STORED_VERDICT"
    assert payload["ugt1a1_ta_repeat"]["diplotype"] == "STORED_DIPLOTYPE"
    assert payload["has_chr_contigs"] is False and payload["alignment_file"] == "s.bam"

    report = (p["rep"] / "bam_blind_spots_report.md").read_text(encoding="utf-8")
    head = report.split("## 1.")[0]
    assert f"(not available in this run; results from the {EARLIER} BAM run)" in head
    assert "**Alignment not available in this run.**" in head
    assert f"re-rendered from the cached caller outputs of the {EARLIER} BAM run" in head
    assert "OLD SMN WORDING" not in report and "OLD_CLASS" not in report and "NON_CARRIER_LOW_RISK" in report
    assert "| **PABPN1** |" in report and "STORED_VERDICT" in report and "STORED_DIPLOTYPE" in report
    note = f"_From the {EARLIER} BAM run: this part needs the alignment, so it is shown as that run stored it._"
    sections = {s.split("\n")[0]: s for s in report.split("\n## ")[1:]}
    marked = {title.split(".")[0] for title, body in sections.items() if note in body}
    assert marked == {"4", "5", "8"}  # SV verification, phasing, UGT1A1; not the re-read callers
    # TSVs rewritten from this render
    assert (p["rep"] / "hla_disease_associations.tsv").read_text(encoding="utf-8").startswith("trait")
    assert "PABPN1" in (p["rep"] / "bam_repeat_expansions.tsv").read_text(encoding="utf-8")
    assert "STORED_VERDICT" in (p["rep"] / "bam_sv_verification.tsv").read_text(encoding="utf-8")


def test_rerendered_json_has_the_normal_keys(step10, tmp_path: Path, monkeypatch) -> None:
    p = _setup(step10, tmp_path / "offline", monkeypatch, stored=_stored_payload())
    step10.main()
    offline = set(json.loads((p["rep"] / "bam_blind_spots.json").read_text(encoding="utf-8")))
    assert offline == _normal_payload_keys(step10, tmp_path / "normal", monkeypatch)


def test_a_second_rerender_keeps_the_original_bam_run_date(step10, tmp_path: Path, monkeypatch) -> None:
    p = _setup(step10, tmp_path, monkeypatch, stored=_stored_payload())
    step10.main()
    step10.main()  # reads the JSON the first re-render wrote, whose run_date is today
    payload = json.loads((p["rep"] / "bam_blind_spots.json").read_text(encoding="utf-8"))
    assert payload["bam_run_date"] == EARLIER and payload["rerendered_from_cache"] is True
    assert payload["sv_verification"][0]["bam_verdict"] == "STORED_VERDICT"
    assert f"results from the {EARLIER} BAM run" in (p["rep"] / "bam_blind_spots_report.md").read_text(encoding="utf-8")


def test_a_caller_with_no_cached_output_is_shown_as_stored(step10, tmp_path: Path, monkeypatch) -> None:
    p = _setup(step10, tmp_path, monkeypatch, stored=_stored_payload(), callers=("eh", "smn", "cyrius"))
    step10.main()
    payload = json.loads((p["rep"] / "bam_blind_spots.json").read_text(encoding="utf-8"))
    assert payload["hla_t1k"] == {"status": "ERROR", "error": "old t1k"} and payload["hla_associations"] == []
    assert not (p["rep"] / "hla_disease_associations.tsv").exists()
    report = (p["rep"] / "bam_blind_spots_report.md").read_text(encoding="utf-8")
    section6 = report.split("## 6.")[1].split("## 7.")[0]
    assert f"_From the {EARLIER} BAM run: no cached caller output to re-read, so it is shown as that run stored it._" \
        in section6


def test_cached_expansion_hunter_for_another_sex_is_not_reused(step10, tmp_path: Path, monkeypatch) -> None:
    p = _setup(step10, tmp_path, monkeypatch, stored=_stored_payload())
    monkeypatch.setattr(step10, "get_sample_sex", lambda label: "M")
    step10.main()
    eh = json.loads((p["rep"] / "bam_blind_spots.json").read_text(encoding="utf-8"))["expansion_hunter"]
    assert eh["status"] == "STALE_CACHE" and "different sex setting" in eh["error"]
    assert not (p["rep"] / "bam_repeat_expansions.tsv").exists()


def test_no_cache_keeps_the_old_skip(step10, tmp_path: Path, monkeypatch, capsys) -> None:
    p = _setup(step10, tmp_path, monkeypatch, cache=False, stored=_stored_payload())
    monkeypatch.setattr(step10, "bam_verified", lambda *a: pytest.fail("must not get this far"))
    before = (p["rep"] / "bam_blind_spots.json").read_text(encoding="utf-8")
    step10.main()
    out = capsys.readouterr().out
    assert "points to a missing file" in out
    assert "No cached caller outputs to re-render from: skipping Step 10 and keeping previous BAM results." in out
    assert (p["rep"] / "bam_blind_spots.json").read_text(encoding="utf-8") == before
    assert not (p["rep"] / "bam_blind_spots_report.md").exists()


@pytest.mark.parametrize("case, why", [
    ("no_stored_json", "No readable bam_blind_spots.json from an earlier BAM run"),
    ("other_stamp", "The cached caller outputs were made from a different alignment file"),
    ("other_alignment", "The stored BAM results are from a different alignment file"),
    ("identity", "Its BAM results can't be re-rendered: sample identity QC failed (synthetic)"),
])
def test_rerender_refused_keeps_previous_results(step10, tmp_path: Path, monkeypatch, capsys, case, why) -> None:
    stored = None if case == "no_stored_json" else _stored_payload(
        alignment_file="other.bam" if case == "other_alignment" else "s.bam")
    p = _setup(step10, tmp_path, monkeypatch, stored=stored)
    if case == "other_stamp":
        (p["work"] / "alignment.json").write_text(json.dumps({"alignment_target": "/elsewhere/x.bam"}), encoding="utf-8")
    if case == "identity":
        monkeypatch.setattr(step10, "bam_verified", lambda rep, bam: (False, "sample identity QC failed (synthetic)"))
    step10.main()
    assert f"{why}: skipping Step 10 and keeping previous BAM results." in capsys.readouterr().out
    assert not (p["rep"] / "bam_blind_spots_report.md").exists()
    assert (p["rep"] / "hla_disease_associations.tsv").read_text(encoding="utf-8") == "stale\n"


def test_bam_run_date_falls_back_to_the_cache_stamp(step10, tmp_path: Path, monkeypatch) -> None:
    p = _setup(step10, tmp_path, monkeypatch, stored=_stored_payload(run_date="not a date"))
    stamp = p["work"] / "alignment.json"
    when = datetime.datetime(2026, 10, 1, 12, 0).timestamp()
    os.utime(stamp, (when, when))
    step10.main()
    payload = json.loads((p["rep"] / "bam_blind_spots.json").read_text(encoding="utf-8"))
    assert payload["bam_run_date"] == "2026-10-01"


def test_normal_report_has_no_rerender_wording(step10, tmp_path: Path) -> None:
    md = step10.render_bam_report("t", tmp_path / "t.bam", {}, {}, {}, [], [])
    assert "not available in this run" not in md and "_From the" not in md
