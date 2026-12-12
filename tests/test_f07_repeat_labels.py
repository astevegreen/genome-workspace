"""Step 10 repeat labels (carrier note, RFC1 motif note, borderline CI) and DEPTH_SUPPORTS SV verdicts (F-07, D-8).

Everything here is synthetic: made-up ExpansionHunter outputs and SV rows, generic labels.
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path
from typing import Any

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


step10 = _load_script_module("10_bam_blind_spots.py", "step10_f07_under_test")

CARRIER = "One allele in the expanded range; this condition is recessive, so one allele means carrier status."
RFC1 = "Expanded repeat, motif not determined. Only some motifs cause CANVAS (recessive); confirm with a clinical test."


def _eh(calls: dict[str, tuple[str, str]], sex: str = "Female") -> dict[str, Any]:
    """Parse a synthetic ExpansionHunter output (locus -> (genotype, confidence interval))."""
    raw = {
        "SampleParameters": {"Sex": sex},
        "LocusResults": {
            locus: {"Coverage": 30.0, "Variants": {locus: {
                "Genotype": gt, "GenotypeConfidenceInterval": ci, "RepeatUnit": "GAA", "ReferenceRegion": "9:1-30",
            }}}
            for locus, (gt, ci) in calls.items()
        },
    }
    return step10.parse_expansion_hunter(raw, sex[0], Path("synthetic.json"))


def _rows(eh: dict[str, Any]) -> dict[str, dict[str, Any]]:
    return {r["locus"]: r for r in eh["loci"]}


def _table_row(md: str, locus: str) -> list[str]:
    line = next(ln for ln in md.splitlines() if ln.startswith(f"| **{locus}** |"))
    return [c.strip() for c in line.strip("|").split("|")]


def _report(eh: dict[str, Any], sv: list[dict[str, Any]] | None = None) -> str:
    return step10.render_bam_report("synthetic", Path("synthetic.bam"), eh, {}, {}, sv or [], [])


# ------------------------------------------------------------------------------------------- notes (D-8a, D-8b)

def test_recessive_locus_with_one_expanded_allele_reads_carrier() -> None:
    eh = _eh({"FXN": ("9/700", "8-10/650-750"), "HTT": ("17/42", "16-18/41-43")})
    rows = _rows(eh)
    assert rows["FXN"]["note"] == CARRIER
    assert rows["HTT"]["note"] == ""  # dominant: no carrier wording
    md = _report(eh)
    assert _table_row(md, "FXN")[-1] == CARRIER
    assert _table_row(md, "HTT")[-1] == "-"
    # The classification value Step 8 reads is unchanged
    assert rows["FXN"]["classification"] == "EXPANDED_PATHOGENIC_RANGE"


def test_recessive_locus_with_two_expanded_alleles_has_no_carrier_note() -> None:
    assert _rows(_eh({"FXN": ("700/800", "650-750/750-850")}))["FXN"]["note"] == ""


def test_rfc1_expanded_reads_motif_note() -> None:
    both = _rows(_eh({"RFC1": ("500/600", "450-550/550-650")}))["RFC1"]
    assert both["note"] == RFC1
    one = _rows(_eh({"RFC1": ("20/600", "19-21/550-650")}))["RFC1"]
    assert one["note"] == f"{RFC1} {CARRIER}"
    assert _rows(_eh({"RFC1": ("20/30", "19-21/29-31")}))["RFC1"]["note"] == ""


@pytest.mark.parametrize(("locus", "moi", "n", "expected"), [
    ("FXN", "AR", 1, CARRIER), ("FXN", "AR", 0, ""), ("FXN", "AR", None, ""), ("HTT", "AD", 1, ""),
    ("PABPN1", "AD/AR", 1, ""), ("RFC1", "AR", 2, RFC1),
])
def test_repeat_note(locus: str, moi: str, n: int | None, expected: str) -> None:
    assert step10.repeat_note(locus, moi, n) == expected


def test_note_computed_for_payload_stored_before_the_key() -> None:
    eh = _eh({"FXN": ("9/700", "8-10/650-750")})
    for r in eh["loci"]:
        r.pop("note")
        r.pop("borderline")
    assert _table_row(_report(eh), "FXN")[-1] == CARRIER


# --------------------------------------------------------------------------------------------- borderline (D-8c)

def test_ci_crossing_a_cutoff_is_borderline() -> None:
    # HTT: normal to 26, pathogenic from 36. 35 with CI 34-37 crosses the pathogenic cutoff.
    eh = _eh({"HTT": ("17/35", "16-18/34-37"), "DMPK": ("5/12", "4-6/11-13")})
    rows = _rows(eh)
    assert rows["HTT"]["borderline"] is True and rows["HTT"]["classification"] == "INTERMEDIATE"
    assert rows["DMPK"]["borderline"] is False
    md = _report(eh)
    assert _table_row(md, "HTT")[6] == "**INTERMEDIATE** (borderline)"
    assert _table_row(md, "DMPK")[6] == "**NORMAL**"


def test_ci_crossing_changes_expanded_allele_count_only() -> None:
    # Both ends of the larger allele are expanded; the smaller allele's CI crosses 66, so the count may be 1 or 2
    assert step10.repeat_ci_borderline("FXN", "60-70/700-800") is True
    assert step10.repeat_ci_borderline("FXN", "8-10/700-800") is False


@pytest.mark.parametrize("ci", ["", "x", "30", "a-b/1-2", "1-2/"])
def test_unparsable_ci_is_not_borderline(ci: str) -> None:
    assert step10.repeat_ci_borderline("HTT", ci) is False


def test_unknown_locus_and_no_call_are_not_borderline() -> None:
    assert step10.repeat_ci_borderline("NOT_A_LOCUS", "1-100/1-100") is False
    assert _rows(_eh({"HTT": ("./.", "30-40")}))["HTT"]["borderline"] is False


def test_fmr1_premutation_cutoff_borderline() -> None:
    assert step10.repeat_ci_borderline("FMR1", "29-31/50-58") is True
    assert step10.repeat_ci_borderline("FMR1", "29-31/60-70") is False


# ------------------------------------------------------------------------------------------ SV verdicts (D-8d)

def test_depth_verdicts_read_depth_supports() -> None:
    c = step10.classify_sv_bam_support
    assert c("DEL", 0.05, 60.0, 0, 0) == "DEPTH_SUPPORTS_HOM_DEL"
    assert c("DEL", 0.5, 60.0, 0, 0) == "DEPTH_SUPPORTS_HET_DEL"
    assert c("DUP", 1.5, 60.0, 0, 0) == "DEPTH_SUPPORTS_DUP_GAIN"


@pytest.mark.parametrize(("stored", "now"), [
    ("CONFIRMED_HOM_DEL", "DEPTH_SUPPORTS_HOM_DEL"), ("CONFIRMED_HET_DEL", "DEPTH_SUPPORTS_HET_DEL"),
    ("CONFIRMED_DUP_GAIN", "DEPTH_SUPPORTS_DUP_GAIN"), ("NO_FLANK_COVERAGE", "NO_FLANK_COVERAGE"),
    ("DEPTH_SUPPORTS_HET_DEL", "DEPTH_SUPPORTS_HET_DEL"),
])
def test_stored_verdicts_render_in_current_wording(stored: str, now: str) -> None:
    assert step10.current_sv_verdict(stored) == now
    sv = [{"cds_genes": "GENEA", "svtype": "DEL", "chrom": "1", "start": 1000, "end": 2000, "gt_or_cn": "0/1",
           "length_bp": 1000, "inside_dp": 15.0, "flank_dp": 30.0, "depth_ratio": 0.5, "mapq_inside": 60.0,
           "clipped_reads": 0, "discordant_pairs": 0, "bam_verdict": stored}]
    md = _report({"status": "NOT_RUN", "error": "synthetic"}, sv)
    assert f"**{now}** |" in md and "CONFIRMED" not in md
