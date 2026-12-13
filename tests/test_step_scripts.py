"""Orchestration tests for the step entry scripts 03, 11, 12 and 13 (argument handling, file discovery, skip paths,
output writing and exit codes).

Each script runs against a fabricated repo in tmp_path (REPO_ROOT and the path constants are monkeypatched). Every
external tool is faked: bcftools, PharmCAT, the browser and the BAM reader never run. Sample labels, genes and calls
are synthetic.
"""

from __future__ import annotations

import contextlib
import datetime
import importlib.util
import json
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import pandas as pd
import pytest

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from lib.snapshot import SCHEMA_VERSION, load_snapshot, variant_entry, write_snapshot


def _load_script_module(filename: str, mod_name: str):
    spec = importlib.util.spec_from_file_location(mod_name, SCRIPT_DIR / filename)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


step3 = _load_script_module("03_sample_identity_qc.py", "step3_identity_under_test")
step11 = _load_script_module("11_pharmcat_crosscheck.py", "step11_pharmcat_under_test")
step12 = _load_script_module("12_render_pdfs.py", "step12_pdfs_under_test")
step13 = _load_script_module("13_annual_snapshot.py", "step13_snapshot_under_test")

TODAY = datetime.date.today().isoformat()


def _run(monkeypatch, mod, *argv: str) -> int:
    """Run mod.main() with argv; return the exit code (0 when main returns normally)."""
    monkeypatch.setattr(sys, "argv", [mod.__name__, *argv])
    try:
        mod.main()
    except SystemExit as exc:
        return exc.code if isinstance(exc.code, int) else 1
    return 0


def _samples_tsv(root: Path, rows: list[tuple[str, str, str]]) -> Path:
    path = root / "config" / "samples.tsv"
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = ["label\tsample_id\tsex"] + ["\t".join(r) for r in rows]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def _touch(path: Path, data: bytes = b"x") -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)
    return path


# --- Step 3: sample identity QC ------------------------------------------------------------------------------------

@pytest.fixture
def s3(tmp_path, monkeypatch):
    """A fabricated repo for Step 3 with two samples; the BAM reader, bcftools and sex inference are faked."""
    monkeypatch.setattr(step3, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(step3, "SAMPLES_TSV", _samples_tsv(tmp_path, [("sampleA", "SID_A", "M"), ("sampleB", "SID_B", "F")]))
    for label in ("sampleA", "sampleB"):
        _touch(step3.variants_vcf(label))
    state: dict[str, Any] = {"vcf_sex": "M", "bam_sex": "M", "checks": [], "results": {}}

    monkeypatch.setattr(step3, "vcf_chrx_metrics", lambda vcf: {"chrx_het_fraction": 0.01})
    monkeypatch.setattr(step3, "sex_from_vcf", lambda m: state["vcf_sex"])
    monkeypatch.setattr(step3, "index_stats", lambda bam: [("1", 1000, 500), ("X", 500, 120), ("Y", 300, 40)])
    monkeypatch.setattr(step3, "coverage_ratios", lambda stats: {"x_ratio": 0.5, "y_ratio": 0.4})
    monkeypatch.setattr(step3, "sex_from_coverage", lambda x, y: state["bam_sex"])

    header = SimpleNamespace(to_dict=lambda: {"RG": [{"ID": "rg1", "SM": "SID_A"}]})
    monkeypatch.setattr(step3, "open_alignment",
                        lambda bam, ref: contextlib.nullcontext(SimpleNamespace(references=["chr1", "chrX"], header=header)))

    def fake_check(bam, vcf, fasta, work, has_chr, bcftools):
        label = vcf.parent.name
        state["checks"].append((label, has_chr))
        status = state["results"].get(label, "MATCH")
        disc = {"MATCH": 0.004, "MISMATCH": 0.4, "INCONCLUSIVE": 0.1}[status]
        return {"compared": 1000, "matching": int(1000 * (1 - disc)), "discordance": disc, "status": status}

    monkeypatch.setattr(step3, "check_bam_against", fake_check)
    state["rep"] = tmp_path / "results" / "reports" / "sampleA"
    return state


def _qc(state) -> dict:
    return json.loads((state["rep"] / "sample_identity_qc.json").read_text(encoding="utf-8"))


def test_step3_unknown_sample_and_missing_vcf_exit_nonzero(s3, monkeypatch, tmp_path):
    assert _run(monkeypatch, step3, "--sample", "nobody") == 1
    step3.variants_vcf("sampleA").unlink()
    assert _run(monkeypatch, step3, "--sample", "sampleA") == 1
    assert not (s3["rep"] / "sample_identity_qc.json").exists()


def test_step3_without_alignment_passes_on_vcf_sex_and_marks_bam_not_checked(s3, monkeypatch):
    assert _run(monkeypatch, step3, "--sample", "sampleA") == 0
    qc = _qc(s3)
    assert qc["status"] == "PASS"
    assert qc["bam_check"] == {"status": "NOT_CHECKED", "reason": "no BAM/CRAM in data/alignments"}
    assert set(qc["sex_check"]) == {"declared", "vcf"}
    assert s3["checks"] == []
    assert "NOT CHECKED" in (s3["rep"] / "sample_identity_qc.md").read_text(encoding="utf-8")


def test_step3_match_writes_idxstats_and_read_group_check(s3, monkeypatch, tmp_path):
    _touch(tmp_path / "data" / "alignments" / "sampleA" / "sampleA.bam")
    assert _run(monkeypatch, step3, "--sample", "sampleA") == 0
    qc = _qc(s3)
    assert qc["status"] == "PASS"
    bam = qc["bam_check"]
    assert (bam["status"], bam["alignment"], bam["carried_over"]) == ("MATCH", "sampleA.bam", False)
    assert bam["read_group_samples"] == ["SID_A"] and bam["read_group_matches"] is True
    assert "other_samples" not in bam
    assert s3["checks"] == [("sampleA", True)]  # chr-prefixed BAM, only its own VCF tried
    idx = (tmp_path / "results" / "qc" / "sampleA" / "bam.idxstats.tsv").read_text(encoding="utf-8")
    assert idx.splitlines()[0] == "1\t1000\t500\t0"
    assert qc["summary"] == "BAM matches the VCF; genetic sex M matches samples.tsv."


def test_step3_reuses_unchanged_bam_check_unless_forced(s3, monkeypatch, tmp_path):
    _touch(tmp_path / "data" / "alignments" / "sampleA" / "sampleA.bam")
    assert _run(monkeypatch, step3, "--sample", "sampleA") == 0
    assert _run(monkeypatch, step3, "--sample", "sampleA") == 0
    assert len(s3["checks"]) == 1  # second run reused the check
    assert _run(monkeypatch, step3, "--sample", "sampleA", "--force") == 0
    assert len(s3["checks"]) == 2


def test_step3_mismatch_names_the_swap_and_exits_1(s3, monkeypatch, tmp_path, capsys):
    _touch(tmp_path / "data" / "alignments" / "sampleA" / "sampleA.bam")
    s3["results"] = {"sampleA": "MISMATCH", "sampleB": "MATCH"}
    assert _run(monkeypatch, step3, "--sample", "sampleA") == 1
    qc = _qc(s3)
    assert qc["status"] == "FAIL"
    assert [(o["label"], o["status"]) for o in qc["bam_check"]["other_samples"]] == [("sampleB", "MATCH")]
    assert "the BAM matches sampleB's VCF instead" in qc["summary"]
    assert "SAMPLE IDENTITY QC FAILED" in capsys.readouterr().err


def test_step3_sex_mismatch_fails_even_without_alignment(s3, monkeypatch):
    s3["vcf_sex"] = "F"
    assert _run(monkeypatch, step3, "--sample", "sampleA") == 1
    qc = _qc(s3)
    assert qc["status"] == "FAIL" and "does NOT match samples.tsv (M)" in qc["summary"]


def test_step3_unclear_sex_warns_and_exits_0(s3, monkeypatch):
    s3["vcf_sex"] = "UNCLEAR"
    assert _run(monkeypatch, step3, "--sample", "sampleA") == 0
    assert _qc(s3)["status"] == "WARN"


def test_step3_carries_previous_check_over_when_alignment_link_is_dangling(s3, monkeypatch, tmp_path):
    bam = _touch(tmp_path / "data" / "alignments" / "sampleA" / "sampleA.bam")
    assert _run(monkeypatch, step3, "--sample", "sampleA") == 0
    bam.unlink()  # what a symlink to an unplugged drive looks like to the script: same target, not there
    monkeypatch.setattr(step3, "find_alignment", lambda label: bam)
    assert _run(monkeypatch, step3, "--sample", "sampleA") == 0
    qc = _qc(s3)
    assert qc["bam_check"]["status"] == "MATCH" and qc["bam_check"]["carried_over"] is True
    assert "drive not mounted" in qc["bam_check"]["reason"]
    assert qc["sex_check"]["bam"]["inferred"] == "M"  # BAM sex carried over too
    assert len(s3["checks"]) == 1


def test_step3_does_not_carry_a_match_to_another_target(s3, monkeypatch, tmp_path):
    bam = _touch(tmp_path / "data" / "alignments" / "sampleA" / "sampleA.bam")
    assert _run(monkeypatch, step3, "--sample", "sampleA") == 0
    monkeypatch.setattr(step3, "find_alignment", lambda label: bam.with_name("other.bam"))
    assert _run(monkeypatch, step3, "--sample", "sampleA") == 0
    qc = _qc(s3)
    assert qc["bam_check"]["status"] == "NOT_CHECKED" and "different file" in qc["bam_check"]["reason"]
    assert "bam" not in qc["sex_check"]


def test_step3_keeps_a_failure_when_the_link_target_changes_but_is_missing(s3, monkeypatch, tmp_path):
    bam = _touch(tmp_path / "data" / "alignments" / "sampleA" / "sampleA.bam")
    s3["results"] = {"sampleA": "MISMATCH"}
    assert _run(monkeypatch, step3, "--sample", "sampleA") == 1
    monkeypatch.setattr(step3, "find_alignment", lambda label: bam.with_name("other.bam"))
    assert _run(monkeypatch, step3, "--sample", "sampleA") == 1
    assert _qc(s3)["status"] == "FAIL"


def test_step3_find_alignment_prefers_bam_then_cram(tmp_path, monkeypatch):
    monkeypatch.setattr(step3, "REPO_ROOT", tmp_path)
    assert step3.find_alignment("sampleA") is None
    d = tmp_path / "data" / "alignments" / "sampleA"
    _touch(d / "b.cram")
    assert step3.find_alignment("sampleA").name == "b.cram"
    _touch(d / "z.bam")
    assert step3.find_alignment("sampleA").name == "z.bam"


# --- Step 11: PharmCAT cross-check ---------------------------------------------------------------------------------

CALLS_TSV = "Gene\tSource Diplotype\tPhenotype\tActivity Score\tMissing positions\nGENEX\t*1/*1\tNormal Metabolizer\t\tno\n"


@pytest.fixture
def s11(tmp_path, monkeypatch):
    monkeypatch.setattr(step11, "REPO_ROOT", tmp_path)
    _samples_tsv(tmp_path, [("sampleA", "SID_A", "M")])
    proc = tmp_path / "data" / "processed" / "sampleA"
    rep = tmp_path / "results" / "reports" / "sampleA"
    _touch(proc / "snp_indel.genome.vcf.gz")
    _touch(proc / "snp_indel.variants.norm.vcf.gz")
    rep.mkdir(parents=True)
    pd.DataFrame([{"gene": "GENEX", "diplotype": "*1/*1", "phenotype": "Normal Metabolizer", "tier": ""}]).to_csv(
        rep / "pgx_medication_card.tsv", sep="\t", index=False)
    positions = _touch(tmp_path / "tools" / "pharmcat_positions_9.9.9.vcf.bgz")
    monkeypatch.setattr(step11, "find_pharmcat", lambda: ("/fake/pharmcat_pipeline", positions))
    state: dict[str, Any] = {"rep": rep, "proc": proc, "calls": [], "returncode": 0, "write_tsv": True}

    def fake_input(variants, gvcf, pos, out, min_dp, male):
        state["input"] = {"min_dp": min_dp, "male": male}
        _touch(out)
        return {"variant_records": 3, "reference_fills": 7}

    monkeypatch.setattr(step11, "write_pharmcat_input", fake_input)
    monkeypatch.setattr(step11, "describe_input_at", lambda vcf: "synthetic input")

    def fake_run(cmd, capture_output, text, cwd):
        state["calls"].append({"cmd": cmd, "cwd": cwd})
        in_dir, out_dir = Path(cmd[1]), Path(cmd[cmd.index("-o") + 1])
        state["outside_seen"] = sorted(p.name for p in in_dir.glob("*.outside.tsv"))
        out_dir.mkdir(parents=True)
        if state["write_tsv"]:
            (out_dir / "sampleA.report.tsv").write_text(CALLS_TSV, encoding="utf-8")
            (out_dir / "sampleA.report.html").write_text("<html></html>", encoding="utf-8")
            (out_dir / "sampleA.outside.tsv").write_text("copied\n", encoding="utf-8")
            (out_dir / "sampleA.match.log").write_text("log\n", encoding="utf-8")
        return subprocess.CompletedProcess(cmd, state["returncode"], stdout="PharmCAT version: 9.9.9\nRunning\n",
                                           stderr="bcf_hdr_check_sanity noise\nreal problem\n")

    monkeypatch.setattr(step11.subprocess, "run", fake_run)
    return state


def test_step11_skips_when_pharmcat_missing(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(step11, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(step11, "find_pharmcat", lambda: (None, None))
    assert _run(monkeypatch, step11, "--sample", "sampleA") == 0
    assert "PharmCAT not installed" in capsys.readouterr().out
    assert not (tmp_path / "results").exists()


def test_step11_skips_when_inputs_missing(s11, monkeypatch, capsys):
    (s11["rep"] / "pgx_medication_card.tsv").unlink()
    assert _run(monkeypatch, step11, "--sample", "sampleA") == 0
    assert "missing pgx_medication_card.tsv" in capsys.readouterr().out
    assert s11["calls"] == []


def test_step11_full_run_with_outside_call(s11, monkeypatch):
    (s11["rep"] / "bam_blind_spots.json").write_text(
        json.dumps({"cyrius_cyp2d6": {"status": "OK", "genotype": "*1/*2"}}), encoding="utf-8")
    _touch(s11["proc"] / "pharmcat" / "stale.txt")  # an earlier run's work dir is cleared first
    assert _run(monkeypatch, step11, "--sample", "sampleA", "--min-ref-dp", "12") == 0
    (call,) = s11["calls"]
    work = s11["proc"] / "pharmcat"
    assert call["cwd"] == work
    assert call["cmd"][1] == str(work / "in") and call["cmd"][call["cmd"].index("-bf") + 1] == "sampleA"
    assert s11["outside_seen"] == ["sampleA.outside.tsv"]
    assert (work / "in" / "sampleA.outside.tsv").read_text(encoding="utf-8").splitlines()[1] == "CYP2D6\t*1/*2"
    assert not (work / "stale.txt").exists()
    assert s11["input"] == {"min_dp": 12, "male": True}

    rows = pd.read_csv(s11["rep"] / "pharmcat_crosscheck.tsv", sep="\t", dtype=str).fillna("")
    assert list(rows["gene"]) == ["GENEX"] and list(rows["status"]) == ["AGREE"]
    md = (s11["rep"] / "pharmcat_crosscheck.md").read_text(encoding="utf-8")
    assert "**PharmCAT:** 9.9.9 |" in md and ">= 12x" in md and "3 PGx-region variant records + 7" in md
    assert step13.pharmcat_version(s11["rep"]) == "9.9.9"  # Step 13 reads the version back from this line
    kept = sorted(p.name for p in (s11["rep"] / "pharmcat").iterdir())
    assert kept == ["sampleA.report.html", "sampleA.report.tsv"]  # no outside.tsv copy, no logs


def test_step11_drops_bam_outside_calls_after_identity_failure(s11, monkeypatch, capsys):
    (s11["rep"] / "bam_blind_spots.json").write_text(
        json.dumps({"cyrius_cyp2d6": {"status": "OK", "genotype": "*1/*2"}}), encoding="utf-8")
    (s11["rep"] / "sample_identity_qc.json").write_text(json.dumps({"status": "FAIL"}), encoding="utf-8")
    assert _run(monkeypatch, step11, "--sample", "sampleA") == 0
    assert s11["outside_seen"] == []
    assert "without the BAM outside calls" in capsys.readouterr().out


@pytest.mark.parametrize("returncode, write_tsv", [(1, True), (0, False)])
def test_step11_pharmcat_failure_exits_1_on_stderr(s11, monkeypatch, capsys, returncode, write_tsv):
    s11["returncode"], s11["write_tsv"] = returncode, write_tsv
    assert _run(monkeypatch, step11, "--sample", "sampleA") == 1
    err = capsys.readouterr().err
    assert "PharmCAT failed" in err and "real problem" in err and "bcf_hdr_check_sanity" not in err
    assert not (s11["rep"] / "pharmcat_crosscheck.md").exists()


def test_step11_failure_sets_the_old_crosscheck_aside_and_success_clears_it(s11, monkeypatch):
    for name in ("pharmcat_crosscheck.md", "pharmcat_crosscheck.tsv", "pharmcat_crosscheck.pdf"):
        (s11["rep"] / name).write_text("old", encoding="utf-8")
    _touch(s11["rep"] / "pharmcat" / "old.html")
    s11["returncode"] = 1
    for _ in range(2):  # a second failure keeps the set-aside copy
        assert _run(monkeypatch, step11, "--sample", "sampleA") == 1
        assert not any((s11["rep"] / f"pharmcat_crosscheck.{ext}").exists() for ext in ("md", "tsv", "pdf"))
        assert (s11["rep"] / "pharmcat_crosscheck.tsv.stale").read_text(encoding="utf-8") == "old"
        assert (s11["rep"] / "pharmcat.stale" / "old.html").exists() and not (s11["rep"] / "pharmcat").exists()
    s11["returncode"] = 0
    assert _run(monkeypatch, step11, "--sample", "sampleA") == 0
    assert not list(s11["rep"].glob("*.stale")) and (s11["rep"] / "pharmcat_crosscheck.tsv").exists()


def test_step11_ugt1a1_note_says_bam_results_were_withheld():
    card = [{"gene": "UGT1A1", "diplotype": "No *6", "phenotype": "Partial", "tier": "PARTIAL"}]
    pc = {"UGT1A1": {"Source Diplotype": "*1/*1", "Phenotype": "Normal Metabolizer"}}
    (row,) = step11.compare_card_with_pharmcat(card, pc, {}, bam_withheld=True)
    assert "BAM results withheld: sample identity QC failed" in row["note"]
    (row,) = step11.compare_card_with_pharmcat(card, pc, {})
    assert "Step 10 not run" in row["note"]


def test_step11_find_pharmcat_ignores_uniallelic_positions(tmp_path, monkeypatch):
    exe = _touch(tmp_path / "bin" / "pharmcat_pipeline")
    monkeypatch.setattr(step11.shutil, "which", lambda name: str(exe))
    monkeypatch.setenv("WGS_TOOLS_DIR", str(tmp_path / "tools"))
    assert step11.find_pharmcat() == (str(exe), None)
    _touch(tmp_path / "tools" / "pharmcat" / "pharmcat_positions_9.9.9.uniallelic.vcf.bgz")
    good = _touch(tmp_path / "tools" / "pharmcat" / "pharmcat_positions_9.9.9.vcf.bgz")
    assert step11.find_pharmcat() == (str(exe), good)
    monkeypatch.setattr(step11.shutil, "which", lambda name: None)
    monkeypatch.setattr(step11.Path, "home", classmethod(lambda cls: tmp_path / "nohome"))
    assert step11.find_pharmcat() == (None, None)


# --- Step 12: PDF rendering ----------------------------------------------------------------------------------------

@pytest.fixture
def s12(tmp_path, monkeypatch):
    reports = tmp_path / "results" / "reports"
    monkeypatch.setattr(step12, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(step12, "REPORTS_DIR", reports)
    monkeypatch.setattr(step12, "find_browser", lambda: "/fake/chrome")
    monkeypatch.setattr(step12, "collect_versions", lambda: {})
    state: dict[str, Any] = {"calls": [], "fail": set(), "reports": reports}

    def fake_render(md, pdf, browser, work_dir, footer="", banner=""):
        state["calls"].append({"md": md.name, "dir": md.parent.name, "work": work_dir, "footer": footer, "banner": banner})
        if md.name in state["fail"]:
            raise RuntimeError("browser did not write a PDF")
        pdf.write_bytes(b"%PDF-1.4 synthetic")

    monkeypatch.setattr(step12, "render_pdf", fake_render)
    for label in ("sampleA", "couple"):
        _touch(reports / label / "a_report.md", b"# A\n")
        _touch(reports / label / "b_report.md", b"# B\n")
    _touch(reports / "notes.md", b"# loose file, not a report directory\n")
    return state


def test_step12_without_browser_says_so_and_exits_1(s12, monkeypatch, capsys):
    monkeypatch.setattr(step12, "find_browser", lambda: None)
    assert _run(monkeypatch, step12) == 1
    cap = capsys.readouterr()
    assert "Step 12 skipped" in cap.out and "no PDFs were rendered" in cap.err
    assert "4 existing PDF(s) are older than their Markdown report" in cap.err and s12["calls"] == []


def test_step12_renders_every_report_directory(s12, monkeypatch, tmp_path):
    assert _run(monkeypatch, step12) == 0
    assert [(c["dir"], c["md"]) for c in s12["calls"]] == [
        ("couple", "00_start_here.md"), ("couple", "a_report.md"), ("couple", "b_report.md"),
        ("sampleA", "00_start_here.md"), ("sampleA", "a_report.md"), ("sampleA", "b_report.md")]
    assert s12["calls"][1]["footer"].endswith(f"PDF rendered {TODAY} \u00b7 from couple/a_report.md")
    assert s12["calls"][0]["banner"] == ""
    assert all(c["work"] == tmp_path / "data" / "tmp" for c in s12["calls"])
    assert (s12["reports"] / "sampleA" / "a_report.pdf").read_bytes().startswith(b"%PDF-")


def test_step12_renders_only_named_labels(s12, monkeypatch):
    assert _run(monkeypatch, step12, "sampleA") == 0
    assert {c["dir"] for c in s12["calls"]} == {"sampleA"}


def test_step12_unknown_label_exits_1_before_rendering(s12, monkeypatch, capsys):
    assert _run(monkeypatch, step12, "sampleA", "nobody") == 1
    assert "no report directory for nobody" in capsys.readouterr().err and s12["calls"] == []


def test_step12_one_failure_does_not_stop_the_rest_but_exits_1(s12, monkeypatch, capsys):
    s12["fail"] = {"a_report.md"}
    assert _run(monkeypatch, step12, "sampleA") == 1
    assert [c["md"] for c in s12["calls"]] == ["00_start_here.md", "a_report.md", "b_report.md"]
    assert (s12["reports"] / "sampleA" / "b_report.pdf").exists()
    assert "FAILED a_report.md" in capsys.readouterr().err


def test_step12_without_reports_dir_is_a_no_op(tmp_path, monkeypatch):
    monkeypatch.setattr(step12, "REPORTS_DIR", tmp_path / "missing")
    monkeypatch.setattr(step12, "find_browser", lambda: "/fake/chrome")
    monkeypatch.setattr(step12, "render_pdf", lambda *a, **k: pytest.fail("nothing to render"))
    assert _run(monkeypatch, step12) == 0


# --- Step 13: annual snapshot --------------------------------------------------------------------------------------

def _entry(clnsig: str = "Uncertain_significance") -> dict:
    return variant_entry(clnsig=clnsig, revstat="criteria_provided,_single_submitter", clinvar_id="900001",
                         geneinfo="GENEA:1", condition="Synthetic_condition", gt="0/1", filt="PASS", dp="30", gq="99")


@pytest.fixture
def s13(tmp_path, monkeypatch):
    monkeypatch.setattr(step13, "REPO_ROOT", tmp_path)
    _touch(tmp_path / "data" / "processed" / "sampleA" / "snp_indel.variants.norm.vcf.gz")
    _touch(tmp_path / "data" / "reference" / "clinvar_GRCh38.norm.vcf.gz")
    rep = tmp_path / "results" / "reports" / "sampleA"
    rep.mkdir(parents=True)
    state: dict[str, Any] = {"rep": rep, "snaps": tmp_path / "data" / "snapshots" / "sampleA", "extract": 0,
                             "variants": {"1-1000-A-G": _entry()}}

    def fake_extract(var_vcf, clinvar_vcf, tmp):
        state["extract"] += 1
        assert tmp.is_dir() and tmp.parent == var_vcf.parent  # scratch dir lives beside the sample's VCF
        return {k: dict(v) for k, v in state["variants"].items()}

    monkeypatch.setattr(step13, "extract_tracked_variants", fake_extract)
    monkeypatch.setattr(step13, "make_lookup", lambda var_vcf, clinvar_vcf: (lambda key: {"class": "", "carried": False}))
    monkeypatch.setattr(step13, "git_commit", lambda: "abc1234")
    monkeypatch.setattr(step13, "get_reference_metadata",
                        lambda ref_dir: {"clinvar_date": "2026-11-01", "gencc_date": "2026-11-02", "acmg_sf_version": "v9"})
    return state


def test_step13_skips_when_inputs_missing(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(step13, "REPO_ROOT", tmp_path)
    assert _run(monkeypatch, step13, "--sample", "sampleA") == 0
    assert "Step 13 skipped: missing snp_indel.variants.norm.vcf.gz, clinvar_GRCh38.norm.vcf.gz" in capsys.readouterr().out
    assert not (tmp_path / "data").exists()


@pytest.mark.parametrize("argv", [["--old", "a.json"], ["--new", "b.json"], ["--out-dir", "somewhere"]])
def test_step13_diff_only_options_must_go_together(s13, monkeypatch, argv):
    assert _run(monkeypatch, step13, "--sample", "sampleA", *argv) == 2
    assert s13["extract"] == 0


def test_step13_first_run_writes_snapshot_with_merged_inputs(s13, monkeypatch):
    rep = s13["rep"]
    pd.DataFrame([{"variant_id": "1-1000-A-G", "qc_tier": "HIGH", "artifact_flag": "OK"},
                  {"variant_id": "1-9999-C-T", "qc_tier": "LOW_CONFIDENCE", "artifact_flag": "OK"}]).to_csv(
        rep / "carrier_screening_plp_enriched.tsv", sep="\t", index=False)
    (rep / "snp_indel_conflicting_plp.tsv").write_text("\n", encoding="utf-8")  # empty file: skipped, not an error
    (rep / "carrier_screen_enriched.json").write_text(
        json.dumps({"novel_acmg_lof": [{"variant_id": "1-5000-G-T", "gene": "GENEL", "consequence": "stop_gained"}]}),
        encoding="utf-8")
    pd.DataFrame([{"gene": "GENEX", "diplotype": "*1/*1", "phenotype": "Normal Metabolizer", "tier": "COMPLETE"}]).to_csv(
        rep / "pgx_medication_card.tsv", sep="\t", index=False)
    (rep / "pharmcat_crosscheck.md").write_text("**Run date:** x | **PharmCAT:** 9.9.9 | **Input:** y\n", encoding="utf-8")
    (rep / "sample_identity_qc.json").write_text(json.dumps({"status": "PASS"}), encoding="utf-8")

    assert _run(monkeypatch, step13, "--sample", "sampleA") == 0
    snap = load_snapshot(s13["snaps"] / f"{TODAY}.json")
    assert snap["schema_version"] == SCHEMA_VERSION and snap["run_date"] == TODAY
    assert isinstance(snap["meta"].pop("versions"), dict)
    assert snap["meta"] == {"clinvar_date": "2026-11-01", "gencc_date": "2026-11-02", "acmg_sf_version": "v9",
                            "pharmcat_version": "9.9.9", "git_commit": "abc1234", "identity_qc": "PASS",
                            "pharmcat_failed": False, "run_failed": False}
    v = snap["variants"]["1-1000-A-G"]
    assert (v["qc_tier"], v["artifact_flag"]) == ("HIGH", "OK")
    assert list(snap["lof_rescues"]) == ["1-5000-G-T"]
    assert snap["medication_card"]["GENEX"]["diplotype"] == "*1/*1"
    assert snap["hla_associations"] == {} and snap["pharmcat"] == {}
    md = (rep / "changes_since_last_run.md").read_bytes()
    assert b"\r\n" not in md
    tsv = (rep / "changes_since_last_run.tsv").read_text(encoding="utf-8").splitlines()
    assert tsv == ["section\tkey\tgene\told\tnew\tdirection\tnote"]  # first snapshot: nothing to compare


def test_step13_same_day_rerun_reuses_snapshot_unless_forced(s13, monkeypatch, capsys):
    assert _run(monkeypatch, step13, "--sample", "sampleA") == 0
    s13["variants"] = {"1-1000-A-G": _entry(), "1-2000-C-T": _entry("Pathogenic")}
    assert _run(monkeypatch, step13, "--sample", "sampleA") == 0
    assert s13["extract"] == 1 and "already exists" in capsys.readouterr().out
    assert list(load_snapshot(s13["snaps"] / f"{TODAY}.json")["variants"]) == ["1-1000-A-G"]
    assert _run(monkeypatch, step13, "--sample", "sampleA", "--force") == 0
    assert s13["extract"] == 2
    assert len(load_snapshot(s13["snaps"] / f"{TODAY}.json")["variants"]) == 2


def test_step13_diffs_against_latest_earlier_snapshot(s13, monkeypatch):
    def snap(run_date: str, variants: dict) -> dict:
        meta = {"clinvar_date": "2025-11-01", "gencc_date": "", "acmg_sf_version": "", "pharmcat_version": "",
                "git_commit": "", "identity_qc": ""}
        return {"schema_version": SCHEMA_VERSION, "label": "sampleA", "run_date": run_date, "meta": meta,
                "variants": variants, "lof_rescues": {}, "medication_card": {}, "hla_associations": {}, "pharmcat": {}}

    write_snapshot(s13["snaps"] / "2000-01-01.json", snap("2000-01-01", {}))
    write_snapshot(s13["snaps"] / "2001-01-01.json", snap("2001-01-01", {"1-1000-A-G": _entry("Likely_benign")}))
    (s13["snaps"] / "notes.json").write_text("{}", encoding="utf-8")  # not a dated snapshot: ignored
    assert _run(monkeypatch, step13, "--sample", "sampleA") == 0
    rows = pd.read_csv(s13["rep"] / "changes_since_last_run.tsv", sep="\t", dtype=str).fillna("")
    assert len(rows) == 1 and rows.loc[0, "key"] == "1-1000-A-G"
    assert rows.loc[0, "old"] != rows.loc[0, "new"]  # the class change against 2001, not the empty 2000 snapshot
    assert "2001-01-01" in (s13["rep"] / "changes_since_last_run.md").read_text(encoding="utf-8")


def test_step13_keeps_bam_hla_results_out_after_identity_failure(s13, monkeypatch):
    pd.DataFrame([{"trait": "Synthetic trait", "genotype": "X*01:01", "tier": "T", "result": "R"}]).to_csv(
        s13["rep"] / "hla_disease_associations.tsv", sep="\t", index=False)
    (s13["rep"] / "sample_identity_qc.json").write_text(json.dumps({"status": "FAIL"}), encoding="utf-8")
    assert _run(monkeypatch, step13, "--sample", "sampleA") == 0
    assert load_snapshot(s13["snaps"] / f"{TODAY}.json")["hla_associations"] == {}


def test_step13_treats_an_unreadable_identity_file_as_a_failure(s13, monkeypatch):
    (s13["rep"] / "sample_identity_qc.json").write_text("{not json", encoding="utf-8")
    assert _run(monkeypatch, step13, "--sample", "sampleA") == 0
    assert load_snapshot(s13["snaps"] / f"{TODAY}.json")["meta"]["identity_qc"] == "FAIL"


def test_step13_pharmcat_version_reads_report_header(tmp_path):
    assert step13.pharmcat_version(tmp_path) == ""
    (tmp_path / "pharmcat_crosscheck.md").write_text("no header here\n", encoding="utf-8")
    assert step13.pharmcat_version(tmp_path) == ""
    (tmp_path / "pharmcat_crosscheck.md").write_text("**Run date:** d | **PharmCAT:** 9.9.9 | more\n", encoding="utf-8")
    assert step13.pharmcat_version(tmp_path) == "9.9.9"


def test_step13_read_tsv_handles_missing_and_empty(tmp_path):
    assert step13.read_tsv(tmp_path / "missing.tsv") == []
    (tmp_path / "empty.tsv").write_text("\n", encoding="utf-8")
    assert step13.read_tsv(tmp_path / "empty.tsv") == []
    (tmp_path / "header.tsv").write_text("a\tb\n", encoding="utf-8")
    assert step13.read_tsv(tmp_path / "header.tsv") == []
    (tmp_path / "rows.tsv").write_text("a\tb\n1\t\n", encoding="utf-8")
    assert step13.read_tsv(tmp_path / "rows.tsv") == [{"a": "1", "b": ""}]
