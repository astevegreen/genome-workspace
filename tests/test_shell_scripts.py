"""Run the pipeline shell scripts under bash against a fabricated repo tree with stub tools on PATH.

The stubs (a fake .venv-wsl/bin/python, bcftools, bgzip, tabix, samtools) only record their arguments and write
placeholder files, so these tests pin the step order and exit codes that docs/pipeline.md promises without any real
data, tool or network access.
"""

from __future__ import annotations

import json
import os
import shutil
import stat
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPTS = Path(__file__).resolve().parent.parent / "scripts"

pytestmark = pytest.mark.skipif(sys.platform == "win32" or shutil.which("bash") is None,
                                reason="needs a POSIX bash (the stubs are shebang scripts)")

FAKE_PYTHON = """#!/usr/bin/env bash
# Record "<script> <args>" and fail when the script's two-digit prefix is listed in $FAIL_STEPS
script="$(basename "$1")"; shift
echo "${script} $*" >> "${STEP_LOG}"
for s in ${FAIL_STEPS:-}; do [[ "${script}" == "${s}_"* ]] && exit 1; done
exit 0
"""

FAKE_BCFTOOLS = """#!/usr/bin/env bash
echo "bcftools $*" >> "${TOOL_LOG}"
if [[ "$1" == index ]]; then
  case "$2" in -s) printf '1\\t1000\\t5\\n' ;; -n) echo 5 ;; esac
  exit 0
fi
[[ "$1" == norm ]] && cat > /dev/null
out=""; prev=""
for a in "$@"; do [[ "${prev}" == -o ]] && out="${a}"; prev="${a}"; done
if [[ -n "${out}" ]]; then echo stub > "${out}"; else echo stub; fi
"""

FAKE_BGZIP = """#!/usr/bin/env bash
echo "bgzip $*" >> "${TOOL_LOG}"
cat "${@: -1}"
"""

FAKE_TABIX = """#!/usr/bin/env bash
echo "tabix $*" >> "${TOOL_LOG}"
touch "${@: -1}.tbi"
"""

# Stand-ins for the scripts run_annual_checkup.sh calls; the run_sample.sh stub drains stdin on purpose, so a loop
# that fed it samples.tsv would end after the first sample
STUB_RUN_SAMPLE = """#!/usr/bin/env bash
cat > /dev/null
echo "run_sample.sh $*" >> "${STEP_LOG}"
[[ "$1" != "${FAIL_SAMPLE:-}" ]]
"""

STUB_SETUP_REFERENCES = """#!/usr/bin/env bash
echo "setup_references.sh $*" >> "${STEP_LOG}"
"""

SYNTH_VCF = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t100\t.\tA\tG\t50\tPASS\t.\n"
HEADER = "label\tsample_id\tsex\traw_dir\tsnp_indel_vcf\tcnv_vcf\tsv_vcf"


def _exe(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8", newline="\n")
    path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)


def _sample_row(label: str, sex: str, raw_dir: Path) -> str:
    return f"{label}\tSYN_{label.upper()}\t{sex}\t{raw_dir}\t{label}.snp.vcf\t{label}.cnv.vcf\t{label}.sv.vcf"


@pytest.fixture
def tree(tmp_path):
    """A repo copy under a folder name with a space, raw VCFs under another, stub tools on PATH."""
    root = tmp_path / "repo copy"
    (root / "scripts").mkdir(parents=True)
    (root / "config").mkdir()
    for name in ("run_sample.sh", "run_annual_checkup.sh"):
        shutil.copy(SCRIPTS / name, root / "scripts" / name)
    _exe(root / ".venv-wsl" / "bin" / "python", FAKE_PYTHON)
    bin_dir = tmp_path / "stub bin"
    _exe(bin_dir / "bcftools", FAKE_BCFTOOLS)
    _exe(bin_dir / "bgzip", FAKE_BGZIP)
    _exe(bin_dir / "tabix", FAKE_TABIX)
    raw = tmp_path / "Raw Data"
    raw.mkdir()
    for label in ("synth_a", "synth_b"):
        for kind in ("snp", "cnv", "sv"):
            (raw / f"{label}.{kind}.vcf").write_text(SYNTH_VCF, encoding="utf-8", newline="\n")
    tsv = HEADER + "\n" + _sample_row("synth_a", "M", raw) + "\n" + _sample_row("synth_b", "F", raw) + "\n"
    (root / "config" / "samples.tsv").write_text(tsv, encoding="utf-8", newline="\n")
    env = {**os.environ,
           "PATH": f"{bin_dir}{os.pathsep}{os.environ.get('PATH', '')}",
           "STEP_LOG": str(tmp_path / "steps.log"),
           "TOOL_LOG": str(tmp_path / "tools.log"),
           "THREADS": "2"}
    env.pop("FAIL_STEPS", None)
    return {"root": root, "raw": raw, "env": env, "steps": tmp_path / "steps.log"}


def _run(tree, script: str, *args: str, fail: str = "") -> subprocess.CompletedProcess:
    env = dict(tree["env"])
    if fail:
        env["FAIL_STEPS"] = fail
    return subprocess.run(["bash", str(tree["root"] / "scripts" / script), *args], cwd=tree["root"], env=env,
                          capture_output=True, text=True, stdin=subprocess.DEVNULL, timeout=60)


def _steps(tree) -> list[str]:
    if not tree["steps"].exists():
        return []
    return [line.split()[0][:2] if line[:2].isdigit() else line.strip()
            for line in tree["steps"].read_text(encoding="utf-8").splitlines()]


def _with_bam_and_prs(tree, label: str = "synth_a") -> None:
    aln = tree["root"] / "data" / "alignments" / label
    aln.mkdir(parents=True)
    (aln / "synthetic.bam").write_bytes(b"")
    prs = tree["root"] / "data" / "reference" / "prs"
    prs.mkdir(parents=True)
    (prs / "ref_distributions.json").write_text("{}", encoding="utf-8")


# ---------------------------------------------------------------- run_sample.sh

def test_run_sample_runs_every_step_in_documented_order(tree):
    _with_bam_and_prs(tree)
    proc = _run(tree, "run_sample.sh", "synth_a")
    assert proc.returncode == 0, proc.stderr + proc.stdout
    assert _steps(tree) == ["03", "04", "05", "07", "09", "10", "11", "12"]
    assert "Pipeline complete for synth_a" in proc.stdout
    processed = tree["root"] / "data" / "processed" / "synth_a"
    for tag in ("snp_indel.genome", "cnv", "sv"):  # read from a raw dir whose path holds a space
        assert (processed / f"{tag}.vcf.gz").exists() and (processed / f"{tag}.vcf.gz.tbi").exists()
    assert (processed / "snp_indel.variants.norm.vcf.gz.tbi").exists()


def test_run_sample_skips_steps_9_and_10_without_prs_reference_or_alignment(tree):
    proc = _run(tree, "run_sample.sh", "synth_a")
    assert proc.returncode == 0, proc.stderr + proc.stdout
    assert _steps(tree) == ["03", "04", "05", "07", "11", "12"]


def test_run_sample_identity_failure_skips_step_10_runs_vcf_steps_and_exits_1(tree):
    _with_bam_and_prs(tree)
    proc = _run(tree, "run_sample.sh", "synth_a", fail="03")
    assert proc.returncode == 1
    assert _steps(tree) == ["03", "04", "05", "07", "09", "11", "12"]
    assert "SKIPPING Step 10" in proc.stderr and "FAILED sample identity QC" in proc.stderr


def test_run_sample_steps_11_and_12_failures_are_not_fatal(tree):
    proc = _run(tree, "run_sample.sh", "synth_a", fail="11 12")
    assert proc.returncode == 0, proc.stderr + proc.stdout
    assert _steps(tree) == ["03", "04", "05", "07", "11", "12"]
    assert "Step 11 failed" in proc.stdout and "Step 12 failed" in proc.stdout


def test_run_sample_steps_9_and_10_failures_are_not_fatal(tree):
    _with_bam_and_prs(tree)
    proc = _run(tree, "run_sample.sh", "synth_a", fail="09 10")
    assert proc.returncode == 0, proc.stderr + proc.stdout
    assert _steps(tree) == ["03", "04", "05", "07", "09", "10", "11", "12"]
    assert "Step 9 failed" in proc.stdout and "Step 10 failed" in proc.stdout


def test_run_sample_rejects_an_unknown_option(tree):
    proc = _run(tree, "run_sample.sh", "synth_a", "--force_norm")
    assert proc.returncode == 1 and "Unknown option: --force_norm" in proc.stderr
    assert _steps(tree) == []
    assert _run(tree, "run_sample.sh", "synth_a", "--force-norm").returncode == 0


def test_run_sample_stops_when_a_core_step_fails(tree):
    proc = _run(tree, "run_sample.sh", "synth_a", fail="05")
    assert proc.returncode != 0
    assert _steps(tree) == ["03", "04", "05"]


def test_run_sample_unknown_label_says_so(tree):
    proc = _run(tree, "run_sample.sh", "no_such_sample")
    assert proc.returncode == 1
    assert "Sample 'no_such_sample' not found" in proc.stderr
    assert _steps(tree) == []


def test_run_sample_reads_a_samples_tsv_with_windows_line_endings(tree):
    tsv = tree["root"] / "config" / "samples.tsv"
    tsv.write_bytes(tsv.read_bytes().replace(b"\n", b"\r\n"))
    proc = _run(tree, "run_sample.sh", "synth_a")
    assert proc.returncode == 0, proc.stderr + proc.stdout
    assert (tree["root"] / "data" / "processed" / "synth_a" / "sv.vcf.gz").exists()


def test_run_sample_keeps_later_columns_when_a_field_is_empty(tree):
    tsv = tree["root"] / "config" / "samples.tsv"
    row = _sample_row("synth_a", "", tree["raw"])  # empty sex field
    tsv.write_text(HEADER + "\n" + row + "\n", encoding="utf-8", newline="\n")
    proc = _run(tree, "run_sample.sh", "synth_a")
    assert proc.returncode == 0, proc.stderr + proc.stdout
    assert "(SYN_SYNTH_A, sex=)" in proc.stdout
    assert (tree["root"] / "data" / "processed" / "synth_a" / "sv.vcf.gz").exists()


def test_run_sample_reuses_the_raw_copy_until_the_source_changes(tree):
    processed = tree["root"] / "data" / "processed" / "synth_a"
    assert _run(tree, "run_sample.sh", "synth_a").returncode == 0
    assert (processed / "sv.vcf.gz.src").exists()
    again = _run(tree, "run_sample.sh", "synth_a")
    assert "[synth_a:sv] Already indexed" in again.stdout
    assert "Already normalized" in again.stdout
    src = tree["raw"] / "synth_a.snp.vcf"
    src.write_text(SYNTH_VCF + "1\t200\t.\tC\tT\t50\tPASS\t.\n", encoding="utf-8", newline="\n")
    changed = _run(tree, "run_sample.sh", "synth_a")
    assert "[synth_a:snp_indel.genome] Source VCF is new or changed" in changed.stdout
    assert "[synth_a:sv] Already indexed" in changed.stdout
    assert "Running bcftools norm" in changed.stdout or "Extracting variant-only VCF" in changed.stdout


def test_run_sample_recopies_a_copy_that_has_no_source_record(tree):
    assert _run(tree, "run_sample.sh", "synth_a").returncode == 0
    (tree["root"] / "data" / "processed" / "synth_a" / "cnv.vcf.gz.src").unlink()
    proc = _run(tree, "run_sample.sh", "synth_a")
    assert "[synth_a:cnv] Source VCF is new or changed" in proc.stdout


def test_run_sample_keeps_the_copy_when_the_source_is_unreadable(tree):
    processed = tree["root"] / "data" / "processed" / "synth_a"
    assert _run(tree, "run_sample.sh", "synth_a").returncode == 0
    (tree["raw"] / "synth_a.sv.vcf").rename(tree["raw"] / "moved.vcf")
    proc = _run(tree, "run_sample.sh", "synth_a")
    assert proc.returncode == 0, proc.stderr + proc.stdout
    assert "[synth_a:sv] WARNING: source VCF not readable" in proc.stderr
    assert (processed / "sv.vcf.gz").exists() and (processed / "sv.vcf.gz.tbi").exists()
    assert (processed / "sv.vcf.gz.src").exists()


def test_run_sample_unreadable_source_without_a_copy_still_fails(tree):
    (tree["raw"] / "synth_a.sv.vcf").unlink()
    proc = _run(tree, "run_sample.sh", "synth_a")
    assert proc.returncode == 1
    assert "Cannot read" in proc.stderr


# ---------------------------------------------------------------- run_annual_checkup.sh

@pytest.fixture
def annual(tree):
    _exe(tree["root"] / "scripts" / "run_sample.sh", STUB_RUN_SAMPLE)
    _exe(tree["root"] / "scripts" / "setup_references.sh", STUB_SETUP_REFERENCES)
    return tree


def _log(tree) -> list[str]:
    return tree["steps"].read_text(encoding="utf-8").splitlines()


def test_annual_checkup_runs_every_sample_then_couple_snapshot_and_pdfs(annual):
    proc = _run(annual, "run_annual_checkup.sh")
    assert proc.returncode == 0, proc.stderr + proc.stdout
    assert _log(annual) == [
        "setup_references.sh ",
        "run_sample.sh synth_a",
        "run_sample.sh synth_b",
        "08_couple_carrier_screen.py --male synth_a --female synth_b",
        "13_annual_snapshot.py --sample synth_a",
        "13_annual_snapshot.py --sample synth_b",
        "12_render_pdfs.py ",
    ]


def test_annual_checkup_keeps_the_last_sample_without_a_final_newline_or_with_crlf(annual):
    raw = annual["raw"]
    text = HEADER + "\r\n" + _sample_row("synth_a", "M", raw) + "\r\n" + _sample_row("synth_b", "F", raw)
    (annual["root"] / "config" / "samples.tsv").write_bytes(text.encode("utf-8"))
    proc = _run(annual, "run_annual_checkup.sh")
    assert proc.returncode == 0, proc.stderr + proc.stdout
    log = _log(annual)
    assert "run_sample.sh synth_b" in log
    assert "08_couple_carrier_screen.py --male synth_a --female synth_b" in log


def test_annual_checkup_refresh_flag_and_unknown_option(annual):
    proc = _run(annual, "run_annual_checkup.sh", "--refresh-refs")
    assert proc.returncode == 0, proc.stderr + proc.stdout
    assert _log(annual)[0] == "setup_references.sh --refresh"
    bad = _run(annual, "run_annual_checkup.sh", "--bogus")
    assert bad.returncode == 1 and "Unknown option" in bad.stderr


def test_annual_checkup_steps_12_and_13_failures_are_not_fatal(annual):
    proc = _run(annual, "run_annual_checkup.sh", fail="12 13")
    assert proc.returncode == 0, proc.stderr + proc.stdout
    assert sum(line.startswith("13_annual_snapshot.py") for line in _log(annual)) == 2
    assert _log(annual)[-1] == "12_render_pdfs.py "
    assert "Annual checkup complete, but these steps were skipped or failed:" in proc.stdout
    assert "  - synth_a: step 13 failed" in proc.stdout and "  - all samples: step 12" in proc.stdout


def test_annual_checkup_runs_everything_after_a_failed_sample_and_exits_1(annual):
    annual["env"]["FAIL_SAMPLE"] = "synth_a"
    proc = _run(annual, "run_annual_checkup.sh", fail="08")
    assert proc.returncode == 1
    assert [line.split(".")[0] for line in _log(annual)] == [
        "setup_references", "run_sample", "run_sample", "08_couple_carrier_screen",
        "13_annual_snapshot", "13_annual_snapshot", "12_render_pdfs",
    ]
    assert [line.split(".py ")[1] for line in _log(annual) if ".py --" in line][:3] == [
        "--male synth_a --female synth_b --run-failed synth_a", "--sample synth_a --run-failed", "--sample synth_b",
    ]
    assert "  - synth_a\n" in proc.stderr and "  - synth_b" not in proc.stderr
    assert "  - couple screening (Step 8)" in proc.stderr
    assert "Annual checkup complete" not in proc.stdout


def test_annual_checkup_final_line_lists_steps_run_sample_recorded_as_skipped_or_failed(annual):
    # a run_sample.sh stand-in that records Step 9 skipped and Step 12 failed for synth_a, as the real one does
    _exe(annual["root"] / "scripts" / "run_sample.sh", STUB_RUN_SAMPLE + """
mkdir -p "results/$1"
cat > "results/$1/run_status.json" <<'JSON'
{
  "label": "x",
  "steps": {
    "step_07": {"state": "ok", "reason": ""},
    "step_09": {"state": "skipped", "reason": "PRS reference distributions not built"},
    "step_12": {"state": "failed", "reason": "Step 12 exited with an error"}
  }
}
JSON
""")
    proc = _run(annual, "run_annual_checkup.sh")
    assert proc.returncode == 0, proc.stderr + proc.stdout
    assert "Annual checkup complete, but these steps were skipped or failed:" in proc.stdout
    assert "  - synth_a: step 9 skipped: PRS reference distributions not built" in proc.stdout
    assert "  - synth_b: step 12 failed: Step 12 exited with an error" in proc.stdout
    assert "step 7" not in proc.stdout


def test_annual_checkup_final_line_leaves_out_skips_by_design(annual):
    """W-15, Option 2: a skip run_sample.sh marks "expected" is not listed; an unexpected skip still is."""
    _exe(annual["root"] / "scripts" / "run_sample.sh", STUB_RUN_SAMPLE + """
mkdir -p "results/$1"
cat > "results/$1/run_status.json" <<'JSON'
{
  "steps": {
    "step_09": {"state": "skipped", "expected": true, "reason": "PRS reference distributions not built"},
    "step_10": {"state": "skipped", "expected": true, "reason": "no alignment file linked"}
  }
}
JSON
if [[ "$1" == synth_b ]]; then
  sed -i 's/"step_10": {"state": "skipped", "expected": true,/"step_10": {"state": "skipped",/' "results/$1/run_status.json"
fi
""")
    proc = _run(annual, "run_annual_checkup.sh")
    assert proc.returncode == 0, proc.stderr + proc.stdout
    assert "  - synth_b: step 10 skipped: no alignment file linked" in proc.stdout
    assert "synth_a:" not in proc.stdout and "step 9" not in proc.stdout


def test_annual_checkup_with_the_real_run_sample_and_only_skips_by_design_ends_clean(tree):
    _exe(tree["root"] / "scripts" / "setup_references.sh", STUB_SETUP_REFERENCES)
    proc = _run(tree, "run_annual_checkup.sh")
    assert proc.returncode == 0, proc.stderr + proc.stdout
    assert _status(tree, "synth_a")["steps"]["step_10"]["expected"] is True
    assert "Annual checkup complete! Reports are in results/reports/." in proc.stdout
    assert "skipped or failed" not in proc.stdout


# ---------------------------------------------------------------- run_status.json (W-15)

def _status(tree, label: str = "synth_a") -> dict:
    return json.loads((tree["root"] / "results" / label / "run_status.json").read_text(encoding="utf-8"))


def test_run_status_records_skipped_step_9_and_failed_step_12_and_sets_the_old_prs_report_aside(tree):
    rep = tree["root"] / "results" / "reports" / "synth_a"
    rep.mkdir(parents=True)
    (rep / "polygenic_risk_report.md").write_text("old synthetic prs", encoding="utf-8")
    (rep / "polygenic_risk_report.pdf").write_text("old synthetic pdf", encoding="utf-8")
    (rep / "other_report.md").write_text("keep", encoding="utf-8")
    sup = rep / "superseded"
    sup.mkdir()
    (sup / "polygenic_risk_report.md").write_text("an earlier set-aside copy", encoding="utf-8")
    proc = _run(tree, "run_sample.sh", "synth_a", fail="12")
    assert proc.returncode == 0, proc.stderr + proc.stdout
    steps = _status(tree)["steps"]
    assert steps["step_09"]["state"] == "skipped" and "superseded" in steps["step_09"]["reason"]
    assert steps["step_10"]["state"] == "skipped"
    assert steps["step_09"]["expected"] is True and steps["step_10"]["expected"] is True  # skips by design
    assert steps["step_12"]["state"] == "failed" and "expected" not in steps["step_12"]
    assert [steps[k]["state"] for k in ("step_03", "step_04", "step_05", "step_07", "step_11")] == ["ok"] * 5
    assert _status(tree)["exit_code"] == 0 and _status(tree)["run_date"]
    assert _status(tree)["in_progress"] is False
    assert isinstance(_status(tree)["started_at"], int) and _status(tree)["started_at"] > 1_700_000_000
    assert not (rep / "polygenic_risk_report.md").exists() and not (rep / "polygenic_risk_report.pdf").exists()
    assert (rep / "other_report.md").exists()
    assert (sup / "polygenic_risk_report.pdf").read_text(encoding="utf-8") == "old synthetic pdf"
    # the earlier copy is not overwritten; the new one gets a date suffix
    assert (sup / "polygenic_risk_report.md").read_text(encoding="utf-8") == "an earlier set-aside copy"
    dated = [p for p in sup.glob("polygenic_risk_report.*.md")]
    assert len(dated) == 1 and dated[0].read_text(encoding="utf-8") == "old synthetic prs"
    assert not list((tree["root"] / "results" / "synth_a").glob("*.tmp*"))


def test_run_status_records_a_step_that_ran_and_a_fatal_failure(tree):
    _with_bam_and_prs(tree)
    ok = _run(tree, "run_sample.sh", "synth_a")
    assert ok.returncode == 0
    assert {v["state"] for v in _status(tree)["steps"].values()} == {"ok"}
    bad = _run(tree, "run_sample.sh", "synth_a", fail="05")
    assert bad.returncode != 0
    status = _status(tree)
    assert status["exit_code"] == bad.returncode and "step_07" not in status["steps"]
    assert status["in_progress"] is False and status["steps"]["step_04"]["state"] == "ok"


def test_run_status_identity_failure_skip_of_step_10_is_not_marked_expected(tree):
    _with_bam_and_prs(tree)
    proc = _run(tree, "run_sample.sh", "synth_a", fail="03")
    assert proc.returncode == 1
    step10 = _status(tree)["steps"]["step_10"]
    assert step10["state"] == "skipped" and "expected" not in step10


# Records a copy of run_status.json as it stands when Step 12 starts, then behaves like FAKE_PYTHON
PYTHON_COPYING_STATUS_AT_STEP_12 = FAKE_PYTHON.replace(
    'script="$(basename "$1")"; shift\n',
    'script="$(basename "$1")"; shift\n'
    '[[ "${script}" == 12_* ]] && cp "results/$1/run_status.json" "${STATUS_AT_STEP_12}"\n')


def test_run_status_already_lists_this_runs_steps_when_step_12_runs(tree, tmp_path):
    """Item 22: Step 12's front page reads this run's outcomes, so they are on disk before Step 12 starts."""
    _exe(tree["root"] / ".venv-wsl" / "bin" / "python", PYTHON_COPYING_STATUS_AT_STEP_12)
    old = tree["root"] / "results" / "synth_a"
    old.mkdir(parents=True)
    (old / "run_status.json").write_text('{"started_at": 1, "steps": {"step_04": {"state": "failed"}}}',
                                         encoding="utf-8")
    copy = tmp_path / "status_at_step_12.json"
    tree["env"]["STATUS_AT_STEP_12"] = str(copy)
    proc = _run(tree, "run_sample.sh", "synth_a", fail="11")
    assert proc.returncode == 0, proc.stderr + proc.stdout
    seen = json.loads(copy.read_text(encoding="utf-8"))
    assert seen["in_progress"] is True and seen["exit_code"] is None
    assert seen["started_at"] == _status(tree)["started_at"] > 1  # this run's, not the earlier file
    assert list(seen["steps"]) == ["step_03", "step_04", "step_05", "step_07", "step_09", "step_10", "step_11"]
    assert seen["steps"]["step_04"]["state"] == "ok" and seen["steps"]["step_11"]["state"] == "failed"
    assert list(_status(tree)["steps"])[-1] == "step_12"


def _step13_snapshot_meta(tmp_path, monkeypatch, status_text):
    """Run Step 13's main() on a fake repo with no tracked variants; return the written snapshot's meta."""
    import importlib.util
    monkeypatch.syspath_prepend(str(SCRIPTS))
    spec = importlib.util.spec_from_file_location("step13_run_status", SCRIPTS / "13_annual_snapshot.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    label = "sample_a"
    for rel in (f"data/processed/{label}/snp_indel.variants.norm.vcf.gz", "data/reference/clinvar_GRCh38.norm.vcf.gz"):
        (tmp_path / rel).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / rel).write_bytes(b"")
    if status_text is not None:
        (tmp_path / "results" / label).mkdir(parents=True)
        (tmp_path / "results" / label / "run_status.json").write_text(status_text, encoding="utf-8")
    monkeypatch.setattr(mod, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(mod, "extract_tracked_variants", lambda *a, **k: {})
    monkeypatch.setattr(mod, "get_reference_metadata", lambda *a, **k: {})
    monkeypatch.setattr(mod, "make_lookup", lambda *a, **k: (lambda *x, **y: None))
    monkeypatch.setattr(sys, "argv", ["13", "--sample", label])
    mod.main()
    snaps = list((tmp_path / "data" / "snapshots" / label).glob("*.json"))
    assert len(snaps) == 1
    return json.loads(snaps[0].read_text(encoding="utf-8"))["meta"]


def test_step_13_puts_run_status_in_meta(tmp_path, monkeypatch):
    status = '{"steps": {"step_09": {"state": "skipped", "reason": "synthetic"}}}'
    meta = _step13_snapshot_meta(tmp_path, monkeypatch, status)
    assert meta["run_status"]["steps"]["step_09"]["state"] == "skipped"
    assert meta["run_failed"] is False


def test_step_13_meta_has_no_run_status_when_the_file_is_absent(tmp_path, monkeypatch):
    assert "run_status" not in _step13_snapshot_meta(tmp_path, monkeypatch, None)


# ---------------------------------------------------------------- setup_references.sh

GENCC_BODY = "gene_symbol\tclassification_title\tmoi_title\nGENE1\tStrong\tAutosomal recessive\n"

FAKE_CURL = """#!/usr/bin/env bash
# Writes "new" to the -o file ("0000" for an .md5 URL, a GenCC-shaped TSV for the GenCC URL); fails after a partial write when the URL holds $FAIL_URL
out=""; prev=""
for a in "$@"; do [[ "${prev}" == -o ]] && out="${a}"; prev="${a}"; done
url="${@: -1}"
if [[ -n "${FAIL_URL:-}" && "${url}" == *"${FAIL_URL}"* ]]; then echo part > "${out}"; exit 18; fi
if [[ "${url}" == *.md5 ]]; then echo "0000  clinvar.vcf.gz" > "${out}"; elif [[ "${url}" == *thegencc* ]]; then printf 'gene_symbol\\tclassification_title\\tmoi_title\\nGENE1\\tStrong\\tAutosomal recessive\\n' > "${out}"; else echo new > "${out}"; fi
"""


@pytest.fixture
def refs(tree):
    """Every reference in place except GenCC, so only the parts under test download anything."""
    shutil.copy(SCRIPTS / "setup_references.sh", tree["root"] / "scripts" / "setup_references.sh")
    _exe(tree["raw"].parent / "stub bin" / "curl", FAKE_CURL)
    ref = tree["root"] / "data" / "reference"
    ref.mkdir(parents=True)
    for name in ("GRCh38.primary_assembly.fa.bgz", "GRCh38.primary_assembly.fa.bgz.fai",
                 "gencode.v50.basic.annotation.gtf.gz", "gencode.v50.cds.nochr.bed.gz", "gencode.v50.cds.nochr.bed.gz.tbi",
                 "gencode.v50.genes.nochr.bed.gz", "gencode.v50.genes.nochr.bed.gz.tbi",
                 "clinvar_GRCh38.vcf.gz", "clinvar_GRCh38.vcf.gz.tbi", "clinvar_GRCh38.norm.vcf.gz",
                 "clinvar_GRCh38.norm.vcf.gz.tbi", "clinvar_clinical.norm.vcf.gz", "clinvar_clinical.norm.vcf.gz.tbi"):
        (ref / name).write_text("old", encoding="utf-8")
    return ref


def test_setup_references_failed_clinvar_refresh_keeps_the_current_release(tree, refs):
    proc = _run(tree, "setup_references.sh", "--refresh")
    assert proc.returncode == 1 and "MD5 mismatch" in proc.stderr
    assert all(p.read_text(encoding="utf-8") == "old" for p in refs.glob("clinvar*"))
    assert not list(refs.glob("*.part"))


def test_setup_references_broken_download_is_never_taken_for_a_finished_one(tree, refs):
    tree["env"]["FAIL_URL"] = "thegencc"
    assert _run(tree, "setup_references.sh").returncode != 0
    assert not (refs / "gencc_submissions.tsv").exists()
    del tree["env"]["FAIL_URL"]
    proc = _run(tree, "setup_references.sh")
    assert proc.returncode == 0, proc.stderr + proc.stdout
    assert (refs / "gencc_submissions.tsv").read_text(encoding="utf-8") == GENCC_BODY and not list(refs.glob("*.part"))


# ---------------------------------------------------------------- bam_to_cram.sh

FAKE_SAMTOOLS = """#!/usr/bin/env bash
# Every check agrees between "BAM" and "CRAM"; $FAKE_FAIL=convert makes the conversion itself fail
case "$1" in
  help) echo "  checksum   produce checksums of SAM / BAM / CRAM content" ;;
  --version) printf 'samtools 1.22\\nUsing htslib 1.22\\n' ;;
  quickcheck) exit 0 ;;
  index) touch "${@: -1}.crai" ;;
  flagstat) echo "10 + 0 in total" ;;
  idxstats) printf '1\\t1000\\t7\\t0\\n*\\t0\\t0\\t0\\n' ;;
  checksum) printf '# synthetic\\nall\\t1a2b3c\\n' ;;
  view)
    for a in "$@"; do
      case "${a}" in
        -H) printf '@SQ\\tSN:1\\tLN:1000\\n'; exit 0 ;;
        -c) echo 7; exit 0 ;;
        -C) [[ "${FAKE_FAIL:-}" == convert ]] && { echo "synthetic write error" >&2; exit 1; } ;;
      esac
    done
    out=""; prev=""
    for a in "$@"; do [[ "${prev}" == -o ]] && out="${a}"; prev="${a}"; done
    echo "synthetic cram" > "${out}" ;;
esac
"""


@pytest.fixture
def cram_tree(tmp_path):
    bam_dir = tmp_path / "BAM folder"
    bam_dir.mkdir()
    bam = bam_dir / "synthetic.bam"
    bam.write_bytes(b"synthetic bam")
    (bam_dir / "synthetic.bam.bai").write_bytes(b"synthetic bai")
    _exe(tmp_path / "bin" / "samtools", FAKE_SAMTOOLS)
    env = {**os.environ, "SAMTOOLS": str(tmp_path / "bin" / "samtools")}
    env.pop("FAKE_FAIL", None)
    return {"bam": bam, "out": tmp_path / "out dir", "env": env}


def _convert(cram_tree, *extra: str, fail: str = "") -> subprocess.CompletedProcess:
    env = dict(cram_tree["env"])
    if fail:
        env["FAKE_FAIL"] = fail
    return subprocess.run(["bash", str(SCRIPTS / "bam_to_cram.sh"), "--out-dir", str(cram_tree["out"]), *extra,
                           str(cram_tree["bam"])], env=env, capture_output=True, text=True,
                          stdin=subprocess.DEVNULL, timeout=60)


def test_bam_to_cram_with_stub_samtools_writes_cram_and_report(cram_tree):
    proc = _convert(cram_tree)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    out = cram_tree["out"]
    for name in ("synthetic.cram", "synthetic.cram.crai", "synthetic.cram.md5", "synthetic.cram.verify.txt"):
        assert (out / name).exists(), name
    assert "samtools:    samtools 1.22" in (out / "synthetic.cram.verify.txt").read_text(encoding="utf-8")
    assert cram_tree["bam"].read_bytes() == b"synthetic bam"


def test_bam_to_cram_failed_conversion_exits_nonzero_and_never_reports_verified(cram_tree):
    proc = _convert(cram_tree, fail="convert")
    assert proc.returncode == 1
    assert "VERIFIED" not in proc.stdout
    out = cram_tree["out"]
    assert not (out / "synthetic.cram").exists() and not (out / "synthetic.cram.verify.txt").exists()
    assert cram_tree["bam"].read_bytes() == b"synthetic bam"


def test_bam_to_cram_option_without_value_is_a_usage_error(cram_tree):
    proc = subprocess.run(["bash", str(SCRIPTS / "bam_to_cram.sh"), str(cram_tree["bam"]), "--out-dir"],
                          env=cram_tree["env"], capture_output=True, text=True, timeout=60)
    assert proc.returncode == 2 and "--out-dir needs a value" in proc.stderr


# ---------------------------------------------------------------- setup_pharmcat.sh / setup_bam_tools.sh / setup_prs_references.sh (W-32b)

FAKE_ASSET_CURL = """#!/usr/bin/env bash
# Serve $ASSET_DIR/<file name of the URL> to the -o file; a missing file is a download error
out=""; prev=""
for a in "$@"; do [[ "${prev}" == -o ]] && out="${a}"; prev="${a}"; done
src="${ASSET_DIR}/$(basename "${@: -1}")"
[[ -f "${src}" ]] || exit 22
cp "${src}" "${out}"
"""

FAKE_MAMBA = """#!/usr/bin/env bash
echo "micromamba $*" >> "${TOOL_LOG}"
"""

FAKE_EXIT_0 = """#!/usr/bin/env bash
exit 0
"""


def _bcftools_stub(version: str) -> str:
    return f"#!/usr/bin/env bash\necho 'bcftools {version}'\n"


@pytest.fixture
def pharmcat(tmp_path):
    """setup_pharmcat.sh in a tmp HOME with stub micromamba, java, bcftools, python and curl (served from assets/)."""
    home = tmp_path / "home"
    tools = home / ".local" / "opt" / "wgs_tools"
    assets = tmp_path / "assets"
    assets.mkdir()
    stubs = tmp_path / "stub bin"
    _exe(stubs / "curl", FAKE_ASSET_CURL)
    _exe(tools / "bin" / "micromamba", FAKE_MAMBA)
    env_bin = tools / "pharmcat-env" / "bin"
    _exe(env_bin / "java", "#!/usr/bin/env bash\necho 'openjdk version \"21\"' >&2\n")
    _exe(env_bin / "bcftools", _bcftools_stub("1.25"))
    _exe(env_bin / "bgzip", FAKE_EXIT_0)
    _exe(env_bin / "python", FAKE_EXIT_0)
    env = {**os.environ, "HOME": str(home), "WGS_TOOLS_DIR": str(tools), "ASSET_DIR": str(assets),
           "TOOL_LOG": str(tmp_path / "tools.log"), "PATH": f"{stubs}{os.pathsep}{os.environ.get('PATH', '')}"}
    return {"script": SCRIPTS / "setup_pharmcat.sh", "home": home, "tools": tools, "assets": assets, "env": env,
            "pc_dir": tools / "pharmcat", "wrapper": home / ".local" / "bin" / "pharmcat_pipeline",
            "log": tmp_path / "tools.log", "tmp": tmp_path}


def _run_setup(script: Path, env: dict) -> subprocess.CompletedProcess:
    return subprocess.run(["bash", str(script)], env=env, capture_output=True, text=True,
                          stdin=subprocess.DEVNULL, timeout=60)


def _serve_pharmcat_assets(assets: Path) -> dict[str, str]:
    """Synthetic release files in assets/, and the sha256 of each by its published name."""
    import hashlib
    import tarfile
    ver = "3.4.0"
    src = assets / "src"
    (src / "pharmcat").mkdir(parents=True)
    (src / "pharmcat" / "pharmcat_pipeline").write_text("# synthetic\n", encoding="utf-8")
    with tarfile.open(assets / f"pharmcat-pipeline-{ver}.tar.gz", "w:gz") as tf:
        tf.add(src / "pharmcat" / "pharmcat_pipeline", arcname="pharmcat/pharmcat_pipeline")
    (assets / f"pharmcat_positions_{ver}.vcf.bgz").write_bytes(b"synthetic bgz")
    (assets / f"pharmcat_positions_{ver}.vcf.bgz.csi").write_bytes(b"synthetic csi")
    return {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in assets.iterdir() if p.is_file()}


def _script_with_pins(script: Path, dest: Path, shas: dict[str, str]) -> Path:
    """A copy of setup_pharmcat.sh whose three PharmCAT pins match the synthetic assets."""
    import re
    text = script.read_text(encoding="utf-8")
    for var, name in (("PHARMCAT_PIPELINE_SHA256", "pharmcat-pipeline-3.4.0.tar.gz"),
                      ("PHARMCAT_POSITIONS_SHA256", "pharmcat_positions_3.4.0.vcf.bgz"),
                      ("PHARMCAT_POSITIONS_CSI_SHA256", "pharmcat_positions_3.4.0.vcf.bgz.csi")):
        text, n = re.subn(rf'^{var}="[0-9a-f]{{64}}"', f'{var}="{shas[name]}"', text, flags=re.M)
        assert n == 1, var
    dest.write_text(text, encoding="utf-8", newline="\n")
    return dest


def test_setup_pharmcat_checksum_mismatch_fails_loudly_and_installs_nothing(pharmcat):
    _serve_pharmcat_assets(pharmcat["assets"])  # synthetic bytes never match the real pinned sha256 values
    proc = _run_setup(pharmcat["script"], pharmcat["env"])
    assert proc.returncode == 1 and "sha256 mismatch" in proc.stderr
    assert not pharmcat["pc_dir"].exists() and not pharmcat["wrapper"].exists()
    assert not list(pharmcat["tools"].glob(".pharmcat-setup.*"))


def test_setup_pharmcat_failed_upgrade_keeps_the_old_install_and_wrapper(pharmcat):
    _serve_pharmcat_assets(pharmcat["assets"])
    pharmcat["pc_dir"].mkdir(parents=True)
    (pharmcat["pc_dir"] / "old_marker").write_text("old", encoding="utf-8")
    pharmcat["wrapper"].parent.mkdir(parents=True)
    pharmcat["wrapper"].write_text("old wrapper", encoding="utf-8")
    proc = _run_setup(pharmcat["script"], pharmcat["env"])
    assert proc.returncode == 1
    assert (pharmcat["pc_dir"] / "old_marker").read_text(encoding="utf-8") == "old"
    assert pharmcat["wrapper"].read_text(encoding="utf-8") == "old wrapper"


def test_setup_pharmcat_good_downloads_replace_the_old_install_in_one_swap(pharmcat):
    shas = _serve_pharmcat_assets(pharmcat["assets"])
    script = _script_with_pins(pharmcat["script"], pharmcat["tmp"] / "setup_pharmcat.sh", shas)
    pharmcat["pc_dir"].mkdir(parents=True)
    (pharmcat["pc_dir"] / "old_marker").write_text("old", encoding="utf-8")
    proc = _run_setup(script, pharmcat["env"])
    assert proc.returncode == 0, proc.stderr + proc.stdout
    assert not (pharmcat["pc_dir"] / "old_marker").exists()
    assert (pharmcat["pc_dir"] / "pharmcat_positions_3.4.0.vcf.bgz").read_bytes() == b"synthetic bgz"
    assert (pharmcat["pc_dir"] / ".installed-3.4.0").read_text(encoding="utf-8").strip() == "pharmcat/pharmcat_pipeline"
    assert str(pharmcat["pc_dir"] / "pharmcat" / "pharmcat_pipeline") in pharmcat["wrapper"].read_text(encoding="utf-8")
    assert not list(pharmcat["tools"].glob(".pharmcat-setup.*"))


def test_setup_pharmcat_refuses_a_version_without_a_pinned_checksum(pharmcat):
    proc = _run_setup(pharmcat["script"], {**pharmcat["env"], "PHARMCAT_VER": "9.9.9"})
    assert proc.returncode == 1 and "no pinned sha256" in proc.stderr and not pharmcat["pc_dir"].exists()


def test_setup_pharmcat_updates_an_older_htslib_environment_to_the_pinned_release(pharmcat):
    _exe(pharmcat["tools"] / "pharmcat-env" / "bin" / "bcftools", _bcftools_stub("1.24"))
    pharmcat["pc_dir"].mkdir(parents=True)
    (pharmcat["pc_dir"] / ".installed-3.4.0").write_text("/old/abs/pharmcat_pipeline", encoding="utf-8")
    (pharmcat["pc_dir"] / "pharmcat_positions_3.4.0.vcf.bgz").write_bytes(b"x")
    proc = _run_setup(pharmcat["script"], pharmcat["env"])
    assert proc.returncode == 0, proc.stderr + proc.stdout
    log = pharmcat["log"].read_text(encoding="utf-8")
    assert "install -y" in log and "bcftools=1.25" in log and "htslib=1.25" in log
    assert "/old/abs/pharmcat_pipeline" in pharmcat["wrapper"].read_text(encoding="utf-8")


def test_setup_pharmcat_leaves_a_current_environment_alone(pharmcat):
    pharmcat["pc_dir"].mkdir(parents=True)
    (pharmcat["pc_dir"] / ".installed-3.4.0").write_text("pharmcat/pharmcat_pipeline", encoding="utf-8")
    (pharmcat["pc_dir"] / "pharmcat_positions_3.4.0.vcf.bgz").write_bytes(b"x")
    assert _run_setup(pharmcat["script"], pharmcat["env"]).returncode == 0
    assert not pharmcat["log"].exists()


def _function_text(script: Path, name: str) -> str:
    lines = script.read_text(encoding="utf-8").splitlines()
    start = next(i for i, line in enumerate(lines) if line.startswith(f"{name}()"))
    end = next(i for i in range(start, len(lines)) if lines[i] == "}")
    return "\n".join(lines[start:end + 1])


def _git(cwd: Path, *args: str) -> str:
    return subprocess.run(["git", "-c", "user.email=t@example.test", "-c", "user.name=t", *args], cwd=cwd,
                          capture_output=True, text=True, check=True).stdout.strip()


def test_setup_bam_tools_clone_pinned_installs_only_the_pinned_commit(tmp_path):
    upstream = tmp_path / "upstream"
    upstream.mkdir()
    _git(upstream, "init", "-q")
    (upstream / "f.txt").write_text("one", encoding="utf-8")
    _git(upstream, "add", ".")
    _git(upstream, "commit", "-q", "-m", "one")
    pinned = _git(upstream, "rev-parse", "HEAD")
    (upstream / "f.txt").write_text("two", encoding="utf-8")
    _git(upstream, "commit", "-q", "-am", "two")
    _git(upstream, "config", "uploadpack.allowAnySHA1InWant", "true")
    func = _function_text(SCRIPTS / "setup_bam_tools.sh", "clone_pinned")
    tools = tmp_path / "tools"
    tools.mkdir()

    def clone(url: str, name: str, commit: str):
        return subprocess.run(["bash", "-c", f'set -euo pipefail\nTOOLS_DIR="{tools}"\n{func}\nclone_pinned "{url}" "{tools}/{name}" "{commit}"'],
                              capture_output=True, text=True, stdin=subprocess.DEVNULL, timeout=60)

    good = clone(upstream.as_uri(), "good", pinned)
    assert good.returncode == 0, good.stderr
    assert (tools / "good" / "f.txt").read_text(encoding="utf-8") == "one"
    bad = clone(upstream.as_uri(), "bad", "0" * 40)
    assert bad.returncode == 1 and "nothing was installed" in bad.stderr
    assert not (tools / "bad").exists() and not list(tools.glob(".clone.*"))


def test_setup_scripts_pin_their_downloads_and_do_not_pipe_help_into_head():
    import re
    bam = (SCRIPTS / "setup_bam_tools.sh").read_text(encoding="utf-8")
    assert not re.search(r"--help\s*\|\s*head", bam)
    assert "git clone" not in bam
    assert re.search(r'^SMN_COMMIT="[0-9a-f]{40}"$', bam, re.M) and re.search(r'^CYRIUS_COMMIT="[0-9a-f]{40}"$', bam, re.M)
    pharm = (SCRIPTS / "setup_pharmcat.sh").read_text(encoding="utf-8")
    for text in (bam, pharm):
        assert re.search(r'^MICROMAMBA_SHA256="[0-9a-f]{64}"$', text, re.M)
        assert "sha256sum -c" in text and "micromamba/api" not in text and "micro.mamba.pm" not in text
    assert 'bcftools=${HTS_VER}' in pharm and 'HTS_VER="1.25"' in pharm
    prs = (SCRIPTS / "setup_prs_references.sh").read_text(encoding="utf-8")
    assert "plink2_linux_x86_64_20261107.zip" in prs and "latest" not in prs
