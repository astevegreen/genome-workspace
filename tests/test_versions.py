"""W-23: version collection and header_block (fake tool folders, patched subprocess; synthetic data only)."""

from __future__ import annotations

import gzip
import json
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from lib import versions as vm
from lib.snapshot import build_snapshot, load_snapshot, write_snapshot


def _fake_run(outputs: dict[str, str]):
    calls: list[list[str]] = []

    def run(cmd, cwd=None, capture_output=True, text=True, timeout=None, check=False, **kwargs):
        calls.append(list(cmd))
        assert timeout is not None  # every subprocess carries a timeout
        key = Path(cmd[0]).name if cmd[0] != "git" else "git " + cmd[1]
        if key not in outputs:
            raise FileNotFoundError(cmd[0])
        return subprocess.CompletedProcess(cmd, 0, stdout=outputs[key], stderr="")

    run.calls = calls
    return run


def _tools(tmp_path: Path) -> Path:
    tools = tmp_path / "tools"
    (tools / "t1k-env" / "conda-meta").mkdir(parents=True)
    (tools / "t1k-env" / "conda-meta" / "t1k-1.0.9-h123_0.json").write_text("{}")
    (tools / "t1k-env" / "conda-meta" / "numpy-2.0.0-py312_0.json").write_text("{}")
    (tools / "t1k_hlaidx" / "hlaidx").mkdir(parents=True)
    (tools / "t1k_hlaidx" / "hlaidx" / "hla.dat").write_text("ID   x\nCC   IPD-IMGT/HLA Release 3.99.0 of 2099-01-01\n")
    (tools / "Cyrius" / ".git").mkdir(parents=True)
    return tools


def _ref(tmp_path: Path) -> Path:
    ref = tmp_path / "ref"
    (ref / "prs" / "scores").mkdir(parents=True)
    with gzip.open(ref / "prs" / "scores" / "PGS000999_hmPOS_GRCh38.txt.gz", "wt") as fh:
        fh.write("#format_version=2.0\n#pgs_name=fake_score\n#genome_build=GRCh38\nrsID\tweight\n")
    return ref


def _collect(tmp_path, monkeypatch, outputs, bin_dir=None):
    monkeypatch.setattr(vm.subprocess, "run", _fake_run(outputs))
    monkeypatch.setattr(vm.shutil, "which", lambda n: None)
    monkeypatch.setattr(vm, "_cache", {})
    return vm.collect_versions(tmp_path / "repo", _tools(tmp_path), bin_dir or tmp_path / "nobin", _ref(tmp_path), refresh=True)


def test_collects_fake_sources(tmp_path, monkeypatch):
    (tmp_path / "repo").mkdir()
    bindir = tmp_path / "bin"
    bindir.mkdir()
    for name in ("bcftools", "plink2"):
        exe = bindir / name
        exe.write_text("")
        exe.chmod(0o755)
    v = _collect(tmp_path, monkeypatch, {"git rev-parse": "abc1234\n", "git status": "", "bcftools": "bcftools 9.9\nUsing htslib\n",
                                         "plink2": "PLINK v2.0 fake"}, bindir)
    assert v["pipeline_commit"] == "abc1234"
    assert v["tools"]["bcftools"] == "9.9"
    assert v["tools"]["samtools"] == vm.NOT_FOUND
    assert v["conda"] == {"t1k": "1.0.9"}
    assert v["hla_database"] == "IPD-IMGT/HLA 3.99.0"
    assert v["pgs_files"] == {"PGS000999": "fake_score / GRCh38 / 2.0"}
    assert v["tool_checkouts"] == {"Cyrius": "abc1234"}
    json.dumps(v)


def test_dirty_flag(tmp_path, monkeypatch):
    (tmp_path / "repo").mkdir()
    v = _collect(tmp_path, monkeypatch, {"git rev-parse": "abc1234", "git status": " M scripts/x.py"})
    assert v["pipeline_commit"] == "abc1234 (dirty)"


def test_missing_everything_never_raises(tmp_path, monkeypatch):
    monkeypatch.setattr(vm.subprocess, "run", _fake_run({}))
    monkeypatch.setattr(vm.shutil, "which", lambda n: None)
    monkeypatch.setattr(vm, "_cache", {})
    v = vm.collect_versions(tmp_path / "nope", tmp_path / "no_tools", tmp_path / "nobin", tmp_path / "noref", refresh=True)
    assert v["pipeline_commit"] == vm.NOT_FOUND
    assert v["tool_checkouts"] == {} and v["conda"] == {}
    assert all(t == vm.NOT_FOUND for t in v["tools"].values())
    assert "not found" in vm.header_block("sample_a", versions=v)


def test_timeout_is_swallowed(tmp_path, monkeypatch):
    def boom(*a, **k):
        raise subprocess.TimeoutExpired("x", 5)

    (tmp_path / "repo").mkdir()
    monkeypatch.setattr(vm.subprocess, "run", boom)
    monkeypatch.setattr(vm.shutil, "which", lambda n: "/usr/bin/" + n)
    monkeypatch.setattr(vm, "_cache", {})
    v = vm.collect_versions(tmp_path / "repo", tmp_path, tmp_path, tmp_path, refresh=True)
    assert v["tools"]["bcftools"] == vm.NOT_FOUND


def test_cached_per_process(tmp_path, monkeypatch):
    (tmp_path / "repo").mkdir()
    fake = _fake_run({"git rev-parse": "abc1234", "git status": ""})
    monkeypatch.setattr(vm.subprocess, "run", fake)
    monkeypatch.setattr(vm.shutil, "which", lambda n: None)
    monkeypatch.setattr(vm, "_cache", {})
    args = (tmp_path / "repo", tmp_path / "t", tmp_path / "b", tmp_path / "r")
    a = vm.collect_versions(*args)
    n = len(fake.calls)
    assert vm.collect_versions(*args) is a and len(fake.calls) == n


def test_header_block_sample_output():
    v = {"pipeline_commit": "abc1234", "tools": {"bcftools": "1.20", "plink2": "PLINK v2.0"}, "conda": {"t1k": "1.0.9"},
         "hla_database": "IPD-IMGT/HLA 3.99.0", "pgs_files": {"PGS000999": "x"},
         "reference": {"clinvar_date": "2099-01-01", "gencc_date": "2099-01-02", "gencode_release": "v46"}}
    text = vm.header_block("sample_a", "sex and relatedness checks passed", versions=v, run_date="2099-02-03")
    lines = text.splitlines()
    # Every line but the last ends in a markdown line break, so a viewer keeps them on separate lines
    assert all(line.endswith("  ") for line in lines[:-1]) and not lines[-1].endswith(" ")
    assert [line.rstrip() for line in lines] == [
        "**Sample:** sample_a",
        "**Run date:** 2099-02-03 | **Pipeline commit:** abc1234",
        "**Tools:** bcftools 1.20 | samtools not found | plink2 PLINK v2.0 | VEP not found | PharmCAT not found | "
        "T1K 1.0.9 | ExpansionHunter not found",
        "**Data:** ClinVar 2099-01-01 | GenCC 2099-01-02 | GENCODE v46 | HLA database IPD-IMGT/HLA 3.99.0 | 1 PGS score file(s)",
        "**Identity check:** sex and relatedness checks passed",
    ]
    assert "Identity" not in vm.header_block("", versions=v) and "Sample" not in vm.header_block("", versions=v)


def test_versions_survive_snapshot_roundtrip(tmp_path):
    meta = {"versions": {"pipeline_commit": "abc1234", "tools": {"bcftools": "1.20"}}, "run_failed": False}
    snap = build_snapshot("sample_a", "2099-01-01", meta, {}, [], [], [], [])
    write_snapshot(tmp_path / "2099-01-01.json", snap)
    assert load_snapshot(tmp_path / "2099-01-01.json")["meta"]["versions"]["pipeline_commit"] == "abc1234"


@pytest.mark.parametrize("banner, expected", [
    ("2001-02-03T04:05:06,[Starting ExpansionHunter v5.0.0]", "5.0.0"),
    ("PharmCAT v3.4.0", "3.4.0"),
    ("samtools 1.22.1\nUsing htslib 1.22.1", "1.22.1"),
    ("tool 2.0.0-a.5 (build 7)", "2.0.0-a.5"),
    ("no number here", "no number here"),
])
def test_tool_version_takes_the_version_number(tmp_path, monkeypatch, banner, expected):
    exe = tmp_path / "faketool"
    exe.write_text("")
    exe.chmod(0o755)
    monkeypatch.setattr(vm.shutil, "which", lambda name: None)
    monkeypatch.setattr(vm.subprocess, "run", _fake_run({"faketool": banner}))
    assert vm.tool_version("faketool", tmp_path) == expected
