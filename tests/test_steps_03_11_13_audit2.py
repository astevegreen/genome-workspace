"""Second audit pass over Steps 3, 11 and 13 and the lib helpers they call.

Synthetic data only: fabricated repos in tmp_path, faked bcftools / BAM reader, made-up sample labels.
"""

from __future__ import annotations

import contextlib
import importlib.util
import json
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import pytest

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from lib import identity  # noqa: E402
from lib.identity import genotype_bam_at_sites, render_identity_report  # noqa: E402


def _load_script_module(filename: str, mod_name: str):
    spec = importlib.util.spec_from_file_location(mod_name, SCRIPT_DIR / filename)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


step3 = _load_script_module("03_sample_identity_qc.py", "step3_identity_audit2")


def _run(monkeypatch, mod, *argv: str) -> int:
    monkeypatch.setattr(sys, "argv", [mod.__name__, *argv])
    try:
        mod.main()
    except SystemExit as exc:
        return exc.code if isinstance(exc.code, int) else 1
    return 0


def _touch(path: Path, data: bytes = b"x") -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)
    return path


# =========================================================================== lib.identity: BAM genotyping

BAM_CALLS_VCF = (
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=chr1,length=10000>\n"
    '##INFO=<ID=INDEL,Number=0,Type=Flag,Description="Indel">\n'
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
    # site 100: the SNV call, then an indel record mpileup anchors at the same position
    "chr1\t100\t.\tA\tG\t50\t.\t.\tGT:DP\t0/1:30\n"
    "chr1\t100\t.\tAT\tA\t5\t.\tINDEL\tGT:DP\t0/0:30\n"
    # site 200: the SNV call, then an insertion anchored there
    "chr1\t200\t.\tC\tT\t50\t.\t.\tGT:DP\t1/1:25\n"
    "chr1\t200\t.\tC\tCA\t5\t.\tINDEL\tGT:DP\t0/0:25\n"
    # site 300: a reference call (ALT '.')
    "chr1\t300\t.\tG\t.\t50\t.\t.\tGT:DP\t0/0:20\n"
)


def test_bam_genotyping_ignores_indel_records_at_a_site(tmp_path, monkeypatch):
    work = tmp_path / "w"

    def fake_run(cmd, **kw):
        (work / "identity_bam_calls.vcf").write_text(BAM_CALLS_VCF, encoding="utf-8")
        return subprocess.CompletedProcess(cmd, 0, "", "")

    monkeypatch.setattr(identity.subprocess, "run", fake_run)
    sites = [{"chrom": "1", "pos": p} for p in (100, 200, 300)]
    calls = genotype_bam_at_sites(tmp_path / "s.bam", tmp_path / "ref.fa", sites, work, has_chr=True)
    assert calls[("1", 100)] == {"gt": ("A", "G"), "dp": 30}
    assert calls[("1", 200)] == {"gt": ("T", "T"), "dp": 25}
    assert calls[("1", 300)] == {"gt": ("G", "G"), "dp": 20}


# =========================================================================== lib.identity: report formatting

def test_identity_report_shows_a_dash_for_a_missing_depth_ratio():
    qc = {"status": "WARN", "summary": "s", "bam_check": {"status": "NOT_CHECKED", "reason": "r"},
          "sex_check": {"declared": "F", "bam": {"x_ratio": None, "y_ratio": None, "inferred": "UNCLEAR",
                                                 "status": "UNCLEAR"}}}
    md = render_identity_report("t", qc)
    assert "None" not in md
    assert "chrX —, chrY — of autosomal depth" in md
    qc["sex_check"]["bam"].update(x_ratio=1.02, y_ratio=0.0)
    assert "chrX 1.02x, chrY 0.0x of autosomal depth" in render_identity_report("t", qc)


def test_identity_report_row_for_a_failed_swap_check():
    qc = {"status": "FAIL", "summary": "s", "sex_check": {},
          "bam_check": {"status": "MISMATCH", "matching": 600, "compared": 1000, "discordance": 0.4,
                        "other_samples": [{"label": "u", "status": "NOT_CHECKED", "error": "synthetic error"}]}}
    md = render_identity_report("t", qc)
    assert "| BAM vs u's VCF | **NOT_CHECKED** | check failed: synthetic error |" in md


# =========================================================================== Step 3 orchestration

@pytest.fixture
def s3(tmp_path, monkeypatch):
    """A fabricated repo with two samples; the BAM reader, bcftools and sex inference are faked."""
    monkeypatch.setattr(step3, "REPO_ROOT", tmp_path)
    tsv = tmp_path / "config" / "samples.tsv"
    tsv.parent.mkdir(parents=True)
    tsv.write_text("label\tsample_id\tsex\nsampleA\tSID_A\tM\nsampleB\tSID_B\tF\n", encoding="utf-8")
    monkeypatch.setattr(step3, "SAMPLES_TSV", tsv)
    for label in ("sampleA", "sampleB"):
        _touch(step3.variants_vcf(label))
    state: dict[str, Any] = {"checks": [], "results": {}, "raise_for": set(),
                             "rep": tmp_path / "results" / "reports" / "sampleA",
                             "bam": tmp_path / "data" / "alignments" / "sampleA" / "sampleA.bam"}

    monkeypatch.setattr(step3, "vcf_chrx_metrics", lambda vcf: {})
    monkeypatch.setattr(step3, "sex_from_vcf", lambda m: "M")
    monkeypatch.setattr(step3, "index_stats", lambda bam: [("1", 1000, 500), ("X", 500, 120), ("Y", 300, 40)])
    monkeypatch.setattr(step3, "coverage_ratios", lambda stats: {"x_ratio": 0.5, "y_ratio": 0.4})
    monkeypatch.setattr(step3, "sex_from_coverage", lambda x, y: "M")
    header = SimpleNamespace(to_dict=lambda: {"RG": [{"ID": "rg1", "SM": "SID_A"}]})
    monkeypatch.setattr(step3, "open_alignment",
                        lambda bam, ref: contextlib.nullcontext(SimpleNamespace(references=["chr1"], header=header)))

    def fake_check(bam, vcf, fasta, work, has_chr, bcftools):
        label = vcf.parent.name
        state["checks"].append(label)
        if label in state["raise_for"]:
            raise RuntimeError("bcftools mpileup/call failed: synthetic failure\nsecond line")
        status = state["results"].get(label, "MATCH")
        disc = {"MATCH": 0.004, "MISMATCH": 0.4}[status]
        return {"sites": 1000, "compared": 1000, "matching": int(1000 * (1 - disc)), "low_depth": 0,
                "discordance": disc, "status": status}

    monkeypatch.setattr(step3, "check_bam_against", fake_check)
    return state


def _qc(state) -> dict:
    return json.loads((state["rep"] / "sample_identity_qc.json").read_text(encoding="utf-8"))


def test_step3_swap_search_error_keeps_the_fail_verdict(s3, monkeypatch, capsys):
    _touch(s3["bam"])
    s3["results"] = {"sampleA": "MISMATCH"}
    s3["raise_for"] = {"sampleB"}
    assert _run(monkeypatch, step3, "--sample", "sampleA") == 1
    qc = _qc(s3)
    assert qc["status"] == "FAIL" and qc["bam_check"]["status"] == "MISMATCH"
    assert qc["bam_check"]["other_samples"] == [
        {"label": "sampleB", "status": "NOT_CHECKED", "error": "bcftools mpileup/call failed: synthetic failure"}]
    assert "check failed: bcftools mpileup/call failed" in (s3["rep"] / "sample_identity_qc.md").read_text(encoding="utf-8")
    err = capsys.readouterr().err
    assert "Could not check the BAM against sampleB's VCF" in err and "SAMPLE IDENTITY QC FAILED" in err


def test_step3_reused_check_drops_the_reason_from_an_unreadable_run(s3, monkeypatch):
    _touch(s3["bam"])
    assert _run(monkeypatch, step3, "--sample", "sampleA") == 0
    real_find = step3.find_alignment
    parked = s3["bam"].with_name("parked")
    s3["bam"].rename(parked)  # the same link target, not there this run
    monkeypatch.setattr(step3, "find_alignment", lambda label: s3["bam"])
    assert _run(monkeypatch, step3, "--sample", "sampleA") == 0
    assert "reason" in _qc(s3)["bam_check"]  # carried over while the BAM was unreadable
    parked.rename(s3["bam"])
    monkeypatch.setattr(step3, "find_alignment", real_find)
    assert _run(monkeypatch, step3, "--sample", "sampleA") == 0
    bam = _qc(s3)["bam_check"]
    assert bam["status"] == "MATCH" and bam["carried_over"] is False
    assert "reason" not in bam
    assert s3["checks"] == ["sampleA"]  # the check itself ran once and was reused


def test_step3_crash_in_own_bam_check_does_not_leave_a_stale_pass(s3, monkeypatch, capsys):
    _touch(s3["bam"])
    assert _run(monkeypatch, step3, "--sample", "sampleA") == 0
    assert _qc(s3)["status"] == "PASS"
    s3["raise_for"] = {"sampleA"}
    assert _run(monkeypatch, step3, "--sample", "sampleA", "--force") == 1
    qc = _qc(s3)
    assert qc["status"] == "FAIL"
    assert qc["bam_check"]["status"] == "ERROR"
    assert qc["bam_check"]["error"] == "bcftools mpileup/call failed: synthetic failure"
    assert "the BAM check failed with an error" in qc["summary"]
    md = (s3["rep"] / "sample_identity_qc.md").read_text(encoding="utf-8")
    assert "| BAM vs VCF genotypes | **ERROR** | check failed: bcftools mpileup/call failed" in md
    assert identity.bam_results_usable(s3["rep"]) is False
    assert "SAMPLE IDENTITY QC FAILED" in capsys.readouterr().err
    # the next run re-checks rather than reusing the ERROR
    s3["raise_for"] = set()
    assert _run(monkeypatch, step3, "--sample", "sampleA") == 0
    assert _qc(s3)["bam_check"]["status"] == "MATCH"


def test_step3_crash_while_reading_the_alignment_records_fail(s3, monkeypatch):
    _touch(s3["bam"])
    assert _run(monkeypatch, step3, "--sample", "sampleA") == 0

    def broken_stats(bam):
        raise RuntimeError("samtools idxstats failed on sampleA.bam: synthetic")

    monkeypatch.setattr(step3, "index_stats", broken_stats)
    assert _run(monkeypatch, step3, "--sample", "sampleA") == 1
    qc = _qc(s3)
    assert qc["status"] == "FAIL" and qc["bam_check"]["status"] == "ERROR"
