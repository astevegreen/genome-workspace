"""Audit tests for Step 9 (scripts/09_polygenic_risk.py): error handling around plink2 and file I/O.

Every genotype, weight, position and population value here is made up; plink2 is replaced by fakes.
"""

from __future__ import annotations

import gzip
import importlib.util
import io
import json
import sys
from pathlib import Path

import pandas as pd
import pysam
import pytest

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))


def _load_prs_module():
    spec = importlib.util.spec_from_file_location("step09_polygenic_risk_audit", SCRIPT_DIR / "09_polygenic_risk.py")
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


prs = _load_prs_module()

SYNTH_PANEL = [("PGSA", "Trait A", "Cat One", "Both", "synthetic score A")]
SCORE_HEAD = "rsID\tchr_name\tchr_position\teffect_allele\tother_allele\teffect_weight\thm_chr\thm_pos\thm_inferOtherAllele"


def _vcf_text(body: list[str]) -> str:
    head = [
        "##fileformat=VCFv4.2",
        '##FILTER=<ID=PASS,Description="All filters passed">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "##contig=<ID=1,length=100000>",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
    ]
    return "\n".join(head + body) + "\n"


def _write_vcf(path: Path, body: list[str], index: bool = True) -> Path:
    raw = path.with_suffix("")
    raw.write_text(_vcf_text(body), encoding="utf-8")
    pysam.tabix_compress(str(raw), str(path), force=True)
    if index:
        pysam.tabix_index(str(path), preset="vcf", force=True)
    return path


def _aims(path: Path) -> Path:
    afs = {"EUR": 0.9, "AFR": 0.1, "EAS": 0.1, "SAS": 0.1, "AMR": 0.1}
    pd.DataFrame([{"id": "1:100:A:G", "chrom": "1", "pos": 100, "ref": "A", "alt": "G", **afs}]).to_csv(
        path, sep="\t", index=False
    )
    return path


def _patch_paths(monkeypatch: pytest.MonkeyPatch, root: Path) -> Path:
    prs_dir = root / "data" / "reference" / "prs"
    monkeypatch.setattr(prs, "REPO_ROOT", root)
    monkeypatch.setattr(prs, "REFERENCE_DIR", root / "data" / "reference")
    monkeypatch.setattr(prs, "PRS_DIR", prs_dir)
    monkeypatch.setattr(prs, "KG_DIR", prs_dir / "1000g_hg38")
    monkeypatch.setattr(prs, "SCORES_DIR", prs_dir / "scores")
    monkeypatch.setattr(prs, "PREPARED_DIR", prs_dir / "prepared")
    monkeypatch.setattr(prs, "PGS_PANEL", SYNTH_PANEL)
    monkeypatch.setattr(prs, "_find_plink2", lambda: "plink2")
    return prs_dir


def _setup_build_inputs(prs_dir: Path, with_scores: bool = True) -> None:
    kg, scores = prs_dir / "1000g_hg38", prs_dir / "scores"
    kg.mkdir(parents=True)
    scores.mkdir(parents=True)
    for name in ("all_hg38.pgen", "all_hg38_noannot.pvar.zst"):
        (kg / name).write_bytes(b"")
    (kg / "hg38_corrected.psam").write_text("#IID\tSEX\tSuperPop\nS1\t1\tEUR\n", encoding="utf-8")
    if with_scores:
        with gzip.open(scores / "PGSA_hmPOS_GRCh38.txt.gz", "wt", encoding="utf-8") as fh:
            fh.write(SCORE_HEAD + "\nx\t1\t100\tG\tA\t0.5\t1\t100\t\n")


class _FakePopen:
    """Stands in for `plink2 --zst-decompress`; class attributes set the behaviour per test."""

    lines: list[str] = []
    exit_code = 0
    stderr_text = ""
    last: "_FakePopen | None" = None

    def __init__(self, cmd, stderr=None, **_kw) -> None:
        assert "--zst-decompress" in cmd
        self.stdout = io.StringIO("".join(self.lines))
        self.returncode: int | None = None
        self.killed = False
        if stderr is not None and hasattr(stderr, "write"):
            stderr.write(self.stderr_text)
        type(self).last = self

    def wait(self) -> int:
        self.returncode = -9 if self.killed else self.exit_code
        return self.returncode

    def kill(self) -> None:
        self.killed = True


# --------------------------------------------------------------------------- unindexed personal VCF


def test_score_personal_wgs_refuses_an_unindexed_vcf(tmp_path: Path) -> None:
    # Before the fix every fetch raised ValueError, was read as "contig absent", and the score became the offset.
    vcf = _write_vcf(tmp_path / "s.vcf.gz", ["1\t100\t.\tA\tG\t50\tPASS\t.\tGT\t1/1"], index=False)
    combined = tmp_path / "combined.tsv"
    combined.write_text("ID\tALT\tPGSA\n1:100:A:G\tG\t0.5\n", encoding="utf-8")
    with pytest.raises(FileNotFoundError, match="index"):
        prs.score_personal_wgs(vcf, combined, {"scores": {"PGSA": {"ref_offset": 0.0}}})


def test_estimate_superpopulation_refuses_an_unindexed_vcf(tmp_path: Path) -> None:
    # Before the fix every marker was skipped and the result silently fell back to the first superpopulation.
    vcf = _write_vcf(tmp_path / "s.vcf.gz", ["1\t100\t.\tA\tG\t50\tPASS\t.\tGT\t1/1"], index=False)
    with pytest.raises(FileNotFoundError, match="index"):
        prs.estimate_superpopulation(vcf, _aims(tmp_path / "aims.tsv"))


def test_indexed_vcf_still_scores(tmp_path: Path) -> None:
    vcf = _write_vcf(tmp_path / "s.vcf.gz", ["1\t100\t.\tA\tG\t50\tPASS\t.\tGT\t1/1"])
    combined = tmp_path / "combined.tsv"
    combined.write_text("ID\tALT\tPGSA\n1:100:A:G\tG\t0.5\n", encoding="utf-8")
    raw, hits = prs.score_personal_wgs(vcf, combined, {"scores": {"PGSA": {"ref_offset": 0.25}}})
    assert raw == {"PGSA": pytest.approx(1.25)}
    assert hits == {"PGSA": 1}


# --------------------------------------------------------------------------- plink2 --zst-decompress


def test_zst_decompress_failure_reports_plink2_stderr(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    prs_dir = _patch_paths(monkeypatch, tmp_path)
    _setup_build_inputs(prs_dir)
    monkeypatch.setattr(_FakePopen, "lines", ["#CHROM\tPOS\tID\tREF\tALT\n"])
    monkeypatch.setattr(_FakePopen, "exit_code", 2)
    monkeypatch.setattr(_FakePopen, "stderr_text", "Error: synthetic decompression failure\n")
    monkeypatch.setattr(prs.subprocess, "Popen", _FakePopen)

    with pytest.raises(RuntimeError, match="exit code 2: Error: synthetic decompression failure"):
        prs.build_reference_distributions()
    prepared = prs_dir / "prepared"
    assert not (prepared / "build_meta.json").exists()
    assert not (prepared / "_tmp_chrom_buckets").exists()


def test_exception_mid_stream_stops_plink2(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    prs_dir = _patch_paths(monkeypatch, tmp_path)
    _setup_build_inputs(prs_dir)
    monkeypatch.setattr(_FakePopen, "lines", ["1\tnot_a_position\t.\tA\tG\n"])
    monkeypatch.setattr(_FakePopen, "exit_code", 0)
    monkeypatch.setattr(_FakePopen, "stderr_text", "")
    monkeypatch.setattr(prs.subprocess, "Popen", _FakePopen)

    with pytest.raises(ValueError):
        prs.build_reference_distributions()
    proc = _FakePopen.last
    assert proc is not None and proc.killed and proc.returncode is not None
    assert proc.stdout.closed
    assert not (prs_dir / "prepared" / "_tmp_chrom_buckets").exists()


def test_missing_scoring_file_removes_temporary_buckets(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    prs_dir = _patch_paths(monkeypatch, tmp_path)
    _setup_build_inputs(prs_dir, with_scores=False)
    with pytest.raises(FileNotFoundError, match="Missing PGS scoring file"):
        prs.build_reference_distributions()
    assert not (prs_dir / "prepared" / "_tmp_chrom_buckets").exists()


# --------------------------------------------------------------------------- atomic writes


def test_atomic_write_keeps_the_old_file_when_the_write_fails(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    target = tmp_path / "ref_distributions.json"
    target.write_text('{"old": true}', encoding="utf-8")

    def broken_replace(self, _dst):
        raise OSError("synthetic interruption")

    monkeypatch.setattr(Path, "replace", broken_replace)
    with pytest.raises(OSError):
        prs._atomic_write_text(target, '{"new": true}')
    assert json.loads(target.read_text(encoding="utf-8")) == {"old": True}


def test_atomic_write_replaces_and_leaves_no_part_file(tmp_path: Path) -> None:
    target = tmp_path / "ancestry_afs.tsv"
    prs._atomic_write_text(target, "a\tb\n1\t2\n")
    assert target.read_text(encoding="utf-8") == "a\tb\n1\t2\n"
    assert not list(tmp_path.glob("*.part"))


# --------------------------------------------------------------------------- run_sample_prs inputs


def _setup_sample(root: Path, prs_dir: Path, with_aims: bool = True) -> None:
    prepared = prs_dir / "prepared"
    prepared.mkdir(parents=True)
    ref = [float(x) for x in range(-5, 5)]
    pops = {sp: {"n": 10, "mean": -0.5, "sd": 1.0, "sorted_scores": ref} for sp in (*prs.SUPERPOPS, "ALL")}
    dists = {"scores": {"PGSA": {"ref_offset": 0.0, "n_total_pgs": 1, "n_matched_1000g": 1, "populations": pops}}}
    (prs_dir / "ref_distributions.json").write_text(json.dumps(dists), encoding="utf-8")
    (prepared / "combined_pgs_alt_scores.tsv").write_text("ID\tALT\tPGSA\n1:100:A:G\tG\t1\n", encoding="utf-8")
    if with_aims:
        _aims(prs_dir / "ancestry_afs.tsv")
    proc = root / "data" / "processed" / "synthetic"
    proc.mkdir(parents=True)
    _write_vcf(proc / "snp_indel.variants.norm.vcf.gz", ["1\t100\t.\tA\tG\t50\tPASS\t.\tGT\t0/1"])


def test_unknown_superpop_override_fails_before_the_ancestry_pass(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    prs_dir = _patch_paths(monkeypatch, tmp_path)
    _setup_sample(tmp_path, prs_dir)

    def no_ancestry(*_a, **_k):
        raise AssertionError("ancestry should not be estimated for an invalid override")

    monkeypatch.setattr(prs, "estimate_superpopulation", no_ancestry)
    with pytest.raises(ValueError, match="Unknown --superpop 'XYZ'"):
        prs.run_sample_prs("synthetic", override_pop="XYZ")


def test_valid_superpop_override_still_runs(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    prs_dir = _patch_paths(monkeypatch, tmp_path)
    _setup_sample(tmp_path, prs_dir)
    prs.run_sample_prs("synthetic", override_pop="eas")
    out = tmp_path / "results" / "reports" / "synthetic" / "polygenic_risk_scores.json"
    assert json.loads(out.read_text(encoding="utf-8"))["scores"][0]["ref_superpop"] == "EAS"


def test_missing_ancestry_table_is_reported_by_path(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    prs_dir = _patch_paths(monkeypatch, tmp_path)
    _setup_sample(tmp_path, prs_dir, with_aims=False)
    with pytest.raises(FileNotFoundError, match="ancestry_afs.tsv"):
        prs.run_sample_prs("synthetic")
