"""Second audit of Step 10 (scripts/10_bam_blind_spots.py): caller output caching, temporary files and report
formatting. Synthetic data only; every external tool call is faked, so nothing real runs."""

from __future__ import annotations

import importlib.util
import json
import subprocess
import sys
from pathlib import Path
from typing import Any

import pysam
import pytest

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))


@pytest.fixture()
def step10():
    spec = importlib.util.spec_from_file_location("step10_audit2_mod", SCRIPT_DIR / "10_bam_blind_spots.py")
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _done(cmd: list[str], rc: int = 0, stdout: str = "", stderr: str = "") -> subprocess.CompletedProcess:
    return subprocess.CompletedProcess(cmd, rc, stdout, stderr)


def _arg(cmd: list[str], flag: str) -> str:
    return cmd[cmd.index(flag) + 1]


# --------------------------------------------------------------------------------- ExpansionHunter


def _eh_json(sex: str = "Male", gt: str = "20/22") -> dict[str, Any]:
    return {
        "SampleParameters": {"SampleId": "synthetic", "Sex": sex},
        "LocusResults": {"HTT": {"LocusId": "HTT", "Coverage": 30.0,
                                 "Variants": {"HTT": {"Genotype": gt, "RepeatUnit": "CAG"}}}},
    }


@pytest.fixture()
def eh(step10, tmp_path: Path, monkeypatch):
    tools = tmp_path / "tools"
    cat_dir = tools / "ExpansionHunter-v5.0.0-linux_x86_64" / "variant_catalog" / "grch38"
    cat_dir.mkdir(parents=True)
    (cat_dir / "variant_catalog.nochr.json").write_text("[]", encoding="utf-8")
    monkeypatch.setenv("WGS_TOOLS_DIR", str(tools))
    monkeypatch.setattr(step10, "find_tool", lambda name: f"/opt/{name}")
    bam = tmp_path / "s.bam"
    bam.write_bytes(b"")
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">1\nA\n", encoding="utf-8")
    work = tmp_path / "work"
    out_json = work / "expansion_hunter" / "s.json"
    calls: list[list[str]] = []

    def run(sex: str, writes: str | None, rc: int = 0) -> dict[str, Any]:
        def fake_run(cmd, **kw):
            calls.append(cmd)
            if writes is not None:
                Path(_arg(cmd, "--output-prefix") + ".json").write_text(writes, encoding="utf-8")
            return _done(cmd, rc, "", "tool failed" if rc else "")

        monkeypatch.setattr(step10.subprocess, "run", fake_run)
        return step10.run_expansion_hunter(bam, fasta, sex, work, "s", 1, has_chr=False)

    return run, calls, out_json


def test_eh_failed_run_output_is_not_reused_as_a_result(eh) -> None:
    """A non-zero exit that leaves a JSON behind used to be reported as an error once, then reused as OK."""
    run, calls, out_json = eh
    res = run("M", json.dumps(_eh_json()), rc=1)
    assert res["status"] == "ERROR" and not out_json.exists()
    assert out_json.with_name("s.json.failed").exists()  # kept for debugging
    res = run("M", json.dumps(_eh_json()))
    assert res["status"] == "OK" and len(calls) == 2  # the caller ran again


def test_eh_cache_made_with_another_sex_is_rerun(eh) -> None:
    """Regression: the cache ignored sex, so FMR1/AR stayed genotyped as female after samples.tsv said male."""
    run, calls, out_json = eh
    assert run("", json.dumps(_eh_json("Female")))["sex_used"] == "Female"  # unknown sex: EH's default
    res = run("M", json.dumps(_eh_json("Male")))
    assert len(calls) == 2 and res["sex_used"] == "Male"
    assert "--sex" in calls[1] and _arg(calls[1], "--sex") == "male"
    run("M", None)  # same sex: reused
    run("", None)  # unknown sex: any cached output is fine
    assert len(calls) == 2


def test_eh_rerun_message_names_no_sex(eh, capsys) -> None:
    """The re-run notice must not print the sample's sex (CodeQL: clear-text logging of private data)."""
    run, calls, out_json = eh
    run("", json.dumps(_eh_json("Female")))
    capsys.readouterr()
    run("M", json.dumps(_eh_json("Male")))
    out = capsys.readouterr().out.lower()
    assert "different sex setting" in out
    assert "female" not in out and "'male'" not in out


def test_eh_unreadable_cache_is_rerun_not_a_crash(eh) -> None:
    """A truncated cached JSON used to raise JSONDecodeError and stop the whole step."""
    run, calls, out_json = eh
    out_json.parent.mkdir(parents=True)
    out_json.write_text('{"LocusResults": {"HTT"', encoding="utf-8")
    res = run("M", json.dumps(_eh_json()))
    assert res["status"] == "OK" and len(calls) == 1 and res["loci"][0]["genotype"] == "20/22"


def test_eh_unreadable_fresh_output_is_an_error(eh) -> None:
    run, calls, out_json = eh
    res = run("M", "not json")
    assert res["status"] == "ERROR" and "unreadable" in res["error"] and not out_json.exists()


# ----------------------------------------------------------------------------- SMN, Cyrius and T1K

SMN_TSV = ("Sample\tisSMA\tisCarrier\tSMN1_CN\tSMN2_CN\tSMN2delta7-8_CN\tTotal_CN_raw\tFull_length_CN_raw\t"
           "g.27134T>G_CN\tSMN1_CN_raw\nsynthetic\tFalse\tFalse\t2\t2\t0\t4.0\t4.0\t0\t2.0\n")


def test_smn_failed_run_output_is_set_aside(step10, tmp_path: Path, monkeypatch) -> None:
    monkeypatch.setattr(step10, "find_tool", lambda name: "/opt/smn_caller.py")
    calls: list[list[str]] = []

    def fake_run(cmd, **kw):
        calls.append(cmd)
        out = Path(_arg(cmd, "--outDir"))
        (out / "s.tsv").write_text(SMN_TSV, encoding="utf-8")
        return _done(cmd, 1 if len(calls) == 1 else 0, "", "crashed after writing the TSV")

    monkeypatch.setattr(step10.subprocess, "run", fake_run)
    bam = tmp_path / "s.bam"
    bam.write_bytes(b"")
    assert step10.run_smn_caller(bam, tmp_path / "w", "s", 1)["status"] == "ERROR"
    assert (tmp_path / "w" / "smn_caller" / "s.tsv.failed").exists()
    assert step10.run_smn_caller(bam, tmp_path / "w", "s", 1)["status"] == "OK"
    assert len(calls) == 2


def test_smn_unreadable_json_is_an_error_not_a_crash(step10, tmp_path: Path, monkeypatch) -> None:
    monkeypatch.setattr(step10, "find_tool", lambda name: "/opt/smn_caller.py")
    monkeypatch.setattr(step10.subprocess, "run", lambda *a, **k: pytest.fail("cached output: tool must not run"))
    smn = tmp_path / "w" / "smn_caller"
    smn.mkdir(parents=True)
    (smn / "s.tsv").write_text(SMN_TSV, encoding="utf-8")
    (smn / "s.json").write_text('{"synthetic": {', encoding="utf-8")
    res = step10.run_smn_caller(tmp_path / "s.bam", tmp_path / "w", "s", 1)
    assert res["status"] == "ERROR" and "re-runs next time" in res["error"]
    assert not (smn / "s.tsv").exists() and (smn / "s.json.failed").exists()


def test_cyrius_failed_run_and_unreadable_json(step10, tmp_path: Path, monkeypatch) -> None:
    monkeypatch.setattr(step10, "find_tool", lambda name: "/opt/star_caller.py")

    def fake_run(cmd, **kw):
        out = Path(_arg(cmd, "--outDir"))
        (out / "s.tsv").write_text("Sample\tGenotype\tFilter\nsynthetic\t*1/*1\tPASS\n", encoding="utf-8")
        return _done(cmd, 3)

    monkeypatch.setattr(step10.subprocess, "run", fake_run)
    assert step10.run_cyrius(tmp_path / "s.bam", tmp_path / "w", "s", 1) == {"status": "ERROR", "error": "exit 3"}
    cyp = tmp_path / "w" / "cyrius"
    assert not (cyp / "s.tsv").exists() and (cyp / "s.tsv.failed").exists()

    (cyp / "s.tsv").write_text("Sample\tGenotype\tFilter\nsynthetic\t*1/*1\tPASS\n", encoding="utf-8")
    (cyp / "s.json").write_text("{", encoding="utf-8")
    res = step10.run_cyrius(tmp_path / "s.bam", tmp_path / "w", "s", 1)
    assert res["status"] == "ERROR" and "unreadable Cyrius output" in res["error"]
    assert not (cyp / "s.tsv").exists()


def _t1k_tools(tmp_path: Path, monkeypatch, step10) -> None:
    idx = tmp_path / "tools" / "t1k_hlaidx"
    idx.mkdir(parents=True)
    for name in ("hlaidx_dna_seq.fa", "hlaidx_dna_coord.fa", "hlaidx_dna_coord.nochr.fa"):
        (idx / name).write_text(">x\nA\n", encoding="utf-8")
    monkeypatch.setenv("WGS_TOOLS_DIR", str(tmp_path / "tools"))
    monkeypatch.setattr(step10, "find_tool", lambda name: "/opt/run-t1k")


def test_t1k_failed_run_output_is_set_aside(step10, tmp_path: Path, monkeypatch) -> None:
    _t1k_tools(tmp_path, monkeypatch, step10)

    def fake_run(cmd, **kw):
        (Path(_arg(cmd, "--od")) / "s_genotype.tsv").write_text("HLA-A\t1\tHLA-A*01:01\t5\t9\t.\t0\t0\t.\n",
                                                               encoding="utf-8")
        return _done(cmd, 1, "", "late failure")

    monkeypatch.setattr(step10.subprocess, "run", fake_run)
    bam = tmp_path / "s.bam"
    bam.write_bytes(b"")
    res = step10.run_t1k_hla(bam, tmp_path / "w", "s", 1, has_chr=True)
    assert res == {"status": "ERROR", "error": "late failure"}
    assert (tmp_path / "w" / "t1k" / "s_genotype.tsv.failed").exists()
    assert not (tmp_path / "w" / "t1k" / "s_genotype.tsv").exists()


@pytest.mark.parametrize("rc", [0, 1])
def test_t1k_temporary_bam_from_a_cram_is_removed(step10, tmp_path: Path, monkeypatch, rc: int) -> None:
    """The CRAM extract (all unmapped reads, gigabytes on a real genome) was left in the cache after T1K ran."""
    _t1k_tools(tmp_path, monkeypatch, step10)
    made: list[Path] = []

    def fake_extract(cram, coord_fa, out_dir, reference, threads):
        final = out_dir / "t1k_input.bam"
        final.write_bytes(b"synthetic")
        Path(f"{final}.bai").write_bytes(b"synthetic")
        made.append(final)
        return final

    seen: list[str] = []

    def fake_run(cmd, **kw):
        seen.append(_arg(cmd, "-b"))
        assert Path(_arg(cmd, "-b")).exists()  # still there while T1K runs
        (Path(_arg(cmd, "--od")) / "s_genotype.tsv").write_text("HLA-A\t1\tHLA-A*01:01\t5\t9\t.\t0\t0\t.\n",
                                                               encoding="utf-8")
        return _done(cmd, rc)

    monkeypatch.setattr(step10, "t1k_input_bam", fake_extract)
    monkeypatch.setattr(step10.subprocess, "run", fake_run)
    cram = tmp_path / "s.cram"
    cram.write_bytes(b"")
    res = step10.run_t1k_hla(cram, tmp_path / "w", "s", 1, has_chr=True)
    assert res["status"] == ("OK" if rc == 0 else "ERROR")
    assert seen == [str(made[0].resolve())]
    assert not made[0].exists() and not Path(f"{made[0]}.bai").exists()


def test_t1k_keeps_a_bam_input(step10, tmp_path: Path, monkeypatch) -> None:
    """Only the temporary CRAM extract is removed, never the alignment itself."""
    _t1k_tools(tmp_path, monkeypatch, step10)
    monkeypatch.setattr(step10.subprocess, "run", lambda cmd, **k: _done(cmd, 1))
    bam = tmp_path / "s.bam"
    bam.write_bytes(b"synthetic")
    Path(f"{bam}.bai").write_bytes(b"synthetic")
    step10.run_t1k_hla(bam, tmp_path / "w", "s", 1, has_chr=True)
    assert bam.exists() and Path(f"{bam}.bai").exists()


def test_t1k_unreadable_output_is_an_error(step10, tmp_path: Path, monkeypatch) -> None:
    _t1k_tools(tmp_path, monkeypatch, step10)
    t1k = tmp_path / "w" / "t1k"
    t1k.mkdir(parents=True)
    (t1k / "s_genotype.tsv").write_bytes(b"\xff\xfe\x00 not utf-8")
    res = step10.run_t1k_hla(tmp_path / "s.bam", tmp_path / "w", "s", 1, has_chr=True)
    assert res["status"] == "ERROR" and "unreadable T1K output" in res["error"]


# --------------------------------------------------------------------------------- report formatting


def test_report_keeps_a_multiline_caller_error_on_one_line(step10, tmp_path: Path) -> None:
    """A caller's stderr tail is multi-line; pasted raw it broke the italic line and could start a heading."""
    err = "Traceback (most recent call last):\n  File \"x.py\", line 1\n# not a heading\nValueError: boom\n"
    md = step10.render_bam_report(
        "t", tmp_path / "t.bam", {"status": "ERROR", "error": err}, {"status": "ERROR", "error": err},
        {"status": "ERROR", "error": err}, [], [], {"status": "ERROR", "error": err},
        {"status": "ERROR", "error": err},
    )
    one = '_Unavailable: ERROR (Traceback (most recent call last): File "x.py", line 1 # not a heading ValueError: boom)_'
    assert md.count(one) == 5
    assert "\n# not a heading" not in md


# ------------------------------------------------------------------------- owner decisions (pinned)


def _write_bam(path: Path, contigs: list[tuple[str, int]]) -> Path:
    header = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6", "SO": "coordinate"},
                                              "SQ": [{"SN": n, "LN": ln} for n, ln in contigs]})
    with pysam.AlignmentFile(str(path), "wb", header=header):
        pass
    pysam.index(str(path))
    return path


def test_phasing_pair_uses_the_alignments_name_for_mt(step10, tmp_path: Path) -> None:
    rep = tmp_path / "rep"
    rep.mkdir()
    (rep / "snp_indel_hom_hemi_comphet.tsv").write_text(
        "gene\tzygosity\tchrom\tpos\tref\talt\tvariant_id\trsid\n"
        "GENEM\tHET\tchrM\t100\tA\tG\tv1\t.\n"
        "GENEM\tHET\tchrM\t140\tC\tT\tv2\t.\n",
        encoding="utf-8",
    )
    bam = _write_bam(tmp_path / "nochr.bam", [("1", 10_000), ("MT", 16_569)])
    rows = step10.check_candidate_phasing(bam, rep, has_chr=False)
    assert len(rows) == 1


@pytest.mark.xfail(strict=True, raises=ValueError,
                   reason="For the owner: a phasing pair on a contig the alignment lacks under any name raises "
                   "ValueError and stops Step 10; the fix needs the owner's verdict name.")
def test_phasing_pair_on_a_missing_contig_does_not_crash(step10, tmp_path: Path) -> None:
    rep = tmp_path / "rep"
    rep.mkdir()
    (rep / "snp_indel_hom_hemi_comphet.tsv").write_text(
        "gene\tzygosity\tchrom\tpos\tref\talt\tvariant_id\trsid\n"
        "GENEM\tHET\tchrM\t100\tA\tG\tv1\t.\n"
        "GENEM\tHET\tchrM\t140\tC\tT\tv2\t.\n",
        encoding="utf-8",
    )
    bam = _write_bam(tmp_path / "nomt.bam", [("1", 10_000)])
    assert len(step10.check_candidate_phasing(bam, rep, has_chr=False)) == 1


def test_main_does_not_leave_stale_tsvs(step10, tmp_path: Path, monkeypatch) -> None:
    monkeypatch.setattr(step10, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(sys, "argv", ["step10", "--sample", "s"])
    d = tmp_path / "data" / "alignments" / "s"
    d.mkdir(parents=True)
    (d / "s.bam").write_bytes(b"synthetic")
    rep = tmp_path / "results" / "reports" / "s"
    rep.mkdir(parents=True)
    (rep / "bam_repeat_expansions.tsv").write_text("locus\nOLD\n", encoding="utf-8")
    (rep / "bam_sv_verification.tsv").write_text("cds_genes\nOLD\n", encoding="utf-8")
    monkeypatch.setattr(step10, "bam_verified", lambda rep, bam: (True, ""))
    monkeypatch.setattr(step10, "load_identity_qc", lambda rep: None)
    monkeypatch.setattr(step10, "get_sample_sex", lambda label: "F")
    monkeypatch.setattr(step10, "detect_bam_has_chr", lambda bam: True)
    off = {"status": "ERROR", "error": "synthetic"}
    for fn in ("run_expansion_hunter", "run_smn_caller", "run_cyrius", "run_t1k_hla"):
        monkeypatch.setattr(step10, fn, lambda *a, **k: off)
    monkeypatch.setattr(step10, "analyze_ta_repeat", lambda *a, **k: off)
    monkeypatch.setattr(step10, "refresh_pgx_card_with_bam", lambda *a, **k: None)
    (rep / "hla_disease_associations.tsv").write_text("trait\nOLD\n", encoding="utf-8")
    step10.main()
    assert not (rep / "hla_disease_associations.tsv").exists()
    assert not (rep / "bam_repeat_expansions.tsv").exists()
    assert not (rep / "bam_sv_verification.tsv").exists()
