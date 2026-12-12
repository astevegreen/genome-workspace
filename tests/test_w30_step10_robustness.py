"""W-30: Step 10 robustness. SV rows on a contig the alignment lacks, the caller cache key (tool, catalog and index
content), partial T1K temporary BAMs, and the ExpansionHunter catalog that matches the alignment's contig names.
Synthetic data only; no external tool runs."""

from __future__ import annotations

import importlib.util
import json
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pysam
import pytest

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from lib import alignment  # noqa: E402


@pytest.fixture()
def step10():
    spec = importlib.util.spec_from_file_location("step10_w30_mod", SCRIPT_DIR / "10_bam_blind_spots.py")
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _empty_bam(path: Path, contigs: list[tuple[str, int]]) -> Path:
    header = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6", "SO": "coordinate"},
                                              "SQ": [{"SN": n, "LN": ln} for n, ln in contigs]})
    with pysam.AlignmentFile(str(path), "wb", header=header):
        pass
    pysam.index(str(path))
    return path


# ------------------------------------------------------------------------------ SV rows on a missing contig

SV_HEADER = "source\tchrom\tstart\tend\tlength_bp\tsvtype\tgt_or_cn\tcds_genes\n"


def test_sv_on_a_missing_contig_is_kept_with_its_own_verdict(step10, tmp_path: Path) -> None:
    bam = _empty_bam(tmp_path / "s.bam", [("1", 100_000)])
    sv = tmp_path / "sv.tsv"
    sv.write_text(SV_HEADER + "cnv\t9\t1000\t3000\t2000\tDEL\t0/1\tGENEZ\n", encoding="utf-8")
    (row,) = step10.verify_exonic_svs_in_bam(bam, sv, has_chr=False)
    assert row["bam_verdict"] == "CONTIG_NOT_IN_ALIGNMENT"
    assert (row["chrom"], row["start"], row["end"], row["svtype"], row["cds_genes"]) == ("9", 1000, 3000, "DEL", "GENEZ")
    assert row["depth_ratio"] is None and row["inside_dp"] is None and row["clipped_reads"] is None

    md = step10.render_bam_report("t", bam, {}, {}, {}, [row], [])
    line = next(ln for ln in md.splitlines() if "GENEZ" in ln)
    assert "**CONTIG_NOT_IN_ALIGNMENT**" in line and "None" not in line and "| n/a | n/a | **n/a** |" in line


# ------------------------------------------------------------------------------ ExpansionHunter catalog choice


def _catalogs(tools: Path, chr_region: str = "chr4:100-130", bare_region: str = "4:100-130") -> Path:
    root = tools / "ExpansionHunter-v5.0.0-linux_x86_64" / "variant_catalog"
    for sub, name, region in (("hg38", "variant_catalog.json", chr_region),
                              ("grch38", "variant_catalog.json", bare_region),
                              ("grch38", "variant_catalog.nochr.json", bare_region)):
        (root / sub).mkdir(parents=True, exist_ok=True)
        (root / sub / name).write_text(json.dumps([{"LocusId": "L1", "ReferenceRegion": region}]), encoding="utf-8")
    return root


def test_catalog_matches_the_alignments_contig_names(step10, tmp_path: Path, monkeypatch) -> None:
    root = _catalogs(tmp_path / "tools")
    monkeypatch.setenv("WGS_TOOLS_DIR", str(tmp_path / "tools"))
    assert step10.expansion_hunter_catalog(True) == root / "hg38" / "variant_catalog.json"
    assert step10.expansion_hunter_catalog(False) == root / "grch38" / "variant_catalog.nochr.json"
    assert step10.catalog_has_chr(root / "hg38" / "variant_catalog.json") is True
    assert step10.catalog_has_chr(root / "grch38" / "variant_catalog.json") is False
    multi = tmp_path / "multi.json"
    multi.write_text(json.dumps([{"ReferenceRegion": ["chrX:1-5", "chrX:9-12"]}]), encoding="utf-8")
    assert step10.catalog_has_chr(multi) is True
    for text in ("[]", "not json", json.dumps({"a": 1})):
        multi.write_text(text, encoding="utf-8")
        assert step10.catalog_has_chr(multi) is None


def test_expansion_hunter_refuses_a_catalog_named_the_other_way(step10, tmp_path: Path, monkeypatch) -> None:
    _catalogs(tmp_path / "tools", chr_region="4:100-130")  # an hg38 catalog that is not chr-named
    monkeypatch.setenv("WGS_TOOLS_DIR", str(tmp_path / "tools"))
    monkeypatch.setattr(step10, "find_tool", lambda name: f"/opt/{name}")
    monkeypatch.setattr(step10.subprocess, "run", lambda *a, **k: pytest.fail("ExpansionHunter must not run"))
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">1\nA\n", encoding="utf-8")
    res = step10.run_expansion_hunter(tmp_path / "s.bam", fasta, "F", tmp_path / "work", "s", 1, has_chr=True)
    assert res["status"] == "MISSING_CATALOG" and "without 'chr'" in res["error"]


# ------------------------------------------------------------------------------ caller cache key

FP_A = {"tool": "/opt/eh@aaaa", "catalog": "/opt/cat@1111"}
FP_B = {"tool": "/opt/eh@aaaa", "catalog": "/opt/cat@2222"}
FP_T1K = {"tool": "/opt/t1k@cccc"}


def _cache(tmp_path: Path) -> tuple[Path, Path]:
    work = tmp_path / "bam_callers"
    bam = tmp_path / "a.bam"
    bam.write_bytes(b"aaaa")
    return work, bam


def _fill(work: Path, *dirs: str) -> None:
    for d in dirs:
        (work / d).mkdir(parents=True, exist_ok=True)
        (work / d / "out.txt").write_text("cached", encoding="utf-8")


def test_a_changed_catalog_reruns_only_that_caller(step10, tmp_path: Path) -> None:
    work, bam = _cache(tmp_path)
    step10.reset_caller_cache_if_alignment_changed(work, bam, "t", {"expansion_hunter": FP_A, "t1k": FP_T1K})
    _fill(work, "expansion_hunter", "t1k")
    step10.reset_caller_cache_if_alignment_changed(work, bam, "t", {"expansion_hunter": FP_A, "t1k": FP_T1K})
    assert (work / "expansion_hunter").exists() and (work / "t1k").exists()  # nothing changed: all kept

    step10.reset_caller_cache_if_alignment_changed(work, bam, "t", {"expansion_hunter": FP_B, "t1k": FP_T1K})
    assert not (work / "expansion_hunter").exists() and (work / "t1k").exists()
    stamp = json.loads((work / "alignment.json").read_text(encoding="utf-8"))
    assert stamp["callers"] == {"expansion_hunter": FP_B, "t1k": FP_T1K}


def test_an_old_stamp_without_callers_reruns_rather_than_crashes(step10, tmp_path: Path) -> None:
    work, bam = _cache(tmp_path)
    _fill(work, "expansion_hunter", "cyrius")
    old = {"alignment_target": str(Path(bam).resolve()), "size": 4}
    (work / "alignment.json").write_text(json.dumps(old), encoding="utf-8")
    step10.reset_caller_cache_if_alignment_changed(work, bam, "t", {"expansion_hunter": FP_A, "cyrius": None})
    # ExpansionHunter is installed and was never recorded: re-run. Cyrius is not installed: its output stays.
    assert not (work / "expansion_hunter").exists() and (work / "cyrius").exists()
    stamp = json.loads((work / "alignment.json").read_text(encoding="utf-8"))
    assert stamp["alignment_target"] == old["alignment_target"] and stamp["callers"] == {"expansion_hunter": FP_A}


def test_an_uninstalled_tool_keeps_its_cache_and_fingerprint(step10, tmp_path: Path) -> None:
    work, bam = _cache(tmp_path)
    step10.reset_caller_cache_if_alignment_changed(work, bam, "t", {"t1k": FP_T1K})
    _fill(work, "t1k")
    step10.reset_caller_cache_if_alignment_changed(work, bam, "t", {"t1k": None})
    assert (work / "t1k").exists()
    step10.reset_caller_cache_if_alignment_changed(work, bam, "t", {"t1k": FP_T1K})
    assert (work / "t1k" / "out.txt").exists()  # back with the same tool: still reused


def test_unreadable_stamp_or_new_alignment_drops_everything(step10, tmp_path: Path) -> None:
    work, bam = _cache(tmp_path)
    _fill(work, "smn_caller")
    (work / "alignment.json").write_text("{truncated", encoding="utf-8")
    step10.reset_caller_cache_if_alignment_changed(work, bam, "t", {"smn": None})
    assert not (work / "smn_caller").exists() and (work / "alignment.json").exists()


def test_caller_fingerprints_follow_tool_and_catalog_content(step10, tmp_path: Path, monkeypatch) -> None:
    tools = tmp_path / "tools"
    root = _catalogs(tools)
    monkeypatch.setenv("WGS_TOOLS_DIR", str(tools))
    eh = tmp_path / "bin" / "ExpansionHunter"
    eh.parent.mkdir()
    eh.write_bytes(b"synthetic binary v1")
    monkeypatch.setattr(step10, "find_tool", lambda name: str(eh) if name == "ExpansionHunter" else None)

    first = step10.caller_fingerprints(has_chr=True)
    assert first["smn"] is None and first["cyrius"] is None and first["t1k"] is None
    assert first["expansion_hunter"]["catalog"].startswith(str((root / "hg38" / "variant_catalog.json").resolve()))
    assert step10.caller_fingerprints(has_chr=True) == first  # same content, same key

    (root / "hg38" / "variant_catalog.json").write_text("[]", encoding="utf-8")
    second = step10.caller_fingerprints(has_chr=True)
    assert second["expansion_hunter"]["catalog"] != first["expansion_hunter"]["catalog"]
    eh.write_bytes(b"synthetic binary v2")
    assert step10.caller_fingerprints(has_chr=True)["expansion_hunter"]["tool"] != second["expansion_hunter"]["tool"]
    assert step10.caller_fingerprints(has_chr=False)["expansion_hunter"]["catalog"].startswith(
        str((root / "grch38" / "variant_catalog.nochr.json").resolve()))


# ------------------------------------------------------------------------------ partial T1K temporary BAMs


def _fake_cram(monkeypatch, tmp_path: Path) -> Path:
    coord = tmp_path / "coord.fa"
    coord.write_text(">GENE1*01 6 1000 2000\n", encoding="utf-8")

    class _Af(SimpleNamespace):
        def __enter__(self):
            return self

        def __exit__(self, *exc):
            return False

    monkeypatch.setattr(alignment, "open_alignment", lambda path, reference=None: _Af(references=["6"], lengths=[100_000]))
    return coord


@pytest.mark.parametrize("fail_at, error", [("cat", None), ("index", None), ("cat", KeyboardInterrupt)])
def test_t1k_extract_leaves_no_partial_bams(tmp_path: Path, monkeypatch, fail_at: str, error) -> None:
    coord = _fake_cram(monkeypatch, tmp_path)

    def fake_run(cmd, **_kw):
        if "-o" in cmd:
            Path(cmd[cmd.index("-o") + 1]).write_bytes(b"partial")
        if cmd[1] == "index":
            Path(cmd[-1] + ".bai").write_bytes(b"partial")
        if cmd[1] == fail_at:
            if error:
                raise error()
            return SimpleNamespace(returncode=1, stderr="synthetic failure")
        return SimpleNamespace(returncode=0, stderr="")

    monkeypatch.setattr(alignment.subprocess, "run", fake_run)
    out = tmp_path / "t1k"
    with pytest.raises(error or RuntimeError):
        alignment.t1k_input_bam(tmp_path / "s.cram", coord, out, samtools="fake-samtools")
    assert sorted(p.name for p in out.iterdir()) == ["t1k_input_regions.bed"]


def test_t1k_extract_oserror_is_reported_not_raised(step10, tmp_path: Path, monkeypatch) -> None:
    idx = tmp_path / "tools" / "t1k_hlaidx"
    idx.mkdir(parents=True)
    for name in ("hlaidx_dna_seq.fa", "hlaidx_dna_coord.nochr.fa"):
        (idx / name).write_text(">x\nA\n", encoding="utf-8")
    monkeypatch.setenv("WGS_TOOLS_DIR", str(tmp_path / "tools"))
    monkeypatch.setattr(step10, "find_tool", lambda name: f"/opt/{name}")

    def broken_extract(*_a, **_k):
        raise OSError("synthetic unreadable CRAM")

    monkeypatch.setattr(step10, "t1k_input_bam", broken_extract)
    monkeypatch.setattr(step10.subprocess, "run", lambda *a, **k: subprocess.CompletedProcess(a, 0, "", ""))
    res = step10.run_t1k_hla(tmp_path / "s.cram", tmp_path / "work", "s", 1, has_chr=False)
    assert res == {"status": "ERROR", "error": "synthetic unreadable CRAM"}
