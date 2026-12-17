"""Unit tests for Step 10 (scripts/10_bam_blind_spots.py): caller wrappers, output parsers, read-level checks
and report rendering. Synthetic data only; subprocess calls are mocked, so no external tool runs."""

from __future__ import annotations

import importlib.util
import json
import os
import subprocess
import sys
from pathlib import Path
from typing import Any

import pysam
import pytest

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from lib.pgx import interpret_cyp2d6_cyrius  # noqa: E402


def _load_script_module(filename: str, mod_name: str):
    spec = importlib.util.spec_from_file_location(mod_name, SCRIPT_DIR / filename)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture()
def step10():
    return _load_script_module("10_bam_blind_spots.py", "step10_audit_mod")


def _done(cmd: list[str], rc: int = 0, stdout: str = "", stderr: str = "") -> subprocess.CompletedProcess:
    return subprocess.CompletedProcess(cmd, rc, stdout, stderr)


def _arg(cmd: list[str], flag: str) -> str:
    return cmd[cmd.index(flag) + 1]


# ------------------------------------------------------------------------------- synthetic alignments


def _write_bam(path: Path, contigs: list[tuple[str, int]], reads: list[dict[str, Any]]) -> Path:
    """Sorted, indexed BAM from read dicts: name, start (0-based), seq, optional cigar/mapq/flag/contig."""
    header = pysam.AlignmentHeader.from_dict({
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": n, "LN": ln} for n, ln in contigs],
    })
    unsorted = path.with_name(path.stem + ".unsorted.bam")
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out:
        for r in reads:
            a = pysam.AlignedSegment(header)
            a.query_name = r["name"]
            a.query_sequence = r["seq"]
            a.flag = r.get("flag", 0)
            a.reference_id = r.get("contig", 0)
            a.reference_start = r["start"]
            a.mapping_quality = r.get("mapq", 60)
            a.cigarstring = r.get("cigar", f"{len(r['seq'])}M")
            a.query_qualities = pysam.qualitystring_to_array("I" * len(r["seq"]))
            out.write(a)
    pysam.sort("-o", str(path), str(unsorted))
    pysam.index(str(path))
    unsorted.unlink()
    return path


def _tiled_reads(start: int, end: int, step: int = 10, length: int = 100, gap: tuple[int, int] | None = None) -> list[dict]:
    """Reads tiled every `step` bp over [start, end), none starting inside `gap`: about length/step depth."""
    reads = []
    for i, pos in enumerate(range(start, end - length, step)):
        if gap and gap[0] - length < pos < gap[1]:
            continue
        reads.append({"name": f"r{i}", "start": pos, "seq": "A" * length})
    return reads


# ------------------------------------------------------------------------- repeat-size classification


def test_repeat_thresholds_have_no_gaps(step10) -> None:
    """Every locus's bands meet: intermediate ends one below pathogenic (FMR1: premutation ends one below full)."""
    for locus, t in step10.REPEAT_THRESHOLDS.items():
        assert t["normal_max"] <= t["intermediate_max"], locus
        top = t["premutation_max"] if locus == "FMR1" else t["intermediate_max"]
        assert top + 1 == t["pathogenic_min"], locus
        assert t["condition"] and t["moi"], locus
    assert set(step10.PRIORITY_REPEAT_LOCI) <= set(step10.REPEAT_THRESHOLDS)


def test_classify_repeat_size_boundaries_and_no_calls(step10) -> None:
    classify = step10.classify_repeat_size
    for gt in ("", ".", "./.", "./", "x/y"):
        assert classify("HTT", gt) == ("NO_CALL", None)
    # HTT: normal <= 26, intermediate 27-35, pathogenic >= 36
    assert classify("HTT", "17/26") == ("NORMAL", 26)
    assert classify("HTT", "17/27") == ("INTERMEDIATE", 27)
    assert classify("HTT", "17/35") == ("INTERMEDIATE", 35)
    assert classify("HTT", "17/36") == ("EXPANDED_PATHOGENIC_RANGE", 36)
    # Single-allele (hemizygous) call and a half-missing call use the allele that is there
    assert classify("AR", "38") == ("EXPANDED_PATHOGENIC_RANGE", 38)
    assert classify("HTT", "17/.") == ("NORMAL", 17)
    assert classify("HTT", " 17 / 40 ") == ("EXPANDED_PATHOGENIC_RANGE", 40)
    # FMR1 band edges
    assert classify("FMR1", "44") == ("NORMAL", 44)
    assert classify("FMR1", "45") == ("INTERMEDIATE_GRAY_ZONE", 45)
    assert classify("FMR1", "54") == ("INTERMEDIATE_GRAY_ZONE", 54)
    assert classify("FMR1", "55") == ("PREMUTATION", 55)
    assert classify("FMR1", "200") == ("PREMUTATION", 200)
    assert classify("FMR1", "201") == ("FULL_MUTATION", 201)
    # A locus with no curated threshold is reported without a class
    assert classify("NOT_A_LOCUS", "12/80") == ("ASSESSED", 80)


def test_classify_sv_bam_support_edges(step10) -> None:
    c = step10.classify_sv_bam_support
    assert c("del", 0.15, 60.0, 0, 0) == "DEPTH_SUPPORTS_HOM_DEL"
    assert c("LOSS", 0.16, 60.0, 0, 0) == "DEPTH_SUPPORTS_HET_DEL"
    assert c("DEL", 0.72, 60.0, 0, 0) == "DEPTH_SUPPORTS_HET_DEL"
    assert c("DEL", 0.73, 19.9, 0, 0) == "LOW_MAPQ_COMPLEX_REGION"
    assert c("DEL", 0.73, 20.0, 0, 0) == "NO_DEPTH_DROP_LIKELY_ARTIFACT_OR_REPEAT"
    assert c("gain", 1.30, 60.0, 0, 0) == "DEPTH_SUPPORTS_DUP_GAIN"
    assert c("DUP", 1.29, 10.0, 0, 0) == "LOW_MAPQ_COMPLEX_REGION"
    assert c("BND", 1.0, 60.0, 5, 0) == "BREAKPOINT_READ_SUPPORT"
    assert c("BND", 1.0, 60.0, 0, 10) == "BREAKPOINT_READ_SUPPORT"
    assert c("BND", 1.0, 60.0, 4, 9) == "WEAK_BREAKPOINT_SUPPORT"
    assert c("INV", 0.0, 60.0, 99, 99) == "INSPECTED"


def test_bam_contig_matches_alignment_naming(step10) -> None:
    assert step10.bam_contig("1", True) == "chr1"
    assert step10.bam_contig("chr1", True) == "chr1"
    assert step10.bam_contig("chrX", False) == "X"
    assert step10.bam_contig("X", False) == "X"


# ------------------------------------------------------------------------------------- tool lookup


def test_find_tool_falls_back_to_local_bin(step10, tmp_path: Path, monkeypatch) -> None:
    monkeypatch.setattr(step10.shutil, "which", lambda name: None)
    monkeypatch.setattr(step10, "DEFAULT_BIN_DIR", tmp_path)
    assert step10.find_tool("fake-caller") is None
    tool = tmp_path / "fake-caller"
    tool.write_text("#!/bin/sh\n", encoding="utf-8")
    tool.chmod(0o644)
    if not os.access(tool, os.X_OK):  # some filesystems mark every file executable
        assert step10.find_tool("fake-caller") is None
    tool.chmod(0o755)
    assert step10.find_tool("fake-caller") == str(tool)
    monkeypatch.setattr(step10.shutil, "which", lambda name: "/usr/bin/" + name)
    assert step10.find_tool("fake-caller") == "/usr/bin/fake-caller"


# --------------------------------------------------------------------------------- ExpansionHunter


def _eh_json(loci: dict[str, dict[str, Any]], sex: str = "Male") -> dict[str, Any]:
    return {"SampleParameters": {"SampleId": "synthetic", "Sex": sex}, "LocusResults": loci}


def _eh_locus(locus: str, gt: str | None, coverage: float = 31.27, unit: str = "CAG", extra: dict | None = None) -> dict:
    variant: dict[str, Any] = {"RepeatUnit": unit, "ReferenceRegion": "1:1000-1030", "VariantId": locus}
    if gt is not None:
        variant["Genotype"] = gt
        variant["GenotypeConfidenceInterval"] = gt.replace("/", "-") + "-x"
    variants = {locus: variant, **(extra or {})}
    return {"LocusId": locus, "Coverage": coverage, "Variants": variants}


@pytest.fixture()
def eh_setup(step10, tmp_path: Path, monkeypatch):
    tools = tmp_path / "tools"
    cat_dir = tools / "ExpansionHunter-v5.0.0-linux_x86_64" / "variant_catalog" / "grch38"
    cat_dir.mkdir(parents=True)
    (cat_dir / "variant_catalog.json").write_text("[]", encoding="utf-8")
    (cat_dir / "variant_catalog.nochr.json").write_text("[]", encoding="utf-8")
    (cat_dir.parent / "hg38").mkdir()
    (cat_dir.parent / "hg38" / "variant_catalog.json").write_text("[]", encoding="utf-8")
    monkeypatch.setenv("WGS_TOOLS_DIR", str(tools))
    monkeypatch.setattr(step10, "find_tool", lambda name: f"/opt/{name}")
    bam = tmp_path / "s.bam"
    bam.write_bytes(b"")
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">1\nA\n", encoding="utf-8")
    return bam, fasta, tmp_path / "work"


def test_expansion_hunter_parses_loci_and_flags(step10, eh_setup, monkeypatch) -> None:
    bam, fasta, work = eh_setup
    raw = _eh_json({
        "HTT": _eh_locus("HTT", "17/42", extra={"HTT_CCG": {"Genotype": "7/10", "RepeatUnit": "CCG"}}),
        "FMR1": _eh_locus("FMR1", "30", unit="CGG"),
        "ZZZ_UNCURATED": _eh_locus("ZZZ_UNCURATED", "5/90"),
        "DMPK": _eh_locus("DMPK", None, coverage=0),
        "OTHER_ID": {"Coverage": 12.0, "Variants": {"OTHER_ID_v1": {"Genotype": "3/4", "RepeatUnit": "GAA"}}},
    })
    calls: list[list[str]] = []

    def fake_run(cmd, **kw):
        calls.append(cmd)
        Path(_arg(cmd, "--output-prefix") + ".json").write_text(json.dumps(raw), encoding="utf-8")
        return _done(cmd)

    monkeypatch.setattr(step10.subprocess, "run", fake_run)
    res = step10.run_expansion_hunter(bam, fasta, "M", work, "s", 2, has_chr=False)

    assert res["status"] == "OK" and len(calls) == 1
    cmd = calls[0]
    assert _arg(cmd, "--variant-catalog").endswith("variant_catalog.nochr.json")
    assert _arg(cmd, "--sex") == "male" and _arg(cmd, "--threads") == "2"
    by = {r["locus"]: r for r in res["loci"]}
    assert res["n_loci"] == 5 and [r["locus"] for r in res["loci"]] == sorted(by)
    assert by["HTT"]["genotype"] == "17/42" and by["HTT"]["repeat_unit"] == "CAG"  # primary variant, not HTT_CCG
    assert by["HTT"]["classification"] == "EXPANDED_PATHOGENIC_RANGE" and by["HTT"]["coverage"] == 31.3
    assert by["HTT"]["condition"] == step10.REPEAT_THRESHOLDS["HTT"]["condition"]
    assert by["FMR1"]["classification"] == "NORMAL" and res["fmr1"] is by["FMR1"]
    assert by["ZZZ_UNCURATED"]["classification"] == "ASSESSED" and by["ZZZ_UNCURATED"]["normal_max"] is None
    assert by["DMPK"]["genotype"] == "./." and by["DMPK"]["classification"] == "NO_CALL"
    assert by["OTHER_ID"]["genotype"] == "3/4"  # no variant keyed by the locus: first one
    assert {r["locus"] for r in res["flagged"]} == {"HTT"} and res["n_flagged"] == 1
    assert {r["locus"] for r in res["no_call"]} == {"DMPK"} and res["n_no_call"] == 1
    assert res["sex_used"] == "Male"

    # A second run with the same sex reuses the output and does not call the tool again
    again = step10.run_expansion_hunter(bam, fasta, "M", work, "s", 2, has_chr=False)
    assert again["n_loci"] == 5 and len(calls) == 1


def test_pabpn1_thresholds_are_in_expansion_hunter_gcg_units(step10) -> None:
    """EH counts the pure GCG run (reference 6 = (GCN)10); the GCN cutoffs map down by 4 (GCN 11 = GCG 7)."""
    t = step10.REPEAT_THRESHOLDS["PABPN1"]
    assert (t["normal_max"], t["intermediate_max"], t["pathogenic_min"]) == (6, 6, 7)
    assert "GCG units" in t["condition"] and "GCA interruptions not counted" in t["condition"]
    classify = step10.classify_repeat_size
    assert classify("PABPN1", "6/6") == ("NORMAL", 6)
    assert classify("PABPN1", "6/7") == ("EXPANDED_PATHOGENIC_RANGE", 7)
    # Alleles the old GCN-scale cutoffs (normal up to 10) let through as normal
    for gt in ("6/9", "6/10", "10/10"):
        assert classify("PABPN1", gt)[0] == "EXPANDED_PATHOGENIC_RANGE", gt


def test_expansion_hunter_pabpn1_rows_at_gcg_6_and_7(step10, eh_setup, monkeypatch) -> None:
    bam, fasta, work = eh_setup
    payloads = {
        "6_6": _eh_json({"PABPN1": _eh_locus("PABPN1", "6/6", unit="GCG")}, sex="Female"),
        "6_7": _eh_json({"PABPN1": _eh_locus("PABPN1", "6/7", unit="GCG")}, sex="Female"),
    }

    def fake_run(cmd, **kw):
        prefix = _arg(cmd, "--output-prefix")
        raw = payloads[Path(prefix).parent.parent.name]  # work/<key>/expansion_hunter/s
        Path(prefix + ".json").write_text(json.dumps(raw), encoding="utf-8")
        return _done(cmd)

    monkeypatch.setattr(step10.subprocess, "run", fake_run)
    results = {}
    for key in ("6_6", "6_7"):  # reference-length pair, then one allele a single GCG longer
        results[key.replace("_", "/")] = step10.run_expansion_hunter(bam, fasta, "F", work / key, "s", 1, has_chr=False)

    normal = results["6/6"]["loci"][0]
    assert normal["classification"] == "NORMAL" and normal["max_repeat"] == 6 and results["6/6"]["n_flagged"] == 0
    expanded = results["6/7"]["loci"][0]
    assert expanded["classification"] == "EXPANDED_PATHOGENIC_RANGE" and expanded["max_repeat"] == 7
    assert expanded["normal_max"] == 6 and expanded["pathogenic_min"] == 7
    assert "GCG units" in expanded["condition"]
    assert [r["locus"] for r in results["6/7"]["flagged"]] == ["PABPN1"]


def test_expansion_hunter_chr_catalog_and_female(step10, eh_setup, monkeypatch) -> None:
    bam, fasta, work = eh_setup
    seen: list[list[str]] = []

    def fake_run(cmd, **kw):
        seen.append(cmd)
        Path(_arg(cmd, "--output-prefix") + ".json").write_text(json.dumps(_eh_json({}, "Female")), encoding="utf-8")
        return _done(cmd)

    monkeypatch.setattr(step10.subprocess, "run", fake_run)
    res = step10.run_expansion_hunter(bam, fasta, "F", work, "s", 1, has_chr=True)
    assert _arg(seen[0], "--variant-catalog").endswith("hg38/variant_catalog.json")  # the chr-named catalog
    assert _arg(seen[0], "--sex") == "female"
    assert res["status"] == "OK" and res["n_loci"] == 0 and res["fmr1"] is None


def test_expansion_hunter_unknown_sex_passes_no_sex_flag(step10, eh_setup, monkeypatch) -> None:
    bam, fasta, work = eh_setup
    seen: list[list[str]] = []

    def fake_run(cmd, **kw):
        seen.append(cmd)
        Path(_arg(cmd, "--output-prefix") + ".json").write_text(json.dumps(_eh_json({})), encoding="utf-8")
        return _done(cmd)

    monkeypatch.setattr(step10.subprocess, "run", fake_run)
    step10.run_expansion_hunter(bam, fasta, "", work, "s", 1, has_chr=True)
    assert "--sex" not in seen[0]


def test_expansion_hunter_setup_problems(step10, eh_setup, tmp_path: Path, monkeypatch) -> None:
    bam, fasta, work = eh_setup
    monkeypatch.setattr(step10.subprocess, "run", lambda *a, **k: pytest.fail("tool must not run"))
    assert step10.run_expansion_hunter(bam, tmp_path / "missing.fa", "M", work, "s", 1, False)["status"] == "MISSING_REFERENCE"
    monkeypatch.setenv("WGS_TOOLS_DIR", str(tmp_path / "empty"))
    assert step10.run_expansion_hunter(bam, fasta, "M", work, "s", 1, False)["status"] == "MISSING_CATALOG"
    monkeypatch.setattr(step10, "find_tool", lambda name: None)
    assert step10.run_expansion_hunter(bam, fasta, "M", work, "s", 1, False)["status"] == "TOOL_NOT_FOUND"


def test_expansion_hunter_rejects_unreadable_cram(step10, eh_setup, tmp_path: Path, monkeypatch) -> None:
    _, fasta, work = eh_setup
    cram = tmp_path / "s.cram"
    cram.write_bytes(b"not a cram")
    monkeypatch.setattr(step10.subprocess, "run", lambda *a, **k: pytest.fail("tool must not run"))
    res = step10.run_expansion_hunter(cram, fasta, "M", work, "s", 1, False)
    assert res["status"] == "UNSUPPORTED_CRAM" and "CRAM header" in res["error"]


def test_expansion_hunter_failure_keeps_stderr_tail(step10, eh_setup, monkeypatch) -> None:
    bam, fasta, work = eh_setup
    monkeypatch.setattr(step10.subprocess, "run", lambda cmd, **k: _done(cmd, 1, "", "x" * 600 + "boom"))
    res = step10.run_expansion_hunter(bam, fasta, "M", work, "s", 1, False)
    assert res["status"] == "ERROR" and res["error"].endswith("boom") and len(res["error"]) == 500


def test_expansion_hunter_exit_zero_without_output_is_an_error(step10, eh_setup, monkeypatch) -> None:
    """Regression: a clean exit with no JSON used to crash Step 10 with FileNotFoundError."""
    bam, fasta, work = eh_setup
    monkeypatch.setattr(step10.subprocess, "run", lambda cmd, **k: _done(cmd))
    res = step10.run_expansion_hunter(bam, fasta, "M", work, "s", 1, False)
    assert res["status"] == "ERROR" and "s.json" in res["error"]


def test_expansion_hunter_no_call_not_counted_outside_normal(step10, eh_setup, monkeypatch) -> None:
    bam, fasta, work = eh_setup
    raw = _eh_json({"DMPK": _eh_locus("DMPK", None, coverage=0)})

    def fake_run(cmd, **kw):
        Path(_arg(cmd, "--output-prefix") + ".json").write_text(json.dumps(raw), encoding="utf-8")
        return _done(cmd)

    monkeypatch.setattr(step10.subprocess, "run", fake_run)
    assert step10.run_expansion_hunter(bam, fasta, "M", work, "s", 1, False)["n_flagged"] == 0


# ------------------------------------------------------------------------------ SMNCopyNumberCaller

SMN_HEADER = "Sample\tisSMA\tisCarrier\tSMN1_CN\tSMN2_CN\tSMN2delta7-8_CN\tTotal_CN_raw\tFull_length_CN_raw\tg.27134T>G_CN\tSMN1_CN_raw\n"


def _smn_tsv(path: Path, is_sma: str, is_carrier: str, smn1: str, smn2: str = "2", g27134: str = "0") -> Path:
    path.write_text(SMN_HEADER + f"synthetic\t{is_sma}\t{is_carrier}\t{smn1}\t{smn2}\t0\t4.0\t4.0\t{g27134}\t2.0\n",
                    encoding="utf-8")
    return path


def test_parse_smn_results_interpretation_buckets(step10, tmp_path: Path) -> None:
    j = tmp_path / "none.json"
    sma = step10.parse_smn_results(_smn_tsv(tmp_path / "a.tsv", "True", "False", "0"), j)
    assert sma["interpretation"].startswith("AFFECTED_RANGE")
    carrier = step10.parse_smn_results(_smn_tsv(tmp_path / "b.tsv", "False", "True", "1"), j)
    assert carrier["interpretation"].startswith("SMA_CARRIER (SMN1 CN=1")
    normal = step10.parse_smn_results(_smn_tsv(tmp_path / "c.tsv", "False", "False", "3", "1"), j)
    assert normal["interpretation"].startswith("NON_CARRIER_LOW_RISK (SMN1 CN=3, SMN2 CN=1")
    for smn1 in ("None", "6"):
        odd = step10.parse_smn_results(_smn_tsv(tmp_path / f"d{smn1}.tsv", "False", "False", smn1), j)
        assert odd["interpretation"].startswith("INDETERMINATE")
    assert normal["status"] == "OK" and normal["smn2_delta7_8_cn"] == "0" and normal["g27134tg"] == "CN=0"


def test_parse_smn_results_header_only_tsv_is_indeterminate(step10, tmp_path: Path) -> None:
    tsv = tmp_path / "s.tsv"
    tsv.write_text(SMN_HEADER, encoding="utf-8")
    res = step10.parse_smn_results(tsv, tmp_path / "missing.json")
    assert res["smn1_cn"] is None and res["interpretation"].startswith("INDETERMINATE")
    assert res["g27134tg"] == "Not reported"


def test_parse_smn_results_json_fallback_for_silent_carrier_snp(step10, tmp_path: Path) -> None:
    tsv = tmp_path / "s.tsv"
    tsv.write_text("Sample\tisSMA\tisCarrier\tSMN1_CN\tSMN2_CN\nsynthetic\tFalse\tFalse\t2\t2\n", encoding="utf-8")
    js = tmp_path / "s.json"
    js.write_text(json.dumps({"synthetic": {"g27134TG_CN": 0, "g27134TG_REF_count": [21, 19], "g27134TG_ALT_count": [0, 1]}}),
                  encoding="utf-8")
    assert step10.parse_smn_results(tsv, js)["g27134tg"] == "CN=0 (REF=21, ALT=0)"
    # Top-level (not keyed by sample) JSON, and counts missing
    js.write_text(json.dumps({"SMN1_CN": 2, "g27134TG_CN": 1}), encoding="utf-8")
    assert step10.parse_smn_results(tsv, js)["g27134tg"] == "CN=1"


def test_smn_interpretation_reads_silent_carrier_snp(step10, tmp_path: Path) -> None:
    res = step10.parse_smn_results(_smn_tsv(tmp_path / "s.tsv", "False", "False", "2", g27134="1"), tmp_path / "x.json")
    assert "SNP negative" not in res["interpretation"]


def test_smn_silent_carrier_wording_by_copy_number(step10, tmp_path: Path) -> None:
    def interp(smn1: str, snp: str) -> str:
        tsv = _smn_tsv(tmp_path / "w.tsv", "False", "False", smn1, g27134=snp)
        return step10.parse_smn_results(tsv, tmp_path / "x.json")["interpretation"]

    assert "possible 2+0 silent carrier, confirm clinically" in interp("2", "1")
    assert "silent 2+0 SNP negative" in interp("2", "0")
    assert "SNP not reported" in interp("2", "None")  # not read, so never "negative"
    assert interp("3", "1").startswith("NON_CARRIER_LOW_RISK") and "negative" not in interp("3", "1")


def test_run_smn_caller_runs_tool_and_parses(step10, tmp_path: Path, monkeypatch) -> None:
    monkeypatch.setattr(step10, "find_tool", lambda name: "/opt/smn_caller.py")
    calls: list[list[str]] = []

    def fake_run(cmd, **kw):
        calls.append(cmd)
        out = Path(_arg(cmd, "--outDir"))
        _smn_tsv(out / f"{_arg(cmd, '--prefix')}.tsv", "False", "True", "1")
        return _done(cmd)

    monkeypatch.setattr(step10.subprocess, "run", fake_run)
    bam = tmp_path / "s.bam"
    bam.write_bytes(b"")
    res = step10.run_smn_caller(bam, tmp_path / "work", "s", 3, tmp_path / "ref.fa")
    assert res["status"] == "OK" and res["interpretation"].startswith("SMA_CARRIER")
    assert _arg(calls[0], "--genome") == "38" and "--reference" not in calls[0]
    assert (tmp_path / "work" / "smn_caller" / "manifest.txt").read_text(encoding="utf-8").strip() == str(bam.resolve())
    step10.run_smn_caller(bam, tmp_path / "work", "s", 3)
    assert len(calls) == 1  # reused


def test_run_smn_caller_cram_reference_and_errors(step10, tmp_path: Path, monkeypatch) -> None:
    monkeypatch.setattr(step10, "find_tool", lambda name: None)
    assert step10.run_smn_caller(tmp_path / "s.bam", tmp_path / "w", "s", 1)["status"] == "TOOL_NOT_FOUND"

    monkeypatch.setattr(step10, "find_tool", lambda name: "/opt/smn_caller.py")
    calls: list[list[str]] = []
    monkeypatch.setattr(step10.subprocess, "run", lambda cmd, **k: (calls.append(cmd), _done(cmd, 0, "no tsv"))[1])
    cram = tmp_path / "s.cram"
    cram.write_bytes(b"")
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">1\nA\n", encoding="utf-8")
    res = step10.run_smn_caller(cram, tmp_path / "w", "s", 1, fasta)
    assert res["status"] == "ERROR" and res["error"] == "no tsv"  # exit 0 but no TSV
    assert _arg(calls[0], "--reference") == str(fasta.resolve())


# ------------------------------------------------------------------------------------------- Cyrius


def test_run_cyrius_reuses_output_and_reads_json(step10, tmp_path: Path, monkeypatch) -> None:
    monkeypatch.setattr(step10, "find_tool", lambda name: "/opt/star_caller.py")
    monkeypatch.setattr(step10.subprocess, "run", lambda *a, **k: pytest.fail("tool must not run"))
    cyp = tmp_path / "work" / "cyrius"
    cyp.mkdir(parents=True)
    (cyp / "s.tsv").write_text("Sample\tGenotype\tFilter\nsynthetic\t*1/*2\tPASS\n", encoding="utf-8")
    (cyp / "s.json").write_text(json.dumps({"synthetic": {
        "Genotype": "*1/*2", "Filter": "PASS", "CNV_group": "star5", "Total_CN": 4, "Total_CN_raw": 3.98,
        "Spacer_CN": 2, "Exon9_CN": 2}}), encoding="utf-8")
    res = step10.run_cyrius(tmp_path / "s.bam", tmp_path / "work", "s", 1)
    expected = interpret_cyp2d6_cyrius("*1/*2", "PASS")
    assert res["status"] == "OK" and res["genotype"] == "*1/*2" and res["filter"] == "PASS"
    assert (res["cnv_group"], res["total_cn"], res["total_cn_raw"], res["spacer_cn"], res["exon9_cn"]) == ("star5", 4, 3.98, 2, 2)
    assert res["cpic_phenotype"] == expected["phenotype"] and res["cpic_tier"] == expected["tier"]
    assert res["cpic_activity_score"] == expected.get("activity_score")


def test_run_cyrius_json_fallback_and_no_call(step10, tmp_path: Path, monkeypatch) -> None:
    monkeypatch.setattr(step10, "find_tool", lambda name: "/opt/star_caller.py")

    def fake_run(cmd, **kw):
        out = Path(_arg(cmd, "--outDir"))
        (out / "s.tsv").write_text("Sample\nsynthetic\n", encoding="utf-8")  # no Genotype column
        (out / "s.json").write_text(json.dumps({"Genotype": "None", "Filter": "Not_assigned_to_haplotypes"}),
                                    encoding="utf-8")
        return _done(cmd)

    monkeypatch.setattr(step10.subprocess, "run", fake_run)
    res = step10.run_cyrius(tmp_path / "s.bam", tmp_path / "work", "s", 1)
    assert res["genotype"] == "None" and res["filter"] == "Not_assigned_to_haplotypes"
    assert res["cpic_tier"] == interpret_cyp2d6_cyrius("None", "Not_assigned_to_haplotypes")["tier"]
    assert res["cnv_group"] is None


def test_run_cyrius_tool_problems(step10, tmp_path: Path, monkeypatch) -> None:
    monkeypatch.setattr(step10, "find_tool", lambda name: None)
    assert step10.run_cyrius(tmp_path / "s.bam", tmp_path / "w", "s", 1)["status"] == "TOOL_NOT_FOUND"
    monkeypatch.setattr(step10, "find_tool", lambda name: "/opt/star_caller.py")
    monkeypatch.setattr(step10.subprocess, "run", lambda cmd, **k: _done(cmd, 2))
    res = step10.run_cyrius(tmp_path / "s.bam", tmp_path / "w", "s", 1)
    assert res == {"status": "ERROR", "error": "exit 2"}


# ---------------------------------------------------------------------------------------------- T1K


def test_parse_t1k_genotype_skips_junk_lines(step10, tmp_path: Path) -> None:
    tsv = tmp_path / "g.tsv"
    tsv.write_text(
        "# comment\n\n"
        "HLA-A\t2\tHLA-A*01:01\t10\tNA\tHLA-A*02:01\t9\t30\t.\n"  # non-numeric quality: dropped
        "HLA-B\t0\t.\t0\t0\t.\t0\t0\t.\n"
        "HLA-C\t1\tHLA-C*01:02\n",  # truncated: skipped
        encoding="utf-8",
    )
    parsed = step10.parse_t1k_genotype(tsv)
    assert parsed["genotypes"] == {"HLA-A": ["HLA-A*02:01"], "HLA-B": []}
    rows = {r["gene"]: r for r in parsed["rows"]}
    assert rows["HLA-B"]["called"] == "no confident call" and rows["HLA-A"]["called"] == "HLA-A*02:01"
    assert set(rows) == {"HLA-A", "HLA-B"}


def _t1k_index(tools: Path) -> None:
    idx = tools / "t1k_hlaidx"
    idx.mkdir(parents=True)
    for name in ("hlaidx_dna_seq.fa", "hlaidx_dna_coord.fa", "hlaidx_dna_coord.nochr.fa"):
        (idx / name).write_text(">x\nA\n", encoding="utf-8")


def test_run_t1k_hla_runs_and_parses(step10, tmp_path: Path, monkeypatch) -> None:
    tools = tmp_path / "tools"
    _t1k_index(tools)
    monkeypatch.setenv("WGS_TOOLS_DIR", str(tools))
    monkeypatch.setattr(step10, "find_tool", lambda name: "/opt/run-t1k")
    calls: list[list[str]] = []

    def fake_run(cmd, **kw):
        calls.append(cmd)
        out = Path(_arg(cmd, "--od")) / f"{_arg(cmd, '-o')}_genotype.tsv"
        out.write_text("HLA-A\t2\tHLA-A*01:01\t10\t20\tHLA-A*03:01\t9\t15\t.\n", encoding="utf-8")
        return _done(cmd)

    monkeypatch.setattr(step10.subprocess, "run", fake_run)
    bam = tmp_path / "s.bam"
    bam.write_bytes(b"")
    res = step10.run_t1k_hla(bam, tmp_path / "work", "s", 2, has_chr=False)
    assert res["status"] == "OK" and res["genotypes"]["HLA-A"] == ["HLA-A*01:01", "HLA-A*03:01"]
    assert _arg(calls[0], "-c").endswith("hlaidx_dna_coord.nochr.fa")
    assert _arg(calls[0], "-b") == str(bam.resolve()) and _arg(calls[0], "--preset") == "hla-wgs"
    step10.run_t1k_hla(bam, tmp_path / "work", "s", 2, has_chr=False)
    assert len(calls) == 1  # reused


def test_run_t1k_hla_setup_problems(step10, tmp_path: Path, monkeypatch) -> None:
    monkeypatch.setattr(step10, "find_tool", lambda name: None)
    assert step10.run_t1k_hla(tmp_path / "s.bam", tmp_path / "w", "s", 1, True)["status"] == "TOOL_NOT_FOUND"
    monkeypatch.setattr(step10, "find_tool", lambda name: "/opt/run-t1k")
    monkeypatch.setenv("WGS_TOOLS_DIR", str(tmp_path / "no_tools"))
    assert step10.run_t1k_hla(tmp_path / "s.bam", tmp_path / "w", "s", 1, True)["status"] == "MISSING_INDEX"

    tools = tmp_path / "tools"
    _t1k_index(tools)
    monkeypatch.setenv("WGS_TOOLS_DIR", str(tools))
    monkeypatch.setattr(step10.subprocess, "run", lambda cmd, **k: _done(cmd, 0))
    assert step10.run_t1k_hla(tmp_path / "s.bam", tmp_path / "w", "s", 1, True)["status"] == "ERROR"

    def no_extract(*a, **k):
        raise RuntimeError("samtools missing")

    monkeypatch.setattr(step10, "t1k_input_bam", no_extract)
    res = step10.run_t1k_hla(tmp_path / "s.cram", tmp_path / "w2", "s", 1, True)
    assert res == {"status": "ERROR", "error": "samtools missing"}


# ---------------------------------------------------------------------- read-level SV verification

SV_HEADER = "source\tchrom\tstart\tend\tlength_bp\tsvtype\tgt_or_cn\tcds_genes\n"


def _deletion_bam(tmp_path: Path, contig: str = "chr1") -> Path:
    return _write_bam(tmp_path / "sv.bam", [(contig, 100_000)], _tiled_reads(20_000, 80_000, gap=(40_000, 50_000)))


def test_verify_exonic_svs_confirms_depth_drop(step10, tmp_path: Path) -> None:
    bam = _deletion_bam(tmp_path)
    sv = tmp_path / "sv.tsv"
    sv.write_text(SV_HEADER
                  + "cnv\tchr1\t40000\t50000\t10000\tDEL\t0/1\tGENEA\n"  # TSV already chr-prefixed
                  + "cnv\t1\t60000\t62000\t2000\tDEL\t0/1\tGENEB\n"      # bare contig name
                  + "cnv\t7\t100\t200\t100\tDEL\t0/1\tGENEC\n",          # contig not in the alignment
                  encoding="utf-8")
    rows = step10.verify_exonic_svs_in_bam(bam, sv, has_chr=True)
    assert [r["cds_genes"] for r in rows] == ["GENEA", "GENEB", "GENEC"]
    gap, flat, missing = rows
    assert missing["bam_verdict"] == "CONTIG_NOT_IN_ALIGNMENT" and missing["depth_ratio"] is None
    assert gap["chrom"] == "chr1" and gap["bam_verdict"] == "DEPTH_SUPPORTS_HOM_DEL"
    assert gap["depth_ratio"] < 0.15 and 9.0 <= gap["flank_dp"] <= 11.0 and gap["mapq_inside"] == 0.0
    assert flat["mapq_inside"] == 60.0 and flat["start"] == 60000 and flat["length_bp"] == 2000
    assert flat["bam_verdict"] == "NO_DEPTH_DROP_LIKELY_ARTIFACT_OR_REPEAT" and 0.9 <= flat["depth_ratio"] <= 1.1


def test_verify_exonic_svs_samples_large_spans_and_nochr(step10, tmp_path: Path) -> None:
    bam = _write_bam(tmp_path / "big.bam", [("1", 100_000)], _tiled_reads(0, 100_000))
    sv = tmp_path / "sv.tsv"
    sv.write_text(SV_HEADER + "sv\tchr1\t20000\t70000\t50000\tDUP\t0/1\tGENED\n", encoding="utf-8")
    (row,) = step10.verify_exonic_svs_in_bam(bam, sv, has_chr=False)
    assert row["chrom"] == "chr1" and row["bam_verdict"] == "NO_DEPTH_GAIN_LIKELY_ARTIFACT_OR_REPEAT"
    assert 9.0 <= row["inside_dp"] <= 11.0


def test_verify_exonic_svs_missing_or_empty_tsv(step10, tmp_path: Path) -> None:
    """Regression: Step 7 writes a bare newline when no call hits a coding exon; that crashed Step 10."""
    bam = tmp_path / "unused.bam"
    assert step10.verify_exonic_svs_in_bam(bam, tmp_path / "missing.tsv", True) == []
    bare = tmp_path / "bare.tsv"
    bare.write_text("\n", encoding="utf-8")
    assert step10.verify_exonic_svs_in_bam(bam, bare, True) == []
    header_only = tmp_path / "header.tsv"
    header_only.write_text(SV_HEADER, encoding="utf-8")
    assert step10.verify_exonic_svs_in_bam(bam, header_only, True) == []


def test_sv_without_flank_coverage_is_not_confirmed(step10, tmp_path: Path) -> None:
    bam = _write_bam(tmp_path / "empty.bam", [("1", 100_000)], [{"name": "far", "start": 99_000, "seq": "A" * 50}])
    sv = tmp_path / "sv.tsv"
    sv.write_text(SV_HEADER + "cnv\t1\t40000\t42000\t2000\tDEL\t0/1\tGENEA\n", encoding="utf-8")
    (row,) = step10.verify_exonic_svs_in_bam(bam, sv, has_chr=False)
    assert row["bam_verdict"] == "NO_FLANK_COVERAGE" and row["depth_ratio"] is None


def test_breakpoint_evidence_counts_clipped_and_discordant(step10, tmp_path: Path) -> None:
    reads = [
        {"name": "clip1", "start": 1000, "seq": "A" * 100, "cigar": "20S80M"},
        {"name": "clip2", "start": 920, "seq": "A" * 100, "cigar": "80M20S"},
        {"name": "shortclip", "start": 1010, "seq": "A" * 100, "cigar": "5S95M"},
        {"name": "disc", "start": 1200, "seq": "A" * 100, "flag": 0x1 | 0x40},
        {"name": "proper", "start": 1300, "seq": "A" * 100, "flag": 0x1 | 0x2 | 0x40},
        {"name": "dup", "start": 1000, "seq": "A" * 100, "cigar": "20S80M", "flag": 0x400},
    ]
    bam = _write_bam(tmp_path / "bp.bam", [("1", 10_000)], reads)
    with pysam.AlignmentFile(str(bam)) as af:
        assert step10._breakpoint_evidence(af, "1", 1000) == (2, 1)


# --------------------------------------------------------------------------------- read-backed phasing


def _phase_read(name: str, b1: str, b2: str, start: int = 950, mapq: int = 60) -> dict:
    seq = ["C"] * 100
    seq[999 - start], seq[1039 - start] = b1, b2
    return {"name": name, "start": start, "seq": "".join(seq), "mapq": mapq}


def _phase(step10, tmp_path: Path, reads: list[dict], pos2: int = 1040, ref2: str = "G", alt2: str = "T") -> dict:
    bam = _write_bam(tmp_path / f"ph{len(list(tmp_path.iterdir()))}.bam", [("1", 10_000)], reads)
    with pysam.AlignmentFile(str(bam)) as af:
        return step10.check_pair_phasing_in_bam(af, "1", 1000, "A", "C", pos2, ref2, alt2)


def test_pair_phasing_verdicts(step10, tmp_path: Path) -> None:
    cis = [_phase_read(f"c{i}", "C", "T") for i in range(2)] + [_phase_read("rr", "A", "G")]
    res = _phase(step10, tmp_path, cis)
    assert res["phase_verdict"] == "CIS" and res["cis_supporting"] == 3 and res["distance_bp"] == 40

    trans = [_phase_read("t1", "C", "G"), _phase_read("t2", "A", "T")]
    assert _phase(step10, tmp_path, trans)["phase_verdict"] == "TRANS"

    likely_cis = [_phase_read(f"c{i}", "C", "T") for i in range(4)] + [_phase_read("t", "C", "G")]
    assert _phase(step10, tmp_path, likely_cis)["phase_verdict"] == "LIKELY_CIS"
    likely_trans = [_phase_read(f"t{i}", "A", "T") for i in range(4)] + [_phase_read("c", "C", "T")]
    assert _phase(step10, tmp_path, likely_trans)["phase_verdict"] == "LIKELY_TRANS"
    mixed = [_phase_read("c", "C", "T"), _phase_read("t", "C", "G")]
    assert _phase(step10, tmp_path, mixed)["phase_verdict"] == "AMBIGUOUS"

    # Low-MAPQ reads and bases that are neither allele are ignored
    ignored = [_phase_read("lowmq", "C", "T", mapq=5), _phase_read("other", "G", "T")]
    res = _phase(step10, tmp_path, ignored)
    assert res["phase_verdict"] == "NO_SPANNING_READS" and res["shared_read_pairs"] == 0


def test_pair_phasing_far_apart_sites(step10, tmp_path: Path) -> None:
    reads = [_phase_read("a", "C", "T")]
    res = _phase(step10, tmp_path, reads, pos2=2000)
    assert res["phase_verdict"] == "UNPHASED_EXCEEDS_INSERT_SIZE" and res["distance_bp"] == 1000


def test_pair_phasing_does_not_misread_indel_anchor(step10, tmp_path: Path) -> None:
    # Reads carry the reference at the deletion (no deletion in the CIGAR) and ALT at the SNV: trans evidence.
    reads = []
    for i in range(3):
        seq = ["C"] * 100
        seq[999 - 950], seq[1000 - 950], seq[1039 - 950] = "A", "T", "T"
        reads.append({"name": f"r{i}", "start": 950, "seq": "".join(seq)})
    bam = _write_bam(tmp_path / "indel.bam", [("1", 10_000)], reads)
    with pysam.AlignmentFile(str(bam)) as af:
        res = step10.check_pair_phasing_in_bam(af, "1", 1000, "AT", "A", 1040, "G", "T")
    assert res["phase_verdict"] not in ("CIS", "LIKELY_CIS")


def test_check_candidate_phasing_builds_pairs(step10, tmp_path: Path) -> None:
    rep = tmp_path / "rep"
    rep.mkdir()
    assert step10.check_candidate_phasing(tmp_path / "none.bam", rep, True) == []

    (rep / "snp_indel_hom_hemi_comphet.tsv").write_text(
        "gene\tzygosity\tchrom\tpos\tref\talt\tvariant_id\trsid\n"
        "GENEA\tHET\tchr1\t1000\tA\tC\tv1\trs1\n"
        "GENEA\tHET\tchr1\t1040\tG\tT\tv2\trs2\n"
        "GENEB\tHET\tchr1\t5000\tA\tG\tv3\trs3\n"      # single het: no pair
        "GENEC\tHOM_ALT\tchr1\t6000\tA\tG\tv4\trs4\n",
        encoding="utf-8",
    )
    (rep / "targeted_markers.tsv").write_text(
        "category\tgene\trsid\tlocus\tstatus\tgt\n"
        "trait\tMTHFR\trs1801133\t1:3000 G>A\tCALLED\t0/1\n"
        "trait\tMTHFR\trs1801131\t1:3050 T>G\tCALLED\t1|0\n",
        encoding="utf-8",
    )
    reads = [_phase_read(f"c{i}", "C", "T") for i in range(3)]
    reads += [{"name": f"m{i}", "start": 2950, "seq": "C" * 49 + "A" + "C" * 49 + "G" + "C" * 50} for i in range(2)]
    bam = _write_bam(tmp_path / "chr.bam", [("chr1", 10_000)], reads)
    rows = step10.check_candidate_phasing(bam, rep, has_chr=True)
    assert [(r["category"], r["gene"]) for r in rows] == [("CLINICAL_COMPHET", "GENEA"), ("COMMON_TRAIT_DOUBLE_HET", "MTHFR")]
    assert rows[0]["phase_verdict"] == "CIS" and rows[0]["var1"] == "v1 (rs1)"
    assert rows[1]["phase_verdict"] == "CIS" and rows[1]["pos2"] == 3050 and rows[1]["chrom"] == "1"


def test_check_candidate_phasing_ignores_single_het_mthfr_and_empty_comphet(step10, tmp_path: Path) -> None:
    rep = tmp_path / "rep"
    rep.mkdir()
    (rep / "snp_indel_hom_hemi_comphet.tsv").write_text("\n", encoding="utf-8")
    (rep / "targeted_markers.tsv").write_text(
        "category\tgene\trsid\tlocus\tstatus\tgt\n"
        "trait\tMTHFR\trs1801133\t1:3000 G>A\tCALLED\t0/1\n"
        "trait\tMTHFR\trs1801131\t1:3050 T>G\tCALLED\t0/0\n",
        encoding="utf-8",
    )
    assert step10.check_candidate_phasing(tmp_path / "none.bam", rep, True) == []


_STEP4_COMPHET = (
    "gene\tzygosity\tchrom\tpos\tref\talt\tvariant_id\trsid\tpotential_comphet\n"
    "GENEA\tHET\tchr1\t1000\tA\tC\tv1\trs1\tTrue\n"
    "GENEA\tHET\tchr1\t1040\tG\tT\tv2\trs2\tTrue\n"
    "GENEA\tHET\tchr1\t1080\tC\tA\tv3\trs3\tTrue\n"
)


def test_phasing_pairs_only_hets_step5_still_flags(step10, tmp_path: Path) -> None:
    # Step 5 cleared the flag on v3 (common or artifact), lists v1 in two buckets, and leaves a cell blank;
    # only v1 + v2 remain a pair, once
    rep = tmp_path / "rep"
    rep.mkdir()
    (rep / "snp_indel_hom_hemi_comphet.tsv").write_text(_STEP4_COMPHET, encoding="utf-8")
    (rep / "carrier_screening_plp_enriched.tsv").write_text(
        "primary_bucket\tgene\tzygosity\tchrom\tpos\tref\talt\tvariant_id\trsid\tpotential_comphet\n"
        "hom_hemi_comphet\tGENEA\tHET\tchr1\t1000\tA\tC\tv1\trs1\tTrue\n"
        "incidental_ad_acmg\tGENEA\tHET\tchr1\t1000\tA\tC\tv1\trs1\tTrue\n"
        "hom_hemi_comphet\tGENEA\tHET\tchr1\t1040\tG\tT\tv2\trs2\tTrue\n"
        "carrier_ar_xl\tGENEA\tHET\tchr1\t1080\tC\tA\tv3\trs3\tFalse\n"
        "carrier_ar_xl\tGENEB\tHET\tchr1\t5000\tA\tG\tv4\trs4\t\n"
        "carrier_ar_xl\tGENEB\tHET\tchr1\t5040\tA\tG\tv5\trs5\tFalse\n",
        encoding="utf-8",
    )
    hets = step10.load_comphet_hets(rep)
    assert list(hets["variant_id"]) == ["v1", "v2"]

    bam = _write_bam(tmp_path / "chr.bam", [("chr1", 10_000)], [_phase_read(f"c{i}", "C", "T") for i in range(3)])
    rows = step10.check_candidate_phasing(bam, rep, has_chr=True)
    assert [(r["var1"], r["var2"]) for r in rows] == [("v1 (rs1)", "v2 (rs2)")]


def test_phasing_skips_pairs_step5_dropped_entirely(step10, tmp_path: Path) -> None:
    rep = tmp_path / "rep"
    rep.mkdir()
    (rep / "snp_indel_hom_hemi_comphet.tsv").write_text(_STEP4_COMPHET, encoding="utf-8")
    (rep / "carrier_screening_plp_enriched.tsv").write_text(
        _STEP4_COMPHET.replace("\tTrue\n", "\tFalse\n"), encoding="utf-8"
    )
    assert step10.check_candidate_phasing(tmp_path / "none.bam", rep, True) == []

    # An empty Step 5 table (no P/LP rows at all) means no pairs, not a fall-back to Step 4
    (rep / "carrier_screening_plp_enriched.tsv").write_text("\n", encoding="utf-8")
    assert step10.load_comphet_hets(rep) is None


def test_phasing_falls_back_to_step4_without_a_current_step5_table(step10, tmp_path: Path) -> None:
    rep = tmp_path / "rep"
    rep.mkdir()
    step4 = rep / "snp_indel_hom_hemi_comphet.tsv"
    step4.write_text(_STEP4_COMPHET, encoding="utf-8")
    assert list(step10.load_comphet_hets(rep)["variant_id"]) == ["v1", "v2", "v3"]  # Step 5 not run

    # A Step 5 table older than Step 4's output was made from an earlier Step 4 run
    step5 = rep / "carrier_screening_plp_enriched.tsv"
    step5.write_text(_STEP4_COMPHET.replace("\tTrue\n", "\tFalse\n"), encoding="utf-8")
    old = step4.stat().st_mtime - 60
    os.utime(step5, (old, old))
    assert list(step10.load_comphet_hets(rep)["variant_id"]) == ["v1", "v2", "v3"]


# --------------------------------------------------------------------------------- report rendering


def _eh_row(locus: str, cls: str, gt: str = "10/12") -> dict[str, Any]:
    t = {"normal_max": 20} if locus != "ZZZ" else {"normal_max": None}
    return {"locus": locus, "condition": f"{locus} condition", "repeat_unit": "CAG", "genotype": gt, "ci": "x",
            "classification": cls, "coverage": 30.0, **t}


def test_render_bam_report_full(step10, tmp_path: Path) -> None:
    eh = {"status": "OK", "n_loci": 4, "n_flagged": 1, "sex_used": "Female",
          "loci": [_eh_row("HTT", "NORMAL"), _eh_row("FMR1", "NORMAL"), _eh_row("ZZZ", "EXPANDED_PATHOGENIC_RANGE"),
                   _eh_row("YYY", "NORMAL")],
          "flagged": [_eh_row("ZZZ", "EXPANDED_PATHOGENIC_RANGE")]}
    smn = {"status": "OK", "tool": "SMN tool", "smn1_cn": "2", "smn2_cn": "1", "smn2_delta7_8_cn": "0",
           "is_sma": "False", "is_carrier": "False", "g27134tg": "CN=0", "interpretation": "SYNTHETIC_INTERP"}
    cyp = {"status": "OK", "tool": "Cyrius tool", "genotype": "*1/*2", "filter": "PASS", "cnv_group": "star5",
           "total_cn": 4, "spacer_cn": 2, "cpic_phenotype": "SYNTH_PHENO", "cpic_tier": "NORMAL", "cpic_guidance": "g"}
    sv = [{"cds_genes": "GENEA", "svtype": "DEL", "chrom": "1", "start": 1234567, "end": 1244567, "gt_or_cn": "0/1",
           "length_bp": 10000, "inside_dp": 0.1, "flank_dp": 30.0, "depth_ratio": 0.0033, "mapq_inside": 60.0,
           "clipped_reads": 3, "discordant_pairs": 4, "bam_verdict": "SYNTH_VERDICT"}]
    ph = [{"category": "CLINICAL_COMPHET", "gene": "GENEB", "var1": "v1", "var2": "v2", "distance_bp": 1500,
           "shared_read_pairs": 0, "cis_supporting": 0, "trans_supporting": 0, "phase_verdict": "SYNTH_PHASE"}]
    md = step10.render_bam_report("sample one", tmp_path / "x.bam", eh, smn, cyp, sv, ph)

    assert md.startswith("# BAM-Based Blind-Spot & Read-Level Verification Report — Sample One")
    assert "`x.bam`" in md and "Sample identity QC: not run." in md
    assert "| **SMN1 Copy Number** | `2` |" in md and "**SYNTHETIC_INTERP**" in md
    assert "| **Diplotype** | `*1/*2` |" in md and "`star5` / `4` / `2`" in md and "**SYNTH_PHENO** (`NORMAL`)" in md
    assert "Screened **4** GRCh38 repeat loci (sex=`Female`); **1** locus/loci outside normal range." in md
    # Priority loci in priority order, then flagged others; unflagged non-priority loci stay out
    table = [ln.split("|")[1].strip() for ln in md.splitlines() if ln.startswith("| **") and "condition" in ln]
    assert table == ["**FMR1**", "**HTT**", "**ZZZ**"]
    assert "| **ZZZ** | ZZZ condition | `CAG` | `10/12` | `x` | - |" in md
    assert "DEL `1:1,234,567-1,244,567` (0/1) | 10,000 bp | 0.1x | 30.0x | **0.00** | 60.0 | 3 / 4 | **SYNTH_VERDICT** |" in md
    assert "| 1,500 bp | 0 | 0 / 0 | **SYNTH_PHASE** |" in md
    assert "_Unavailable: NOT_RUN ()_" in md  # HLA not passed
    assert md.endswith("\n")


def test_render_bam_report_unavailable_sections(step10, tmp_path: Path) -> None:
    md = step10.render_bam_report(
        "t", tmp_path / "t.bam",
        {"status": "TOOL_NOT_FOUND", "error": "no EH"}, {"status": "ERROR", "error": "smn broke"},
        {"status": "MISSING_INDEX"}, [], [], {"status": "ERROR", "error": "t1k broke"},
    )
    assert "_Unavailable: ERROR (smn broke)_" in md
    assert "_Unavailable: MISSING_INDEX ()_" in md
    assert "_Unavailable: TOOL_NOT_FOUND (no EH)_" in md
    assert "_No coding-exon CNV/SV calls to verify._" in md
    assert "_No candidate compound heterozygotes identified in Step 4/5._" in md
    assert "_Unavailable: ERROR (t1k broke)_" in md


def test_render_bam_report_hla_table(step10, tmp_path: Path) -> None:
    hla = {"status": "OK", "genotypes": {"HLA-A": ["HLA-A*01:01"]}, "qualities": {"HLA-A": [20.0]},
           "rows": [{"gene": "HLA-A", "allele_1": "HLA-A*01:01", "quality_1": "20", "allele_2": ".",
                     "quality_2": "-1", "called": "HLA-A*01:01"}]}
    md = step10.render_bam_report("t", tmp_path / "t.bam", {}, {}, {}, [], [], hla)
    assert "| **HLA-A** | `HLA-A*01:01` (20) | `.` (-1) | `HLA-A*01:01` |" in md
    assert "| **HLA-DPB1** | - | - | not reported |" in md
    assert "CPIC risk-allele check" in md


def test_render_ugt1a1_section_states(step10) -> None:
    base = {"counts": {6: 9, 7: 1}, "spanning_fragments": 10, "min_spanning": 8, "partial_reads": 1,
            "noncanonical_fragments": 0, "mate_conflict_fragments": 0, "min_lod": 2.0}
    low = "\n".join(step10.render_ugt1a1_section({**base, "status": "LOW_DEPTH", "lod": None}))
    assert "fewer than 8 spanning read pairs" in low and "| — (a call needs >= 2.0) |" in low
    unresolved = "\n".join(step10.render_ugt1a1_section({**base, "status": "AMBIGUOUS", "lod": 0.5,
                                                         "candidate_labels": ["L1", "L2"]}))
    assert "**Not resolved:** `L1` or `L2`" in unresolved
    no_counts = step10.render_ugt1a1_section({"status": "ERROR", "error": "no reads"})
    assert no_counts == ["_Unavailable: ERROR (no reads)_"]


# ------------------------------------------------------------------------------- PGx card refresh


def test_refresh_pgx_card_with_bam(step10, tmp_path: Path, monkeypatch) -> None:
    rep = tmp_path / "rep"
    rep.mkdir()
    seen: dict[str, Any] = {}

    def fake_profile(rows, **kw):
        seen.update(rows=rows, **kw)
        return [{"gene": "CYP2D6", "tier": "SYNTH"}]

    monkeypatch.setattr(step10, "interpret_pgx_profile", fake_profile)
    monkeypatch.setattr(step10, "render_pgx_medication_card", lambda label, meta, entries, **kw: f"card {label} {len(entries)}\n")
    monkeypatch.setattr(step10, "get_reference_metadata", lambda d: {})

    ok = {"status": "OK"}
    step10.refresh_pgx_card_with_bam("t", rep, ok, ok, "F")  # no targeted_markers.tsv
    assert not (rep / "pgx_medication_card.md").exists()

    (rep / "targeted_markers.tsv").write_text("gene\trsid\tgt\nG\trs1\t0/1\n", encoding="utf-8")
    off = {"status": "TOOL_NOT_FOUND"}
    step10.refresh_pgx_card_with_bam("t", rep, off, off, "F", {"status": "ERROR"})  # no BAM call: last run's leave the card
    assert (rep / "pgx_medication_card.md").read_text(encoding="utf-8") == "card t 1\n"
    (rep / "pgx_medication_card.md").unlink()

    ugt = {"status": "LOW_DEPTH", "counts": {}}
    step10.refresh_pgx_card_with_bam("t", rep, off, off, "F", ugt)  # UGT1A1 counts alone are enough
    assert (rep / "pgx_medication_card.md").read_text(encoding="utf-8") == "card t 1\n"
    assert "CYP2D6" in (rep / "pgx_medication_card.tsv").read_text(encoding="utf-8")
    assert seen["rows"] == [{"gene": "G", "rsid": "rs1", "gt": "0/1"}] and seen["ugt1a1_ta"] is ugt
    assert seen["sex"] == "F" and seen["cyrius_cyp2d6"] is off


# ------------------------------------------------------------------------------------------- main()


def test_find_alignment_file_prefers_bam(step10, tmp_path: Path, monkeypatch) -> None:
    monkeypatch.setattr(step10, "REPO_ROOT", tmp_path)
    assert step10.find_alignment_file("s") is None
    d = tmp_path / "data" / "alignments" / "s"
    d.mkdir(parents=True)
    assert step10.find_alignment_file("s") is None
    (d / "b.cram").write_bytes(b"")
    assert step10.find_alignment_file("s").name == "b.cram"
    (d / "z.bam").write_bytes(b"")
    (d / "a.bam.bai").write_bytes(b"")
    assert step10.find_alignment_file("s").name == "z.bam"


def test_main_skips_without_alignment_or_with_broken_link(step10, tmp_path: Path, monkeypatch, capsys) -> None:
    monkeypatch.setattr(step10, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(sys, "argv", ["step10", "--sample", "s"])
    monkeypatch.setattr(step10, "bam_verified", lambda *a: pytest.fail("must not get this far"))
    step10.main()
    assert "No BAM/CRAM found" in capsys.readouterr().out
    d = tmp_path / "data" / "alignments" / "s"
    d.mkdir(parents=True)
    (d / "s.bam").symlink_to(tmp_path / "unplugged" / "s.bam")
    step10.main()
    assert "points to a missing file" in capsys.readouterr().out
    assert not (tmp_path / "results").exists()


def test_main_refuses_unverified_alignment(step10, tmp_path: Path, monkeypatch) -> None:
    monkeypatch.setattr(step10, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(sys, "argv", ["step10", "--sample", "s"])
    d = tmp_path / "data" / "alignments" / "s"
    d.mkdir(parents=True)
    (d / "s.bam").write_bytes(b"")
    monkeypatch.setattr(step10, "bam_verified", lambda rep, bam: (False, "no sample identity QC result"))
    with pytest.raises(SystemExit) as exc:
        step10.main()
    assert exc.value.code == 1


def test_main_writes_outputs_with_mocked_callers(step10, tmp_path: Path, monkeypatch) -> None:
    monkeypatch.setattr(step10, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(sys, "argv", ["step10", "--sample", "s", "--threads", "2"])
    d = tmp_path / "data" / "alignments" / "s"
    d.mkdir(parents=True)
    (d / "s.bam").write_bytes(b"synthetic")
    monkeypatch.setattr(step10, "bam_verified", lambda rep, bam: (True, ""))
    monkeypatch.setattr(step10, "load_identity_qc", lambda rep: {"status": "PASS", "summary": "ok", "run_date": "d"})
    monkeypatch.setattr(step10, "get_sample_sex", lambda label: "F")
    monkeypatch.setattr(step10, "detect_bam_has_chr", lambda bam: True)
    eh = {"status": "OK", "n_loci": 1, "n_flagged": 0, "sex_used": "Female", "flagged": [],
          "loci": [_eh_row("HTT", "NORMAL")]}
    threads: list[int] = []
    monkeypatch.setattr(step10, "run_expansion_hunter", lambda *a: (threads.append(a[5]), eh)[1])
    monkeypatch.setattr(step10, "run_smn_caller", lambda *a: {"status": "TOOL_NOT_FOUND", "error": "x"})
    monkeypatch.setattr(step10, "run_cyrius", lambda *a: {"status": "TOOL_NOT_FOUND", "error": "x"})
    monkeypatch.setattr(step10, "run_t1k_hla", lambda *a: {"status": "TOOL_NOT_FOUND", "error": "x"})
    monkeypatch.setattr(step10, "analyze_ta_repeat", lambda *a, **k: {"status": "NO_READS"})

    step10.main()

    rep = tmp_path / "results" / "reports" / "s"
    payload = json.loads((rep / "bam_blind_spots.json").read_text(encoding="utf-8"))
    assert payload["sample"] == "s" and payload["sex"] == "F" and payload["has_chr_contigs"] is True
    assert payload["identity_qc"] == {"status": "PASS", "summary": "ok", "run_date": "d"}
    assert payload["sv_verification"] == [] and payload["phasing_checks"] == [] and payload["hla_associations"] == []
    assert threads == [2]
    assert (rep / "bam_repeat_expansions.tsv").read_text(encoding="utf-8").startswith("locus\t")
    assert not (rep / "bam_sv_verification.tsv").exists() and not (rep / "hla_disease_associations.tsv").exists()
    report = (rep / "bam_blind_spots_report.md").read_text(encoding="utf-8")
    assert "Sample identity QC: **PASS**" in report and "| **HTT** |" in report
    assert (tmp_path / "data" / "processed" / "s" / "bam_callers" / "alignment.json").exists()
