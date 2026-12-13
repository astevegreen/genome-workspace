"""F-19: the FGF14 (SCA27B) GAA repeat as a custom ExpansionHunter locus (owner decision D-21).

The repo's config/expansion_hunter/custom_loci.json is appended to the ExpansionHunter bundle catalog for each run,
FGF14 is classified with Step 10's existing classes, and the catalog file is part of the caller cache key.
Synthetic data only; no external tool runs."""

from __future__ import annotations

import importlib.util
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))


@pytest.fixture()
def step10():
    spec = importlib.util.spec_from_file_location("step10_f19_mod", SCRIPT_DIR / "10_bam_blind_spots.py")
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _bundle(tools: Path) -> Path:
    """A synthetic two-locus bundle in the v5 layout (hg38/ with chr contigs, grch38/ without)."""
    root = tools / "ExpansionHunter-v5.0.0-linux_x86_64" / "variant_catalog"
    for sub, name, contig in (("hg38", "variant_catalog.json", "chr4"),
                              ("grch38", "variant_catalog.nochr.json", "4")):
        (root / sub).mkdir(parents=True, exist_ok=True)
        entries = [{"LocusId": "HTT", "LocusStructure": "(CAG)*", "ReferenceRegion": f"{contig}:100-130",
                    "VariantType": "Repeat"}]
        (root / sub / name).write_text(json.dumps(entries), encoding="utf-8")
    return root


# ------------------------------------------------------------------------------ the committed catalog entry


def test_repo_catalog_holds_the_fgf14_locus(step10) -> None:
    entries = json.loads(step10.CUSTOM_EH_LOCI.read_text(encoding="utf-8"))
    fgf14 = [e for e in entries if e["LocusId"] == "FGF14"]
    assert len(fgf14) == 1
    entry = fgf14[0]
    # STRchive hg38 ExpansionHunter catalog (SCA27B_FGF14), reference orientation; FGF14 is on the minus strand
    assert entry["ReferenceRegion"] == "chr13:102161574-102161726"
    assert entry["LocusStructure"] == "(AAG)*" and entry["VariantType"] == "Repeat"
    # The LocusId must match the thresholds key, or the locus would be screened but never classified
    assert "FGF14" in step10.REPEAT_THRESHOLDS


def test_fgf14_bands_meet_and_classify(step10) -> None:
    t = step10.REPEAT_THRESHOLDS["FGF14"]
    assert (t["normal_max"], t["intermediate_max"], t["pathogenic_min"], t["moi"]) == (179, 249, 250, "AD")
    classify = step10.classify_repeat_size
    assert classify("FGF14", "9/50") == ("NORMAL", 50)
    assert classify("FGF14", "50/179") == ("NORMAL", 179)
    assert classify("FGF14", "50/180") == ("INTERMEDIATE", 180)
    assert classify("FGF14", "50/249") == ("INTERMEDIATE", 249)
    assert classify("FGF14", "50/250") == ("EXPANDED_PATHOGENIC_RANGE", 250)
    assert step10.count_expanded_alleles("FGF14", "50/300") == 1
    # Autosomal dominant: no recessive carrier note for one expanded allele
    assert step10.repeat_note("FGF14", "AD", 1) == ""
    assert step10.repeat_ci_borderline("FGF14", "40-60/170-190")
    assert not step10.repeat_ci_borderline("FGF14", "40-60/100-120")


# ------------------------------------------------------------------------------ the run's catalog


@pytest.mark.parametrize("has_chr, contig", [(True, "chr13"), (False, "13")])
def test_custom_loci_follow_the_alignments_contig_names(step10, has_chr: bool, contig: str) -> None:
    loci = step10.custom_eh_loci(has_chr)
    fgf14 = next(e for e in loci if e["LocusId"] == "FGF14")
    assert fgf14["ReferenceRegion"] == f"{contig}:102161574-102161726"


def test_run_catalog_appends_custom_loci_once(step10, tmp_path: Path) -> None:
    root = _bundle(tmp_path / "tools")
    dest = tmp_path / "run.json"
    got = step10.write_run_catalog(root / "grch38" / "variant_catalog.nochr.json", False, dest)
    assert got == dest
    merged = json.loads(dest.read_text(encoding="utf-8"))
    assert [e["LocusId"] for e in merged] == ["HTT", "FGF14"]
    assert step10.catalog_has_chr(dest) is False and merged[1]["ReferenceRegion"].startswith("13:")

    # A bundle that already has the locus keeps its own entry and is used as it is
    custom = tmp_path / "custom.json"
    custom.write_text(json.dumps([{"LocusId": "HTT", "LocusStructure": "(CAG)*",
                                   "ReferenceRegion": "chr4:1-2", "VariantType": "Repeat"}]), encoding="utf-8")
    bundle = root / "hg38" / "variant_catalog.json"
    assert step10.write_run_catalog(bundle, True, tmp_path / "other.json", custom) == bundle
    assert not (tmp_path / "other.json").exists()


def test_missing_or_unreadable_custom_file_leaves_the_bundle(step10, tmp_path: Path) -> None:
    root = _bundle(tmp_path / "tools")
    bundle = root / "hg38" / "variant_catalog.json"
    assert step10.custom_eh_loci(True, tmp_path / "absent.json") == []
    bad = tmp_path / "bad.json"
    bad.write_text("{not json", encoding="utf-8")
    assert step10.write_run_catalog(bundle, True, tmp_path / "x.json", bad) == bundle


def test_expansion_hunter_runs_with_fgf14_and_screens_it(step10, tmp_path: Path, monkeypatch) -> None:
    tools = tmp_path / "tools"
    _bundle(tools)
    monkeypatch.setenv("WGS_TOOLS_DIR", str(tools))
    monkeypatch.setattr(step10, "find_tool", lambda name: f"/opt/{name}")
    bam = tmp_path / "s.bam"
    bam.write_bytes(b"")
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">chr13\nA\n", encoding="utf-8")
    seen: dict[str, list] = {}
    results = {"SampleParameters": {"SampleId": "synthetic", "Sex": "Female"}, "LocusResults": {
        "HTT": {"LocusId": "HTT", "Coverage": 30.0, "Variants": {"HTT": {
            "Genotype": "17/18", "GenotypeConfidenceInterval": "17-17/18-18", "RepeatUnit": "CAG",
            "ReferenceRegion": "chr4:100-130"}}},
        "FGF14": {"LocusId": "FGF14", "Coverage": 30.0, "Variants": {"FGF14": {
            "Genotype": "50/260", "GenotypeConfidenceInterval": "48-52/255-265", "RepeatUnit": "AAG",
            "ReferenceRegion": "chr13:102161574-102161726"}}},
    }}

    def fake_run(cmd, **kw):
        catalog = Path(cmd[cmd.index("--variant-catalog") + 1])
        seen["catalog"] = json.loads(catalog.read_text(encoding="utf-8"))
        Path(cmd[cmd.index("--output-prefix") + 1] + ".json").write_text(json.dumps(results), encoding="utf-8")
        return subprocess.CompletedProcess(cmd, 0, "", "")

    monkeypatch.setattr(step10.subprocess, "run", fake_run)
    res = step10.run_expansion_hunter(bam, fasta, "F", tmp_path / "work", "s", 1, has_chr=True)

    assert [e["LocusId"] for e in seen["catalog"]] == ["HTT", "FGF14"]
    assert res["status"] == "OK" and res["n_loci"] == 2 and res["n_flagged"] == 1
    row = res["flagged"][0]
    assert row["locus"] == "FGF14" and row["classification"] == "EXPANDED_PATHOGENIC_RANGE"
    assert row["condition"] == step10.REPEAT_THRESHOLDS["FGF14"]["condition"] and row["alleles_expanded"] == 1


# ------------------------------------------------------------------------------ caller cache key


def test_custom_catalog_is_part_of_the_expansion_hunter_cache_key(step10, tmp_path: Path, monkeypatch) -> None:
    _bundle(tmp_path / "tools")
    monkeypatch.setenv("WGS_TOOLS_DIR", str(tmp_path / "tools"))
    eh = tmp_path / "bin" / "ExpansionHunter"
    eh.parent.mkdir()
    eh.write_bytes(b"synthetic binary")
    monkeypatch.setattr(step10, "find_tool", lambda name: str(eh) if name == "ExpansionHunter" else None)
    custom = tmp_path / "custom.json"
    custom.write_text("[]", encoding="utf-8")
    monkeypatch.setattr(step10, "CUSTOM_EH_LOCI", custom)

    first = step10.caller_fingerprints(has_chr=True)["expansion_hunter"]
    assert first["custom_loci"] is not None
    custom.write_text(json.dumps([{"LocusId": "X"}]), encoding="utf-8")
    second = step10.caller_fingerprints(has_chr=True)["expansion_hunter"]
    assert second["custom_loci"] != first["custom_loci"] and second["catalog"] == first["catalog"]

    # A stamp recorded before the custom catalog existed has no custom_loci key, so ExpansionHunter re-runs once
    work = tmp_path / "work"
    (work / "expansion_hunter").mkdir(parents=True)
    bam = tmp_path / "s.bam"
    bam.write_bytes(b"synthetic")
    old = {k: v for k, v in second.items() if k != "custom_loci"}
    (work / "alignment.json").write_text(json.dumps({
        "alignment_target": os.path.realpath(bam), "size": bam.stat().st_size,
        "callers": {"expansion_hunter": old}}), encoding="utf-8")
    step10.reset_caller_cache_if_alignment_changed(work, bam, "s", {"expansion_hunter": second})
    assert not (work / "expansion_hunter").exists()
