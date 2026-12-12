"""W-09 (audit S0308-2): the compound-het flag counts only clean hets.

Step 4 counts only het calls whose QC tier is not LOW_CONFIDENCE; Step 5 re-sets the flag after its artifact and
BA1 flags, so a real het paired with a common, artifact or low-confidence het no longer reads as a compound het.
All genes, positions and frequencies are synthetic.
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path
from typing import Any

import pandas as pd
import pytest

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))


def _load(filename: str, name: str):
    spec = importlib.util.spec_from_file_location(name, SCRIPT_DIR / filename)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


step4 = _load("04_carrier_screen.py", "w09_step04")
step5 = _load("05_annotate_candidates.py", "w09_step05")


def _hit(gene: str, pos: int, tier: str = "HIGH", zygosity: str = "HET", moi: str = "AR",
         acmg: bool = False) -> dict[str, Any]:
    return {
        "gene": gene, "all_genes": gene, "chrom": "1", "pos": pos, "ref": "A", "alt": "G",
        "variant_id": f"1-{pos}-A-G", "zygosity": zygosity, "moi": moi, "acmg_sf": acmg,
        "clinvar_category": "PLP", "clinvar_stars": 2, "qc_tier": tier,
    }


def _flag(rows: list[dict[str, Any]], af: float | None = 0.0001, artifact: str = "OK") -> None:
    """Stand in for Step 5's annotation of every copy of a call."""
    for r in rows:
        r["gnomad_af"] = af
        r["artifact_flag"] = artifact


def _bucket_of(buckets: dict[str, list[dict[str, Any]]], vid: str) -> set[str]:
    return {b for b in step5.PRIMARY_BUCKET_NAMES if any(r["variant_id"] == vid for r in buckets[b])}


def _comphet(buckets: dict[str, list[dict[str, Any]]], vid: str) -> bool:
    flags = {r["potential_comphet"] for b in step5.PRIMARY_BUCKET_NAMES for r in buckets[b] if r["variant_id"] == vid}
    assert len(flags) == 1
    return flags.pop()


# ---------------------------------------------------------------- Step 4

def test_step4_low_confidence_het_does_not_pair() -> None:
    hits = [_hit("GENEAR", 100), _hit("GENEAR", 200, tier="LOW_CONFIDENCE")]
    buckets = step4.stratify_hits(hits)
    assert not any(h["potential_comphet"] for h in hits)
    assert buckets["hom_hemi_comphet"] == []
    assert sorted(h["pos"] for h in buckets["carrier_ar_xl"]) == [100, 200]


def test_step4_two_counting_hets_still_pair() -> None:
    hits = [_hit("GENEAR", 100), _hit("GENEAR", 200, tier="MODERATE"), _hit("GENEAR", 300, tier="LOW_CONFIDENCE")]
    buckets = step4.stratify_hits(hits)
    assert [h["potential_comphet"] for h in hits] == [True, True, False]
    assert [h["pos"] for h in buckets["hom_hemi_comphet"]] == [100, 200]
    assert [h["pos"] for h in buckets["carrier_ar_xl"]] == [300]


# ---------------------------------------------------------------- Step 5

def _step5_buckets(second_tier: str = "HIGH") -> tuple[dict[str, list[dict[str, Any]]], list[dict[str, Any]]]:
    hits = [_hit("GENEAR", 100), _hit("GENEAR", 200, tier=second_tier)]
    return step4.stratify_hits(hits), hits


def test_step5_real_het_with_ba1_common_het_loses_the_flag() -> None:
    buckets, (real, common) = _step5_buckets()
    assert real["potential_comphet"] and common["potential_comphet"]
    _flag([real])
    _flag([common], af=0.08)  # BA1-common even if the artifact flag were still OK
    assert step5.restratify_comphet(buckets) == ["1-100-A-G", "1-200-A-G"]
    assert not _comphet(buckets, "1-100-A-G") and not _comphet(buckets, "1-200-A-G")
    assert buckets["hom_hemi_comphet"] == []
    assert _bucket_of(buckets, "1-100-A-G") == {"carrier_ar_xl"}


def test_step5_real_het_with_artifact_flagged_het_loses_the_flag() -> None:
    buckets, (real, flagged) = _step5_buckets()
    _flag([real])
    _flag([flagged], af=0.002, artifact="LIKELY_ARTIFACT_OR_COMMON")
    step5.restratify_comphet(buckets)
    assert not _comphet(buckets, "1-100-A-G")
    assert buckets["hom_hemi_comphet"] == []


def test_step5_real_het_with_low_confidence_het_loses_the_flag() -> None:
    # A carrier_screen_raw.json written before this fix still carries the flag on a low-confidence pair
    buckets, (real, low) = _step5_buckets()
    low["qc_tier"] = "LOW_CONFIDENCE"
    _flag([real, low])
    step5.restratify_comphet(buckets)
    assert not _comphet(buckets, "1-100-A-G")
    assert buckets["hom_hemi_comphet"] == []


def test_step5_two_real_hets_keep_the_flag() -> None:
    buckets, hits = _step5_buckets()
    _flag(hits)
    assert step5.restratify_comphet(buckets) == []
    assert _comphet(buckets, "1-100-A-G") and _comphet(buckets, "1-200-A-G")
    assert [r["pos"] for r in buckets["hom_hemi_comphet"]] == [100, 200]


def test_step5_third_common_het_is_dropped_and_the_real_pair_kept() -> None:
    hits = [_hit("GENEAR", 100), _hit("GENEAR", 200), _hit("GENEAR", 300)]
    buckets = step4.stratify_hits(hits)
    _flag(hits[:2])
    _flag(hits[2:], af=0.2, artifact="LIKELY_ARTIFACT_OR_COMMON")
    assert step5.restratify_comphet(buckets) == ["1-300-A-G"]
    assert [r["pos"] for r in buckets["hom_hemi_comphet"]] == [100, 200]
    assert _bucket_of(buckets, "1-300-A-G") == {"carrier_ar_xl"}


def test_step5_biallelic_only_acmg_gene_turns_back_into_a_carrier_result() -> None:
    # In a gene ACMG reports only when biallelic, the pair made both hets secondary findings; one common het undoes that
    hits = [_hit("MUTYH", 100, acmg=True), _hit("MUTYH", 200, acmg=True)]
    buckets = step4.stratify_hits(hits)
    assert _bucket_of(buckets, "1-100-A-G") == {"incidental_ad_acmg", "hom_hemi_comphet"}
    _flag([r for b in step5.PRIMARY_BUCKET_NAMES for r in buckets[b] if r["pos"] == 100])
    _flag([r for b in step5.PRIMARY_BUCKET_NAMES for r in buckets[b] if r["pos"] == 200], af=0.07,
          artifact="LIKELY_ARTIFACT_OR_COMMON")
    step5.restratify_comphet(buckets)
    assert _bucket_of(buckets, "1-100-A-G") == {"carrier_ar_xl"}
    rerouted = buckets["carrier_ar_xl"][0]
    assert rerouted["acmg_sf_biallelic_unmet"] is True  # Step 8 keeps it out of its dominant list


def test_step5_leaves_homozygous_and_single_hets_alone() -> None:
    hits = [_hit("GENEHOM", 100, zygosity="HOM_ALT"), _hit("GENEAR", 200), _hit("GENEAD", 300, moi="AD")]
    buckets = step4.stratify_hits(hits)
    _flag(hits, af=0.3, artifact="LIKELY_ARTIFACT_OR_COMMON")
    before = {b: [r["variant_id"] for r in rows] for b, rows in buckets.items()}
    assert step5.restratify_comphet(buckets) == []
    assert {b: [r["variant_id"] for r in rows] for b, rows in buckets.items()} == before


# ---------------------------------------------------------------- Step 5 main()

class _FakeApi:
    def __init__(self, cache_path: Path, refresh: bool | None = None) -> None:
        pass

    def query_gnomad_variant(self, variant_id: str) -> dict[str, Any]:
        af = 0.09 if variant_id == "1-200-A-G" else 0.0001
        return {"gnomad_af": af, "gnomad_status": "found"}

    def query_gnomad_gene(self, gene: str) -> dict[str, Any]:
        return {}

    def save(self) -> None:
        pass


def test_step5_main_reports_no_comphet_for_a_real_plus_common_pair(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    sample = "sample_a"
    reports = tmp_path / "results" / "reports" / sample
    ref_dir = tmp_path / "data" / "reference"
    for d in (reports, ref_dir, tmp_path / "data" / "processed" / sample):
        d.mkdir(parents=True)
    hits = [_hit("GENEAR", 100), _hit("GENEAR", 200)]
    for h in hits:
        h.update({"rsid": ".", "gt": "0/1", "dp": 30, "gq": 99, "ab": 0.5, "clnsig": "Pathogenic", "clndn": "Synthetic"})
    buckets = step4.stratify_hits(hits)
    raw = {
        "reference_metadata": {"run_date": "2026-01-01", "clinvar_date": "20260101", "gencc_date": "2026-01-01",
                               "gencode_release": "v46", "acmg_sf_version": "v3.3"},
        "personal_stats": {"total_variant_records": 10},
        "counts": {k: len(v) for k, v in buckets.items()},
        "buckets": buckets,
        "cnv_sv_overlaps": [],
    }
    (reports / "carrier_screen_raw.json").write_text(json.dumps(raw), encoding="utf-8")
    monkeypatch.setattr(step5, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(step5, "REFERENCE_DIR", ref_dir)
    monkeypatch.setattr(step5, "CachedAnnotationClient", _FakeApi)
    monkeypatch.setattr(sys, "argv", ["05_annotate_candidates.py", "--sample", sample])

    step5.main()

    data = json.loads((reports / "carrier_screen_enriched.json").read_text(encoding="utf-8"))
    assert data["buckets"]["hom_hemi_comphet"] == []
    assert data["counts"]["hom_hemi_comphet"] == 0 and data["counts"]["carrier_ar_xl"] == 2
    assert not any(r["potential_comphet"] for r in data["buckets"]["carrier_ar_xl"])
    enriched = pd.read_csv(reports / "carrier_screening_plp_enriched.tsv", sep="\t")
    assert list(enriched["primary_bucket"]) == ["carrier_ar_xl", "carrier_ar_xl"]
    assert not enriched["potential_comphet"].any()
    md = (reports / "carrier_screening_report.md").read_text(encoding="utf-8")
    assert "[CompHet?]" not in md
    assert "Potential Compound-Het P/LP hits:** 0" in md
    assert "(after artifact filter):** 1 *(raw: 2)*" in md  # carrier: the common het is filtered to Section 6
