"""F-03 (D-4): a single het P/LP in a gene GenCC lists with dominant and recessive forms is carrier status.

- Step 4 files it in the carrier bucket, not the dominant / ACMG bucket, with the D-4 GenCC note.
- A single het in an ACMG SF recessive gene (W-01) carries the D-4 ACMG note.
- Step 8 keeps it out of the dominant list and shows the note with the partner check.

Every gene symbol except the ACMG SF genes is made up, and every genotype is synthetic.
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path
from typing import Any

import pytest

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))


def _load_script_module(filename: str, mod_name: str):
    spec = importlib.util.spec_from_file_location(mod_name, SCRIPT_DIR / filename)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


step4 = _load_script_module("04_carrier_screen.py", "step04_f03_under_test")

GENCC_NOTE = (
    "GenCC also lists a dominant form of this condition. One variant is reported here as carrier status; "
    "a genetic counsellor can say whether the dominant form applies."
)
ACMG_NOTE = (
    "ACMG reports this gene only when two variants are found (HFE: only p.C282Y homozygotes). "
    "One variant is carrier status."
)


def _hit(gene: str, zyg: str, moi: str, pos: int, *, acmg: bool = False, category: str = "PLP",
         chrom: str = "1", ref: str = "A", alt: str = "G") -> dict[str, Any]:
    return {
        "chrom": chrom, "pos": pos, "ref": ref, "alt": alt, "variant_id": f"{chrom}-{pos}-{ref}-{alt}",
        "gene": gene, "all_genes": gene, "zygosity": zyg, "moi": moi, "acmg_sf": acmg,
        "clinvar_category": category, "clinvar_stars": 2, "qc_tier": "HIGH",
    }


def _where(buckets: dict[str, list[dict[str, Any]]]) -> dict[int, set[str]]:
    out: dict[int, set[str]] = {}
    for name, rows in buckets.items():
        for r in rows:
            out.setdefault(r["pos"], set()).add(name)
    return out


# ---------------------------------------------------------------- Step 4


def test_note_texts_are_the_d4_wording() -> None:
    assert step4.GENCC_AD_AR_CARRIER_NOTE == GENCC_NOTE
    assert step4.ACMG_SF_BIALLELIC_CARRIER_NOTE == ACMG_NOTE


def test_single_het_in_ad_ar_gene_is_a_carrier_result_with_the_gencc_note() -> None:
    hits = [_hit("GENEDUAL", "HET", "AD/AR", 100)]
    buckets = step4.stratify_hits(hits)
    assert _where(buckets) == {100: {"carrier_ar_xl"}}
    assert hits[0]["carrier_note"] == GENCC_NOTE


@pytest.mark.parametrize(
    ("hits", "expected"),
    [
        # Homozygous in an AD/AR gene: unchanged (dominant list and homozygous list), no note
        ([_hit("GENEDUAL", "HOM_ALT", "AD/AR", 100)], {100: {"incidental_ad_acmg", "hom_hemi_comphet"}}),
        # Two hets in an AD/AR gene: a potential compound het, unchanged, no note
        ([_hit("GENEDUAL", "HET", "AD/AR", 100), _hit("GENEDUAL", "HET", "AD/AR", 200)],
         {100: {"incidental_ad_acmg", "hom_hemi_comphet"}, 200: {"incidental_ad_acmg", "hom_hemi_comphet"}}),
        # An ACMG SF dominant gene with recessive GenCC rows: still a secondary finding, no note
        ([_hit("BRCA1", "HET", "AD/AR", 100, acmg=True)], {100: {"incidental_ad_acmg"}}),
        # Dominant-only and recessive-only genes: unchanged, no note
        ([_hit("GENEDOM", "HET", "AD", 100)], {100: {"incidental_ad_acmg"}}),
        ([_hit("GENEREC", "HET", "AR", 100)], {100: {"carrier_ar_xl"}}),
    ],
)
def test_other_cases_keep_their_placement_and_carry_no_note(
    hits: list[dict[str, Any]], expected: dict[int, set[str]]
) -> None:
    assert _where(step4.stratify_hits(hits)) == expected
    assert all(h["carrier_note"] == "" for h in hits)


def test_single_het_in_acmg_recessive_gene_carries_the_acmg_note() -> None:
    hits = [_hit("MUTYH", "HET", "AR", 100, acmg=True), _hit("HFE", "HET", "AR", 200, acmg=True)]
    buckets = step4.stratify_hits(hits)
    assert _where(buckets) == {100: {"carrier_ar_xl"}, 200: {"carrier_ar_xl"}}
    assert [h["carrier_note"] for h in hits] == [ACMG_NOTE, ACMG_NOTE]


def test_acmg_recessive_gene_listed_ad_ar_gets_the_acmg_note_not_the_gencc_one() -> None:
    hits = [_hit("MUTYH", "HET", "AD/AR", 100, acmg=True)]
    assert _where(step4.stratify_hits(hits)) == {100: {"carrier_ar_xl"}}
    assert hits[0]["carrier_note"] == ACMG_NOTE


def test_two_hets_in_acmg_recessive_gene_carry_no_note() -> None:
    hits = [_hit("MUTYH", "HET", "AR", 100, acmg=True), _hit("MUTYH", "HET", "AR", 200, acmg=True)]
    step4.stratify_hits(hits)
    assert all(h["carrier_note"] == "" for h in hits)


def test_low_qc_second_het_leaves_a_single_het_in_the_carrier_bucket() -> None:
    # The second het fails the compound-het QC, so the first is a single het
    hits = [_hit("GENEDUAL", "HET", "AD/AR", 100), {**_hit("GENEDUAL", "HET", "AD/AR", 200), "qc_tier": "LOW_CONFIDENCE"}]
    buckets = step4.stratify_hits(hits)
    assert _where(buckets) == {100: {"carrier_ar_xl"}, 200: {"carrier_ar_xl"}}
    assert [h["carrier_note"] for h in hits] == [GENCC_NOTE, GENCC_NOTE]


# ---------------------------------------------------------------- Step 8


def _run_step8(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, sample_a_carriers: list[dict[str, Any]]) -> tuple[dict, str]:
    import test_couple_carrier_screen as t8

    t8._setup_fresh_run(tmp_path)
    enriched = tmp_path / "results/reports/sampleA/carrier_screen_enriched.json"
    data = json.loads(enriched.read_text(encoding="utf-8"))
    data["buckets"]["carrier_ar_xl"] = sample_a_carriers
    enriched.write_text(json.dumps(data), encoding="utf-8")

    monkeypatch.setattr(t8.step8, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(t8.step8, "REFERENCE_DIR", tmp_path / "data" / "reference")
    monkeypatch.setattr(t8.step8, "CachedAnnotationClient", lambda *a, **k: t8.FakeApi(vep={
        "1-1080-C-T": {"impact": "MODERATE", "consequence": "missense_variant", "hgvsp": "p.Syn1X"},
    }))
    monkeypatch.setattr(sys, "argv", ["08", "--male", "sampleA", "--female", "sampleB"])
    t8.step8.main()

    out = tmp_path / "results/reports/couple"
    payload = json.loads((out / "couple_carrier_screen.json").read_text(encoding="utf-8"))
    report = (out / "couple_carrier_screening_report.md").read_text(encoding="utf-8")
    return payload, report


def test_step8_files_ad_ar_single_het_as_carrier_with_the_note(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    import test_couple_carrier_screen as t8

    payload, report = _run_step8(tmp_path, monkeypatch, [
        t8._hit("1-1050-A-G", "GENEAR", "1", moi="AD/AR", zygosity="HET", potential_comphet=False),
    ])
    # The ACMG dominant hit stays; the AD/AR single het is carrier status, not a 50% dominant finding
    assert [(h["partner"], h["gene"]) for h in payload["ad_acmg_hits"]] == [("sampleA", "BRCA1")]
    (row,) = [r for r in payload["partner_rescue"] if r["gene"] == "GENEAR" and r["carrier_partner"] == "sampleA"]
    assert row["carrier_note"] == GENCC_NOTE
    assert f"- **GENEAR** (sampleA): {GENCC_NOTE}" in report


def test_step8_shows_the_acmg_note_for_single_het_in_acmg_recessive_gene(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    import test_couple_carrier_screen as t8

    payload, report = _run_step8(tmp_path, monkeypatch, [
        t8._hit("1-1050-A-G", "GENEAR", "1", zygosity="HET", acmg_sf=True, acmg_sf_biallelic_unmet=True),
    ])
    assert [h["gene"] for h in payload["ad_acmg_hits"]] == ["BRCA1"]
    assert f"- **GENEAR** (sampleA): {ACMG_NOTE}" in report


def test_step8_keeps_ad_ar_homozygote_in_the_dominant_list(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    import test_couple_carrier_screen as t8

    payload, report = _run_step8(tmp_path, monkeypatch, [
        t8._hit("1-1050-A-G", "GENEAR", "1", moi="AD/AR", zygosity="HOM_ALT", gt="1/1"),
    ])
    assert sorted(h["gene"] for h in payload["ad_acmg_hits"]) == ["BRCA1", "GENEAR"]
    assert GENCC_NOTE not in report


def test_step8_section_4a_shows_the_note_for_maternal_x_ad_ar_het(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    import test_couple_carrier_screen as t8

    t8._setup_fresh_run(tmp_path)
    enriched = tmp_path / "results/reports/sampleB/carrier_screen_enriched.json"
    data = json.loads(enriched.read_text(encoding="utf-8"))
    data["buckets"]["carrier_ar_xl"] = [
        t8._hit("1-1080-C-T", "GENEAR", "1"),
        t8._hit("X-50000050-G-A", "GENEX", "X", moi="AD/AR", zygosity="HET", potential_comphet=False),
    ]
    enriched.write_text(json.dumps(data), encoding="utf-8")
    monkeypatch.setattr(t8.step8, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(t8.step8, "REFERENCE_DIR", tmp_path / "data" / "reference")
    monkeypatch.setattr(t8.step8, "CachedAnnotationClient", lambda *a, **k: t8.FakeApi(vep={}))
    monkeypatch.setattr(sys, "argv", ["08", "--male", "sampleA", "--female", "sampleB"])
    t8.step8.main()

    out = tmp_path / "results/reports/couple"
    payload = json.loads((out / "couple_carrier_screen.json").read_text(encoding="utf-8"))
    assert "GENEX" not in [h["gene"] for h in payload["ad_acmg_hits"]]
    report = (out / "couple_carrier_screening_report.md").read_text(encoding="utf-8")
    sec4a = report.split("### 4a.")[1].split("### 4b.")[0]
    assert f"- **GENEX** (sampleB): {GENCC_NOTE}" in sec4a


# ---------------------------------------------------------------- Step 5 per-sample report

SUBTITLE = (
    "_Single heterozygous P/LP variants in curated Autosomal Recessive (AR) or X-linked (XL) genes, plus single "
    "variants in genes GenCC lists with both dominant and recessive forms (AD/AR)._"
)


def test_step5_carrier_note_lines() -> None:
    import test_annotate_candidates as t5

    rows = [
        t5._row(gene="GENEDUAL", moi="AD/AR"),
        t5._row(gene="MUTYH", acmg_sf=True, acmg_sf_biallelic_unmet=True),
        t5._row(gene="GENEREC"),
    ]
    assert t5.step5.carrier_note_lines(rows) == [f"- **GENEDUAL**: {GENCC_NOTE}", f"- **MUTYH**: {ACMG_NOTE}", ""]
    assert t5.step5.carrier_note_lines([t5._row(gene="GENEREC")]) == []


def test_step5_report_section_4_has_the_subtitle_and_the_note(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    import test_annotate_candidates as t5

    sample = "synthetic_sample"
    ref_dir = tmp_path / "data" / "reference"
    reports = tmp_path / "results" / "reports" / sample
    proc = tmp_path / "data" / "processed" / sample
    for d in (ref_dir, reports, proc):
        d.mkdir(parents=True)
    raw = t5._raw_summary()
    raw["buckets"]["carrier_ar_xl"] = [
        t5._row(gene="GENEDUAL", variant_id="1-3000-C-T", pos=3000, ref="C", alt="T", moi="AD/AR"),
    ]
    raw["counts"]["carrier_ar_xl"] = 1
    (reports / "carrier_screen_raw.json").write_text(json.dumps(raw), encoding="utf-8")
    t5._write_vcf(proc / "snp_indel.variants.norm.vcf.gz", ["1\t1050\t.\tC\tT\t50\tPASS\t.\tGT:DP:GQ:AD\t0/1:30:99:15,15"])
    t5._write_cds_bed(ref_dir / "gencode.v46.cds.nochr.bed.gz", [("1", 1000, 1100, "BRCA1")])
    monkeypatch.setattr(t5.step5, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(t5.step5, "REFERENCE_DIR", ref_dir)
    monkeypatch.setattr(t5.step5, "CachedAnnotationClient",
                        lambda cache_path, refresh=None: t5.FakeAnnotationClient(cache_path, refresh))
    monkeypatch.setattr(sys, "argv", ["05_annotate_candidates.py", "--sample", sample])
    t5.step5.main()

    md = (reports / "carrier_screening_report.md").read_text(encoding="utf-8")
    sec4 = md.split("## 4.")[1].split("## 5.")[0]
    assert SUBTITLE in sec4
    assert f"- **GENEDUAL**: {GENCC_NOTE}" in sec4
