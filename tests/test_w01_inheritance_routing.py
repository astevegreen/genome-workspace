"""W-01: inheritance routing in Step 4 and Step 8.

- GenCC roll-up: the MOI comes from Definitive/Strong/Moderate submissions, with Limited/Supportive only as a fallback;
  on chrX an X-linked submission wins.
- ACMG SF genes reported only when biallelic: a single het is a carrier result, not a secondary finding.
- A GenCC file that is an HTML page, lacks its columns, or names too few genes stops Step 4 with exit 1.

Every gene symbol except the ACMG SF genes is made up, and every genotype is synthetic.
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path
from typing import Any

import pysam
import pytest

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from lib.genomics import (  # noqa: E402
    assess_artifact_or_common,
    gencc_file_problem,
    load_gencc_moi,
    resolve_gene_moi,
)


def _load_script_module(filename: str, mod_name: str):
    spec = importlib.util.spec_from_file_location(mod_name, SCRIPT_DIR / filename)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


step4 = _load_script_module("04_carrier_screen.py", "step04_w01_under_test")

_GENCC_HEADER = "gene_symbol\tclassification_title\tmoi_title\tdisease_title\n"
_GENCC_ROWS = [
    # Definitive AR outweighs a Limited AD row
    ("GENEARX", "Definitive", "Autosomal recessive", "Synthetic recessive disorder"),
    ("GENEARX", "Limited", "Autosomal dominant", "Synthetic dominant claim"),
    # Supportive AD (Orphanet-style) does not outweigh Strong AR
    ("GENEARS", "Strong", "Autosomal recessive inheritance", "Synthetic recessive disorder"),
    ("GENEARS", "Supportive", "Autosomal dominant", "Synthetic dominant claim"),
    # Only Limited submissions: the fallback tier gives the MOI
    ("GENELIM", "Limited", "Autosomal dominant", "Synthetic weak claim"),
    # Only Supportive submissions
    ("GENESUP", "Supportive", "Autosomal recessive", "Synthetic weak claim"),
    # A qualifying row with an unknown MOI does not block the fallback
    ("GENEUNK", "Definitive", "Unknown", "Synthetic disorder"),
    ("GENEUNK", "Limited", "Autosomal recessive", "Synthetic disorder"),
    # Moderate counts as qualifying
    ("GENEMOD", "Moderate", "Autosomal dominant", "Synthetic disorder"),
    ("GENEMOD", "Limited", "Autosomal recessive", "Synthetic disorder"),
    # X-linked Definitive with a Supportive AD row: XL
    ("GENEXL", "Definitive", "X-linked recessive", "Synthetic X disorder"),
    ("GENEXL", "Definitive", "X-linked", "Synthetic X disorder"),
    ("GENEXL", "Supportive", "Autosomal dominant", "Synthetic dominant claim"),
    # X-linked and AD both qualifying: roll-up AD, but XL wins on chrX
    ("GENEXMIX", "Strong", "X-linked", "Synthetic X disorder"),
    ("GENEXMIX", "Definitive", "Autosomal dominant", "Synthetic dominant disorder"),
    # Dominant and recessive both qualifying (the ACMG AD genes look like this): AD/AR stays
    ("GENEDUAL", "Definitive", "Autosomal dominant", "Synthetic dominant disorder"),
    ("GENEDUAL", "Strong", "Autosomal recessive", "Synthetic recessive disorder"),
    ("BRCA1", "Definitive", "Autosomal dominant", "Synthetic dominant disorder"),
    ("BRCA1", "Definitive", "Autosomal recessive", "Synthetic recessive disorder"),
    # Disputed and Refuted never count, even as a fallback
    ("GENEDISP", "Disputed Evidence", "Autosomal dominant", "Synthetic disputed claim"),
    ("GENEDISP", "Strong", "Autosomal recessive", "Synthetic recessive disorder"),
    # ACMG SF recessive genes (the roll-up gives AR); MUTYH also carries a Limited AD row
    ("MUTYH", "Definitive", "Autosomal recessive", "Synthetic polyposis"),
    ("MUTYH", "Limited", "Autosomal dominant", "Synthetic dominant claim"),
    ("ATP7B", "Definitive", "Autosomal recessive", "Synthetic copper disorder"),
    ("HFE", "Definitive", "Autosomal recessive", "Synthetic iron disorder"),
]


def _write_gencc(path: Path, rows: list[tuple[str, str, str, str]] = _GENCC_ROWS) -> Path:
    path.write_text(_GENCC_HEADER + "".join("\t".join(r) + "\n" for r in rows), encoding="utf-8")
    return path


@pytest.fixture(scope="module")
def gencc(tmp_path_factory: pytest.TempPathFactory) -> dict[str, dict[str, Any]]:
    return load_gencc_moi(_write_gencc(tmp_path_factory.mktemp("gencc") / "gencc_submissions.tsv"))


# ---------------------------------------------------------------- GenCC roll-up


@pytest.mark.parametrize(
    ("gene", "moi", "mois_raw"),
    [
        ("GENEARX", "AR", "AR"),
        ("GENEARS", "AR", "AR"),
        ("GENELIM", "AD", "AD"),
        ("GENESUP", "AR", "AR"),
        ("GENEUNK", "AR", "AR"),
        ("GENEMOD", "AD", "AD"),
        ("GENEXL", "XL", "XL"),
        ("GENEXMIX", "AD", "AD,XL"),
        ("GENEDUAL", "AD/AR", "AD,AR"),
        ("BRCA1", "AD/AR", "AD,AR"),
        ("GENEDISP", "AR", "AR"),
        ("MUTYH", "AR", "AR"),
    ],
)
def test_gencc_rollup_uses_qualifying_classifications(
    gencc: dict[str, dict[str, Any]], gene: str, moi: str, mois_raw: str
) -> None:
    assert gencc[gene]["moi"] == moi
    assert gencc[gene]["mois_raw"] == mois_raw


def test_gencc_rollup_keeps_diseases_from_every_counted_tier(gencc: dict[str, dict[str, Any]]) -> None:
    # The disease list is unchanged by the fix: it still lists Limited/Supportive diseases
    assert gencc["GENEARX"]["gencc_diseases"] == "Synthetic dominant claim; Synthetic recessive disorder"
    assert "Synthetic disputed claim" not in gencc["GENEDISP"]["gencc_diseases"]


def test_chrx_gene_with_an_xlinked_submission_resolves_xl(gencc: dict[str, dict[str, Any]]) -> None:
    assert resolve_gene_moi(["GENEXMIX"], gencc, "X") == ("GENEXMIX", "XL", "Synthetic X disorder; Synthetic dominant disorder")
    # The chrX rule needs both chrX and an X-linked submission
    assert resolve_gene_moi(["GENEXMIX"], gencc, "1")[1] == "AD"
    assert resolve_gene_moi(["GENEDUAL"], gencc, "X")[1] == "AD/AR"
    assert resolve_gene_moi(["GENEXL"], gencc, "X")[1] == "XL"


def test_bs1_stays_ad_only() -> None:
    row = {"gnomad_af": 0.02, "clinvar_stars": 2, "clndn": "synthetic"}
    assert assess_artifact_or_common({**row, "moi": "AD"})[0] == "LIKELY_ARTIFACT_OR_COMMON"
    assert assess_artifact_or_common({**row, "moi": "AD/AR"}) == ("OK", "")
    assert assess_artifact_or_common({**row, "moi": "AR"}) == ("OK", "")


# ---------------------------------------------------------------- routing, one synthetic VCF per case

_VCF_HEADER = [
    "##fileformat=VCFv4.2",
    '##FILTER=<ID=PASS,Description="All filters passed">',
    '##INFO=<ID=CLNSIG,Number=.,Type=String,Description="ClinVar significance">',
    '##INFO=<ID=CLNSIGCONF,Number=.,Type=String,Description="ClinVar conflicting detail">',
    '##INFO=<ID=CLNREVSTAT,Number=.,Type=String,Description="ClinVar review status">',
    '##INFO=<ID=GENEINFO,Number=1,Type=String,Description="Gene info">',
    '##INFO=<ID=CLNDN,Number=.,Type=String,Description="Disease name">',
    '##INFO=<ID=MC,Number=.,Type=String,Description="Molecular consequence">',
    '##INFO=<ID=RS,Number=.,Type=String,Description="dbSNP id">',
    '##INFO=<ID=DP,Number=1,Type=Integer,Description="Site depth">',
    '##INFO=<ID=MQ,Number=1,Type=Float,Description="Mapping quality">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
    '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">',
    *[f"##contig=<ID={c},length=200000000>" for c in ("1", "6", "X")],
]
_REV2 = "CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts"
_C282Y = ("6", 26092913, "G", "A")  # HFE p.C282Y on GRCh38 (public reference coordinate)
_GT = {"HET": "0/1:30:99:15,15", "HOM": "1/1:30:99:0,30"}


def _write_vcf(path: Path, body: list[str], with_sample: bool) -> Path:
    cols = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO" + ("\tFORMAT\tS1" if with_sample else "")
    raw = path.with_suffix("")
    raw.write_text("\n".join([*_VCF_HEADER, cols, *body]) + "\n", encoding="utf-8")
    pysam.tabix_compress(str(raw), str(path), force=True)
    pysam.tabix_index(str(path), preset="vcf", force=True)
    raw.unlink()
    return path


def _route(tmp_path: Path, gencc: dict[str, dict[str, Any]], variants: list[tuple[tuple[str, int, str, str], str, str, str]]):
    """variants: ((chrom, pos, ref, alt), GENEINFO, CLNSIG, genotype key). Returns (hits by variant_id, buckets)."""
    clinvar_lines, personal_lines = [], []
    for i, ((chrom, pos, ref, alt), geneinfo, clnsig, gt) in enumerate(sorted(variants), 1):
        clinvar_lines.append(
            f"{chrom}\t{pos}\t{i}\t{ref}\t{alt}\t.\t.\tCLNSIG={clnsig};{_REV2};GENEINFO={geneinfo};CLNDN=Synthetic"
        )
        personal_lines.append(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t50\tPASS\t.\tGT:DP:GQ:AD\t{_GT[gt]}")
    clinvar = _write_vcf(tmp_path / "clinvar.vcf.gz", clinvar_lines, with_sample=False)
    personal = _write_vcf(tmp_path / "personal.vcf.gz", personal_lines, with_sample=True)
    index, _, _ = step4.load_clinvar_index(clinvar)
    hits, _ = step4.screen_snp_indels(personal, index, gencc)
    buckets = step4.stratify_hits(hits)
    in_buckets = {
        h["variant_id"]: {name for name, rows in buckets.items() if any(r is h for r in rows)} for h in hits
    }
    return {h["variant_id"]: h for h in hits}, in_buckets


@pytest.mark.parametrize(
    ("variant", "geneinfo", "gt", "moi", "expected"),
    [
        # Single het in an ACMG SF recessive gene: carrier, not a secondary finding
        (("1", 1000, "A", "G"), "MUTYH:4595", "HET", "AR", {"carrier_ar_xl"}),
        (("1", 1000, "A", "G"), "ATP7B:540", "HET", "AR", {"carrier_ar_xl"}),
        # Homozygous in an ACMG SF recessive gene: reportable, and homozygous
        (("1", 1000, "A", "G"), "ATP7B:540", "HOM", "AR", {"incidental_ad_acmg", "hom_hemi_comphet"}),
        # HFE: only a p.C282Y homozygote is a secondary finding
        (_C282Y, "HFE:3077", "HET", "AR", {"carrier_ar_xl"}),
        (_C282Y, "HFE:3077", "HOM", "AR", {"incidental_ad_acmg", "hom_hemi_comphet"}),
        (("6", 26091179, "C", "G"), "HFE:3077", "HOM", "AR", {"hom_hemi_comphet"}),
        # Recessive gene with a Limited AD row: carrier, no longer AD/AR "incidental"
        (("1", 2000, "C", "T"), "GENEARX:1", "HET", "AR", {"carrier_ar_xl"}),
        # Only weak evidence: the fallback tier still routes it
        (("1", 2000, "C", "T"), "GENELIM:2", "HET", "AD", {"incidental_ad_acmg"}),
        # X-linked gene with a Supportive AD row, and an XL+AD gene on chrX: carrier
        (("X", 3000, "G", "A"), "GENEXL:3", "HET", "XL", {"carrier_ar_xl"}),
        (("X", 3000, "G", "A"), "GENEXMIX:4", "HET", "XL", {"carrier_ar_xl"}),
        # An ACMG SF dominant gene with recessive submissions keeps AD/AR and stays a secondary finding
        (("1", 4000, "T", "C"), "BRCA1:672", "HET", "AD/AR", {"incidental_ad_acmg"}),
        # A recessive-only ACMG gene sharing GENEINFO with a dominant ACMG gene is not demoted
        (("1", 5000, "A", "T"), "MUTYH:4595|BRCA1:672", "HET", "AR", {"incidental_ad_acmg", "carrier_ar_xl"}),
    ],
)
def test_routing_per_case(
    tmp_path: Path, gencc: dict[str, dict[str, Any]],
    variant: tuple[str, int, str, str], geneinfo: str, gt: str, moi: str, expected: set[str],
) -> None:
    hits, in_buckets = _route(tmp_path, gencc, [(variant, geneinfo, "Pathogenic", gt)])
    (vid,) = hits
    assert hits[vid]["moi"] == moi
    assert in_buckets[vid] == expected


def test_two_hets_in_acmg_recessive_gene_are_reportable(tmp_path: Path, gencc: dict[str, dict[str, Any]]) -> None:
    hits, in_buckets = _route(tmp_path, gencc, [
        (("1", 1000, "A", "G"), "MUTYH:4595", "Pathogenic", "HET"),
        (("1", 1100, "C", "T"), "MUTYH:4595", "Pathogenic", "HET"),
    ])
    assert all(b == {"incidental_ad_acmg", "hom_hemi_comphet"} for b in in_buckets.values())
    assert not any(h["acmg_sf_biallelic_unmet"] for h in hits.values())


def test_hfe_compound_het_is_not_a_secondary_finding(tmp_path: Path, gencc: dict[str, dict[str, Any]]) -> None:
    _, in_buckets = _route(tmp_path, gencc, [
        (_C282Y, "HFE:3077", "Pathogenic", "HET"),
        (("6", 26091179, "C", "G"), "HFE:3077", "Pathogenic", "HET"),
    ])
    assert all(b == {"hom_hemi_comphet"} for b in in_buckets.values())


def test_acmg_recessive_het_is_carrier_even_if_gencc_says_dominant(tmp_path: Path) -> None:
    # The ACMG SF list wins for its recessive genes, whatever the GenCC roll-up gives
    hits, in_buckets = _route(tmp_path, {"MUTYH": {"moi": "AD/AR", "mois_raw": "AD,AR", "gencc_diseases": ""}},
                              [(("1", 1000, "A", "G"), "MUTYH:4595", "Pathogenic", "HET")])
    assert in_buckets["1-1000-A-G"] == {"carrier_ar_xl"}
    assert hits["1-1000-A-G"]["acmg_sf_biallelic_unmet"] is True


def test_conflicting_het_in_acmg_recessive_gene_carries_the_flag(tmp_path: Path, gencc: dict[str, dict[str, Any]]) -> None:
    hits, in_buckets = _route(tmp_path, gencc, [(
        ("1", 1000, "A", "G"), "MUTYH:4595",
        "Conflicting_classifications_of_pathogenicity;CLNSIGCONF=Pathogenic(2)|Uncertain_significance(1)", "HET",
    )])
    assert in_buckets["1-1000-A-G"] == {"conflicting_plp"}
    assert hits["1-1000-A-G"]["acmg_sf_biallelic_unmet"] is True  # Step 8 reads it for strong conflicting hits


# ---------------------------------------------------------------- Step 8 dominant list


def test_step8_dominant_list_skips_single_het_in_acmg_recessive_gene(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    import test_couple_carrier_screen as t8

    t8._setup_fresh_run(tmp_path)
    enriched = tmp_path / "results/reports/sampleA/carrier_screen_enriched.json"
    data = json.loads(enriched.read_text(encoding="utf-8"))
    data["buckets"]["carrier_ar_xl"] = [
        t8._hit("1-7000-A-G", "MUTYH", "1", acmg_sf=True, acmg_sf_biallelic_unmet=True),
    ]
    enriched.write_text(json.dumps(data), encoding="utf-8")

    monkeypatch.setattr(t8.step8, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(t8.step8, "REFERENCE_DIR", tmp_path / "data" / "reference")
    monkeypatch.setattr(t8.step8, "CachedAnnotationClient", lambda *a, **k: t8.FakeApi(vep={
        "1-1080-C-T": {"impact": "MODERATE", "consequence": "missense_variant", "hgvsp": "p.Syn1X"},
    }))
    monkeypatch.setattr(sys, "argv", ["08", "--male", "sampleA", "--female", "sampleB"])
    t8.step8.main()

    payload = json.loads((tmp_path / "results/reports/couple/couple_carrier_screen.json").read_text(encoding="utf-8"))
    # The ACMG dominant hit stays; the single MUTYH het is a carrier result, not a 50% dominant finding
    assert [(h["partner"], h["gene"]) for h in payload["ad_acmg_hits"]] == [("sampleA", "BRCA1")]


# ---------------------------------------------------------------- GenCC file check


def test_gencc_file_problem_names_each_failure(tmp_path: Path) -> None:
    assert gencc_file_problem(_write_gencc(tmp_path / "good.tsv")) is None
    quoted = tmp_path / "quoted.tsv"
    quoted.write_text('\ufeff"uuid"\t"gene_symbol"\t"classification_title"\t"moi_title"\n', encoding="utf-8")
    assert gencc_file_problem(quoted) is None

    assert "not found" in gencc_file_problem(tmp_path / "absent.tsv")
    empty = tmp_path / "empty.tsv"
    empty.write_text("", encoding="utf-8")
    assert "empty" in gencc_file_problem(empty)
    html = tmp_path / "html.tsv"
    html.write_text("<!DOCTYPE html>\n<html><body>Service unavailable</body></html>\n", encoding="utf-8")
    assert "HTML" in gencc_file_problem(html)
    renamed = tmp_path / "renamed.tsv"
    renamed.write_text("symbol\tclassification_title\tinheritance\n", encoding="utf-8")
    assert "gene_symbol, moi_title" in gencc_file_problem(renamed)


def _run_step4_main(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, gencc_text: str | None) -> None:
    ref_dir = tmp_path / "data" / "reference"
    ref_dir.mkdir(parents=True)
    if gencc_text is not None:
        (ref_dir / "gencc_submissions.tsv").write_text(gencc_text, encoding="utf-8")
    monkeypatch.setattr(step4, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(step4, "REFERENCE_DIR", ref_dir)
    monkeypatch.setattr(sys, "argv", ["04_carrier_screen.py", "--sample", "sample_a"])
    step4.main()


@pytest.mark.parametrize(
    ("gencc_text", "message"),
    [
        ("<!DOCTYPE html>\n<html><head><title>502 Bad Gateway</title></head></html>\n", "looks like an HTML page"),
        ("symbol\tclassification\tinheritance\nGENEA\tDefinitive\tAutosomal recessive\n", "header lacks column(s)"),
        (_GENCC_HEADER + "GENEA\tDefinitive\tAutosomal recessive\tSynthetic\n", "MOI for only 1 genes"),
        (None, "not found"),
    ],
)
def test_step4_exits_1_on_an_unusable_gencc_file(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str],
    gencc_text: str | None, message: str,
) -> None:
    with pytest.raises(SystemExit) as exc:
        _run_step4_main(tmp_path, monkeypatch, gencc_text)
    assert exc.value.code == 1
    err = capsys.readouterr().err
    assert "GenCC file unusable" in err and message in err
    # Nothing is written: the run stops before ClinVar is read
    assert not (tmp_path / "results" / "reports" / "sample_a" / "carrier_screen_raw.json").exists()
