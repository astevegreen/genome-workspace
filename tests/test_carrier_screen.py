"""Synthetic-data tests for Step 4 (scripts/04_carrier_screen.py): call QC, ClinVar indexing,
SNP/indel intersection, bucket stratification, CNV/SV gene overlap, and an end-to-end main() run.

Every VCF here is built in tmp_path from made-up positions and gene symbols; no real genotypes.
"""

from __future__ import annotations

import importlib.util
import json
import shutil
import sys
from pathlib import Path
from typing import Any

import pysam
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


step4 = _load_script_module("04_carrier_screen.py", "step04_carrier_screen_under_test")

_HEADER = [
    "##fileformat=VCFv4.2",
    '##FILTER=<ID=PASS,Description="All filters passed">',
    '##FILTER=<ID=LowQual,Description="Low quality">',
    '##ALT=<ID=DEL,Description="Deletion">',
    '##ALT=<ID=DUP,Description="Duplication">',
    '##ALT=<ID=CNV,Description="Copy number variant">',
    '##INFO=<ID=CLNSIG,Number=.,Type=String,Description="ClinVar significance">',
    '##INFO=<ID=CLNSIGCONF,Number=.,Type=String,Description="ClinVar conflicting detail">',
    '##INFO=<ID=CLNREVSTAT,Number=.,Type=String,Description="ClinVar review status">',
    '##INFO=<ID=GENEINFO,Number=1,Type=String,Description="Gene info">',
    '##INFO=<ID=CLNDN,Number=.,Type=String,Description="Disease name">',
    '##INFO=<ID=MC,Number=.,Type=String,Description="Molecular consequence">',
    '##INFO=<ID=RS,Number=.,Type=String,Description="dbSNP id">',
    '##INFO=<ID=DP,Number=1,Type=Integer,Description="Site depth">',
    '##INFO=<ID=MQ,Number=1,Type=Float,Description="Mapping quality">',
    '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">',
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
    '##INFO=<ID=SVLEN,Number=.,Type=Integer,Description="SV length">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
    '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">',
    '##FORMAT=<ID=CN,Number=1,Type=Integer,Description="Copy number">',
    '##FORMAT=<ID=QS,Number=1,Type=Float,Description="Quality score">',
    '##FORMAT=<ID=FT,Number=1,Type=String,Description="Sample filter">',
    '##FORMAT=<ID=PR,Number=.,Type=Integer,Description="Paired reads">',
    '##FORMAT=<ID=SR,Number=.,Type=Integer,Description="Split reads">',
]
_CONTIGS = ("1", "2", "3", "X", "MT", "GL000220.1")


def _write_vcf(path: Path, body: list[str], with_sample: bool = True, extra_head: tuple[str, ...] = ()) -> Path:
    head = [*_HEADER, *extra_head]
    head += [f"##contig=<ID={c},length=100000000>" for c in _CONTIGS]
    cols = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
    head.append(cols + ("\tFORMAT\tS1" if with_sample else ""))
    raw = path.with_suffix("")
    raw.write_text("\n".join(head + body) + "\n", encoding="utf-8")
    pysam.tabix_compress(str(raw), str(path), force=True)
    pysam.tabix_index(str(path), preset="vcf", force=True)
    raw.unlink()
    return path


def _single_record(tmp_path: Path, line: str) -> Any:
    vcf = _write_vcf(tmp_path / "one.vcf.gz", [line])
    with pysam.VariantFile(str(vcf)) as vf:
        return next(iter(vf))


# ---------------------------------------------------------------- evaluate_personal_call

@pytest.mark.parametrize(
    ("line", "zygosity", "tier", "notes"),
    [
        ("1\t1000\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ:AD\t0/1:30:99:15,15", "HET", "HIGH", "OK"),
        ("1\t1000\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ:AD\t1/1:30:99:0,30", "HOM_ALT", "HIGH", "OK"),
        ("X\t1000\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ:AD\t1:8:50:0,8", "HEMI_ALT", "HIGH", "OK"),
        ("1\t1000\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ:AD\t0/1:8:99:4,4", "HET", "MODERATE", "DP=8<10"),
        ("X\t1000\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ:AD\t1:5:50:0,5", "HEMI_ALT", "LOW_CONFIDENCE", "DP=5<6"),
        ("1\t1000\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ:AD\t0/1:30:99:27,3", "HET", "LOW_CONFIDENCE", "AB=0.1"),
        ("1\t1000\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ:AD\t0/1:30:99:6,24", "HET", "MODERATE", "AB=0.8"),
        ("1\t1000\t.\tA\tG\t50\tLowQual\t.\tGT:DP:GQ:AD\t0/1:30:99:15,15", "HET", "LOW_CONFIDENCE", "FILTER=LowQual"),
        ("1\t1000\t.\tA\tG\t50\tPASS\t.\tGT:DP:AD\t0/1:30:15,15", "HET", "MODERATE", "GQ=None<20"),
        ("1\t1000\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ:AD\t1/1:30:99:6,24", "HOM_ALT", "MODERATE", "AB=0.8"),
        ("1\t1000\t.\tA\tG\t.\tPASS\t.\tGT:DP:GQ\t./.:30:99", "OTHER(./.)", "HIGH", "OK"),
    ],
)
def test_evaluate_personal_call_zygosity_and_qc_tier(tmp_path: Path, line: str, zygosity: str, tier: str, notes: str) -> None:
    qc = step4.evaluate_personal_call(_single_record(tmp_path, line))
    assert qc["zygosity"] == zygosity
    assert qc["qc_tier"] == tier
    assert notes in qc["qc_notes"]


def test_evaluate_personal_call_fields_and_info_dp_fallback(tmp_path: Path) -> None:
    rec = _single_record(tmp_path, "1\t1000\t.\tA\tG\t47.26\tPASS\tDP=25;MQ=60.0\tGT:GQ:AD\t0/1:99:10,15")
    qc = step4.evaluate_personal_call(rec)
    assert qc["dp"] == 25  # falls back to INFO/DP when FORMAT/DP is absent
    assert qc["gt"] == "0/1"
    assert qc["filter"] == "PASS"
    assert qc["qual"] == 47.3
    assert (qc["ad_ref"], qc["ad_alt"], qc["ab"]) == (10, 15, 0.6)
    assert qc["mq"] == 60.0
    assert qc["qc_tier"] == "HIGH"

    no_qual = step4.evaluate_personal_call(_single_record(tmp_path, "1\t1000\t.\tA\tG\t.\tPASS\t.\tGT\t0/1"))
    assert no_qual["qual"] is None
    assert no_qual["ab"] is None
    assert no_qual["qc_tier"] == "MODERATE"  # DP and GQ missing


@pytest.mark.xfail(
    reason="Allele balance always uses AD[1]; a 0/2 call at an unsplit multi-allelic site is scored against "
    "the wrong ALT. Inputs are bcftools-normalized (split), so this is latent; changing it would change "
    "reported QC tiers, so it is left for the owner.",
    strict=True,
)
def test_evaluate_personal_call_allele_balance_uses_called_alt(tmp_path: Path) -> None:
    rec = _single_record(tmp_path, "1\t1000\t.\tA\tG,T\t50\tPASS\t.\tGT:DP:GQ:AD\t0/2:30:99:15,0,15")
    qc = step4.evaluate_personal_call(rec)
    assert qc["ab"] == 0.5


# ---------------------------------------------------------------- load_clinvar_index

_REV2 = "CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts"
_REV1 = "CLNREVSTAT=criteria_provided,_single_submitter"
_REV0 = "CLNREVSTAT=no_assertion_criteria_provided"


def _clinvar_body() -> list[str]:
    return [
        f"1\t1000\t1001\tA\tG\t.\t.\tCLNSIG=Pathogenic;{_REV2};GENEINFO=GENEA:111|GENEB:222;"
        "CLNDN=Synthetic_disorder_A;MC=SO:0001587|nonsense;RS=123",
        f"1\t1500\t1002\tG\tC\t.\t.\tCLNSIG=Likely_pathogenic;{_REV1};GENEINFO=GENEA:111",
        f"1\t2000\t1003\tC\tT\t.\t.\tCLNSIG=Benign;{_REV2};GENEINFO=GENEA:111",
        f"1\t3000\t1004\tG\tA\t.\t.\tCLNSIG=Conflicting_classifications_of_pathogenicity;"
        f"CLNSIGCONF=Pathogenic(2)|Uncertain_significance(1);{_REV1};GENEINFO=GENEH:8",
        f"1\t4000\t1005\tT\tC\t.\t.\tCLNSIG=drug_response;{_REV1};GENEINFO=GENEI:9",
        f"1\t5000\t1006\tA\tT\t.\t.\tCLNSIG=Likely_pathogenic;{_REV0};GENEINFO=GENEC:3",
        # Same allele twice: the higher-priority category wins regardless of order
        f"1\t6000\t1007\tA\tG\t.\t.\tCLNSIG=risk_factor;{_REV2};GENEINFO=GENEE:5",
        f"1\t6000\t1008\tA\tG\t.\t.\tCLNSIG=Pathogenic;{_REV1};GENEINFO=GENEE:5",
        # Same allele twice, same category: more stars wins, and a later weaker entry does not replace it
        f"1\t7000\t1009\tC\tA\t.\t.\tCLNSIG=Pathogenic;{_REV2};GENEINFO=GENEF:6",
        f"1\t7000\t1010\tC\tA\t.\t.\tCLNSIG=Likely_pathogenic;{_REV1};GENEINFO=GENEF:6",
        f"1\t8000\t1011\tA\tG,T\t.\t.\tCLNSIG=Pathogenic;{_REV1};GENEINFO=GENEG:7",
        f"GL000220.1\t100\t1012\tA\tG\t.\t.\tCLNSIG=Pathogenic;{_REV2};GENEINFO=GENEZ:1",
    ]


def test_load_clinvar_index_categories_ranking_and_gene_intervals(tmp_path: Path) -> None:
    clinvar = _write_vcf(tmp_path / "clinvar.vcf.gz", _clinvar_body(), with_sample=False)
    index, intervals, plp_genes = step4.load_clinvar_index(clinvar, tmp_path / "absent_custom.vcf.gz")

    first = index[("1", 1000, "A", "G")]
    assert first["clinvar_category"] == "PLP"
    assert first["clinvar_stars"] == 2
    assert first["genes"] == ["GENEA", "GENEB"]
    assert first["gene_primary"] == "GENEA"
    assert first["rsid_clinvar"] == "rs123"
    assert first["clinvar_id"] == "1001"
    assert first["clndn"] == "Synthetic_disorder_A"

    assert ("1", 2000, "C", "T") not in index  # Benign is not indexed
    assert index[("1", 3000, "G", "A")]["clinvar_category"] == "CONFLICTING_PLP"
    assert index[("1", 4000, "T", "C")]["clinvar_category"] == "RISK_OR_DRUG"
    assert index[("1", 5000, "A", "T")]["clinvar_stars"] == 0
    assert index[("1", 6000, "A", "G")]["clinvar_id"] == "1008"
    assert index[("1", 7000, "C", "A")]["clinvar_id"] == "1009"
    assert ("1", 8000, "A", "G") in index and ("1", 8000, "A", "T") in index
    assert not any(k[0] == "GL000220.1" for k in index)

    # P/LP >=1 star only; 0-star GENEC and non-PLP genes excluded
    assert plp_genes == ["GENEA", "GENEB", "GENEE", "GENEF", "GENEG"]
    assert intervals["1"] == sorted([
        (1000, 1500, "GENEA", 2),
        (1000, 1000, "GENEB", 1),
        (6000, 6000, "GENEE", 1),
        (7000, 7000, "GENEF", 2),
        (8000, 8000, "GENEG", 1),
    ])


def test_load_clinvar_index_merges_custom_panel(tmp_path: Path) -> None:
    clinvar = _write_vcf(tmp_path / "clinvar.vcf.gz", _clinvar_body(), with_sample=False)
    custom = _write_vcf(tmp_path / "custom.vcf.gz", [
        # Custom entry for an allele already indexed as RISK_OR_DRUG upgrades it to PLP
        "1\t4000\tcustom2\tT\tC\t.\t.\tGENEINFO=GENEI:9",
        "1\t9000\tcustom1\tG\tA\t.\t.\tGENEINFO=GENED:4",
    ], with_sample=False)
    index, intervals, plp_genes = step4.load_clinvar_index(clinvar, custom)

    custom_hit = index[("1", 9000, "G", "A")]
    assert custom_hit["clinvar_category"] == "PLP"
    assert custom_hit["clnsig"] == "Pathogenic"
    assert custom_hit["clnrevstat"] == "custom_clinical_panel"
    assert custom_hit["clinvar_stars"] == 2
    assert index[("1", 4000, "T", "C")]["clinvar_id"] == "custom2"
    assert {"GENED", "GENEI"} <= set(plp_genes)
    assert (9000, 9000, "GENED", 1) in intervals["1"]


# ---------------------------------------------------------------- screen_snp_indels

def _personal_body() -> list[str]:
    fmt = "GT:DP:GQ:AD"
    return [
        f"1\t1000\t.\tA\tG\t50\tPASS\t.\t{fmt}\t0/1:30:99:15,15",
        f"1\t2000\t.\tC\tT\t50\tPASS\t.\t{fmt}\t0/1:30:99:15,15",   # Benign in ClinVar: not a hit
        f"1\t4000\trs999\tT\tC\t50\tPASS\t.\t{fmt}\t1/1:30:99:0,30",
        f"1\t7500\t.\tG\tT\t50\tPASS\t.\t{fmt}\t0/1:30:99:15,15",   # not in ClinVar
        f"1\t8000\t.\tA\tG,T\t50\tPASS\t.\tGT:DP:GQ:AD\t0/2:30:99:15,0,15",
        f"1\t9999\t.\tA\tC\t50\tPASS\t.\t{fmt}\t0/0:30:99:30,0",    # reference call
    ]


def test_screen_snp_indels_matches_present_alleles(tmp_path: Path) -> None:
    clinvar = _write_vcf(tmp_path / "clinvar.vcf.gz", _clinvar_body(), with_sample=False)
    personal = _write_vcf(tmp_path / "personal.vcf.gz", _personal_body())
    index, _, _ = step4.load_clinvar_index(clinvar)
    gencc = {"GENEB": {"moi": "AR", "gencc_diseases": "Synthetic recessive disorder"}}

    hits, stats = step4.screen_snp_indels(personal, index, gencc)

    assert stats == {"total_variant_records": 6, "non_ref_calls": 5}
    by_vid = {h["variant_id"]: h for h in hits}
    assert set(by_vid) == {"1-1000-A-G", "1-4000-T-C", "1-8000-A-T"}

    h = by_vid["1-1000-A-G"]
    assert h["gene"] == "GENEB"  # first gene with a curated MOI wins over GENEINFO order
    assert h["moi"] == "AR"
    assert h["gencc_diseases"] == "Synthetic recessive disorder"
    assert h["all_genes"] == "GENEA,GENEB"
    assert h["acmg_sf"] is False
    assert h["rsid"] == "rs123"  # falls back to ClinVar RS when the call has no ID
    assert h["zygosity"] == "HET" and h["qc_tier"] == "HIGH"

    assert by_vid["1-4000-T-C"]["rsid"] == "rs999"
    assert by_vid["1-4000-T-C"]["clinvar_category"] == "RISK_OR_DRUG"
    assert by_vid["1-8000-A-T"]["alt"] == "T"


def test_screen_snp_indels_flags_acmg_genes(tmp_path: Path) -> None:
    clinvar = _write_vcf(tmp_path / "clinvar.vcf.gz", [
        f"1\t1000\t1\tA\tG\t.\t.\tCLNSIG=Pathogenic;{_REV2};GENEINFO=BRCA1:672",
    ], with_sample=False)
    personal = _write_vcf(tmp_path / "personal.vcf.gz", ["1\t1000\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ:AD\t0/1:30:99:15,15"])
    index, _, _ = step4.load_clinvar_index(clinvar)
    hits, _ = step4.screen_snp_indels(personal, index, {})
    assert len(hits) == 1
    assert hits[0]["acmg_sf"] is True
    assert hits[0]["acmg_sf_version"] == step4.ACMG_SF_VERSION


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="bcftools not installed")
def test_screen_snp_indels_bcftools_prefilter_gives_same_hits(tmp_path: Path) -> None:
    clinvar = _write_vcf(tmp_path / "clinvar.vcf.gz", _clinvar_body(), with_sample=False)
    personal = _write_vcf(tmp_path / "personal.vcf.gz", _personal_body())
    index, _, _ = step4.load_clinvar_index(clinvar)

    full, _ = step4.screen_snp_indels(personal, index, {})
    pre, _ = step4.screen_snp_indels(personal, index, {}, targets_vcf=clinvar)
    assert sorted(h["variant_id"] for h in pre) == sorted(h["variant_id"] for h in full)


# ---------------------------------------------------------------- stratify_hits

def _hit(gene: str, zygosity: str, moi: str, pos: int, category: str = "PLP", acmg: bool = False,
         stars: int = 2, tier: str = "HIGH", chrom: str = "1") -> dict[str, Any]:
    return {
        "gene": gene, "zygosity": zygosity, "moi": moi, "chrom": chrom, "pos": pos,
        "clinvar_category": category, "acmg_sf": acmg, "clinvar_stars": stars, "qc_tier": tier,
    }


def _positions(rows: list[dict[str, Any]]) -> list[int]:
    return [r["pos"] for r in rows]


def test_stratify_hits_routes_each_hit_to_its_buckets() -> None:
    hits = [
        _hit("GENEAD", "HET", "AD", 1),
        _hit("BRCA1", "HET", "AR", 2, acmg=True),          # ACMG gene with AR MOI: incidental and carrier
        _hit("GENEAR", "HET", "AR", 3),
        _hit("GENECH", "HET", "AR", 4),                    # two hets in one gene: potential comp-het
        _hit("GENECH", "HET", "AR", 5),
        _hit("GENEHOM", "HOM_ALT", "AR", 6),
        _hit("GENEXL", "HEMI_ALT", "XL", 7, chrom="X"),
        _hit("GENEXC", "HET", "XL", 8, chrom="X"),
        _hit("GENEUNK", "HET", "UNKNOWN", 9),
        _hit("", "HET", "UNKNOWN", 10),                    # no gene: never paired for comp-het
        _hit("", "HET", "UNKNOWN", 11),
        _hit("GENEADH", "HOM_ALT", "AD", 12),              # dominant and homozygous: both buckets
        _hit("GENEMT", "HOM_ALT", "MT", 13, chrom="MT"),
        _hit("GENECF", "HET", "AR", 14, category="CONFLICTING_PLP"),
        _hit("GENERK", "HET", "UNKNOWN", 15, category="RISK_OR_DRUG"),
    ]
    buckets = step4.stratify_hits(hits)

    assert set(buckets) == {
        "incidental_ad_acmg", "hom_hemi_comphet", "carrier_ar_xl",
        "plp_unknown_moi", "conflicting_plp", "risk_or_drug",
    }
    assert sorted(_positions(buckets["incidental_ad_acmg"])) == [1, 2, 12, 13]
    assert sorted(_positions(buckets["hom_hemi_comphet"])) == [4, 5, 6, 7, 12, 13]
    assert sorted(_positions(buckets["carrier_ar_xl"])) == [2, 3, 8]
    assert sorted(_positions(buckets["plp_unknown_moi"])) == [9, 10, 11]
    assert _positions(buckets["conflicting_plp"]) == [14]
    assert _positions(buckets["risk_or_drug"]) == [15]

    comphet = {h["pos"]: h["potential_comphet"] for h in hits if h["clinvar_category"] == "PLP"}
    assert comphet[4] and comphet[5]
    assert not comphet[3] and not comphet[10] and not comphet[11] and not comphet[6]


def test_stratify_hits_sorts_by_stars_then_qc_then_gene() -> None:
    hits = [
        _hit("GENEB", "HET", "AR", 1, stars=1, tier="HIGH"),
        _hit("GENEC", "HET", "AR", 2, stars=2, tier="LOW_CONFIDENCE"),
        _hit("GENEA", "HET", "AR", 3, stars=2, tier="HIGH"),
        _hit("GENED", "HET", "AR", 4, stars=2, tier="HIGH"),
        _hit("GENEE", "HET", "AR", 5, stars=2, tier="MODERATE"),
    ]
    carriers = step4.stratify_hits(hits)["carrier_ar_xl"]
    assert [h["gene"] for h in carriers] == ["GENEA", "GENED", "GENEE", "GENEC", "GENEB"]


def test_stratify_hits_empty() -> None:
    buckets = step4.stratify_hits([])
    assert all(v == [] for v in buckets.values())


# ---------------------------------------------------------------- screen_cnv_sv

_GENE_INTERVALS = {
    "1": [(10_000, 20_000, "GENEA", 3), (50_000, 60_000, "BRCA1", 5)],
    "2": [(2_000_000, 2_100_000, "GENEX", 1)],
    "3": [(2_000_000, 2_100_000, "GENEY", 1)],
}


def _cnv_body() -> list[str]:
    fmt = "GT:CN:QS:FT"
    return [
        f"1\t1000\tCanvas:REF:1:1000-9000\tN\t.\t.\tPASS\tSVTYPE=CNV;END=9000\t{fmt}\t0/0:2:40.0:PASS",
        f"1\t15000\tCanvas:LOSS:1:15000-16000\tN\t<DEL>\t.\tPASS\tSVTYPE=CNV;END=16000\t{fmt}\t0/1:1:41.5:PASS",
        f"1\t17000\tCanvas:GAIN:1:17000-18000\tN\t<DUP>\t.\tLowQual\tSVTYPE=CNV;END=18000\t{fmt}\t0/1:3:5.0:LowQual",
        f"1\t19000\tCanvas:LOH:1:19000-30000\tN\t<CNV>\t.\tPASS\tSVTYPE=LOH;END=30000\t{fmt}\t1/1:2:30.0:PASS",
        f"1\t55000\tCanvas:LOSS:1:55000-56500\tN\t<DEL>\t.\tLowQual\tSVTYPE=CNV;END=56500\t{fmt}\t0/1:1:8.0:LowQual",
        f"1\t70000\tCanvas:LOSS:1:70000-71000\tN\t<DEL>\t.\tPASS\tSVTYPE=CNV;END=71000\t{fmt}\t0/1:1:40.0:PASS",
        f"2\t1000000\tCanvas:LOSS:2:1000000-8000000\tN\t<DEL>\t.\tPASS\tSVTYPE=CNV;END=8000000\t{fmt}\t0/1:1:40.0:PASS",
    ]


def _sv_body() -> list[str]:
    fmt = "GT:PR:SR"
    return [
        f"1\t12000\tMantaDEL:1\tN\t<DEL>\t20\tLowQual\tSVTYPE=DEL;END=12500;SVLEN=-500\t{fmt}\t0/1:5,2:3,1",
        f"1\t18000\tMantaBND:1\tN\tN[2:500[\t60\tPASS\tSVTYPE=BND\t{fmt}\t0/1:10,5:8,4",
        f"1\t18500\tMantaBND:2\tN\tN[GL000220.1_decoy:100[\t60\tPASS\tSVTYPE=BND\t{fmt}\t0/1:10,5:8,4",
        f"1\t55000\tMantaDEL:2\tN\t<DEL>\t99.94\tPASS\tSVTYPE=DEL;END=55500;SVLEN=-500\t{fmt}\t0/1:10,5:8,4",
        f"2\t1500000\tMantaDEL:3\tN\t<DEL>\t80\tPASS\tSVTYPE=DEL;END=7000000;SVLEN=-5500000\t{fmt}\t0/1:10,5:8,4",
        f"3\t1000000\tMantaDUP:1\tN\t<DUP>\t80\tPASS\tSVTYPE=DUP;END=7000000\t{fmt}\t0/1:10,5:8,4",
        f"GL000220.1\t100\tMantaDEL:4\tN\t<DEL>\t80\tPASS\tSVTYPE=DEL;END=500;SVLEN=-400\t{fmt}\t0/1:10,5:8,4",
    ]


def test_screen_cnv_sv_overlaps_flags_and_order(tmp_path: Path) -> None:
    cnv = _write_vcf(tmp_path / "cnv.vcf.gz", _cnv_body())
    sv = _write_vcf(tmp_path / "sv.vcf.gz", _sv_body())
    gencc = {"GENEA": {"moi": "AR"}}

    rows = step4.screen_cnv_sv(cnv, sv, _GENE_INTERVALS, gencc)
    ids = [r["call_id"] for r in rows]

    # REF blocks, non-overlapping calls, non-PASS CNVs off ACMG genes, non-PASS SVs,
    # decoy BNDs and non-primary contigs are dropped
    assert set(ids) == {
        "Canvas:LOSS:1:15000-16000", "Canvas:LOH:1:19000-30000", "Canvas:LOSS:1:55000-56500",
        "Canvas:LOSS:2:1000000-8000000", "MantaBND:1", "MantaDEL:2", "MantaDEL:3", "MantaDUP:1",
    }
    # Non-artifact first, ACMG-gene hits first within that, then source/chrom/start
    assert ids == [
        "Canvas:LOSS:1:55000-56500", "MantaDEL:2",
        "Canvas:LOSS:1:15000-16000", "Canvas:LOSS:2:1000000-8000000", "MantaBND:1", "MantaDEL:3",
        "Canvas:LOH:1:19000-30000", "MantaDUP:1",
    ]
    by_id = dict(zip(ids, rows))

    loss = by_id["Canvas:LOSS:1:15000-16000"]
    assert loss["source"] == "Canvas_CNV"
    assert (loss["start"], loss["end"], loss["length_bp"]) == (15000, 16000, 1000)
    assert loss["cn_or_gt"] == "CN=1"
    assert loss["qual_or_qs"] == 41.5
    assert loss["genes_preview"] == "GENEA"
    assert loss["moi_summary"] == "AR"
    assert loss["acmg_genes"] == ""

    assert by_id["Canvas:LOH:1:19000-30000"]["artifact_flag"] == "LOH_BLOCK"
    assert by_id["Canvas:LOSS:1:55000-56500"]["acmg_genes"] == "BRCA1"
    assert by_id["Canvas:LOSS:1:55000-56500"]["filter"] == "LowQual"

    bnd = by_id["MantaBND:1"]
    assert (bnd["end"], bnd["length_bp"]) == (18001, 1)

    sv_del = by_id["MantaDEL:2"]
    assert sv_del["source"] == "Manta_SV"
    assert sv_del["length_bp"] == 500
    assert sv_del["cn_or_gt"] == "0/1"
    assert sv_del["sample_ft"].startswith("PR=")
    assert sv_del["qual_or_qs"] == 99.9
    assert sv_del["moi_summary"] == "UNKNOWN"

    # >5 Mb DEL backed by a PASS CNV stays OK; an unsupported >5 Mb DUP is flagged
    assert by_id["MantaDEL:3"]["artifact_flag"] == "OK"
    assert by_id["MantaDEL:3"]["length_bp"] == 5_500_000
    assert by_id["MantaDUP:1"]["artifact_flag"] == "LIKELY_ARTIFACT_MEGA_SV_NO_CNV_SUPPORT"
    assert by_id["MantaDUP:1"]["length_bp"] == 6_000_000


def test_screen_cnv_sv_truncates_long_gene_lists(tmp_path: Path) -> None:
    intervals = {"1": [(10_000 + i * 100, 10_050 + i * 100, f"GENE{i:02d}", 1) for i in range(14)]}
    cnv = _write_vcf(tmp_path / "cnv.vcf.gz", [
        "1\t9000\tCanvas:LOSS:1\tN\t<DEL>\t.\tPASS\tSVTYPE=CNV;END=20000\tGT:CN:QS:FT\t0/1:1:40.0:PASS",
    ])
    sv = _write_vcf(tmp_path / "sv.vcf.gz", [])
    rows = step4.screen_cnv_sv(cnv, sv, intervals, {})
    assert len(rows) == 1
    assert rows[0]["n_clinvar_genes"] == 14
    assert rows[0]["genes_preview"].endswith("...")
    assert rows[0]["genes_preview"].count(",") == 11


# ---------------------------------------------------------------- main() end to end

def test_main_end_to_end_writes_buckets_and_summary(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    sample = "synthetic_sample"
    ref_dir = tmp_path / "data" / "reference"
    proc_dir = tmp_path / "data" / "processed" / sample
    ref_dir.mkdir(parents=True)
    proc_dir.mkdir(parents=True)

    _write_vcf(ref_dir / "clinvar_GRCh38.norm.vcf.gz", _clinvar_body(), with_sample=False,
               extra_head=("##fileDate=20260101",))
    (ref_dir / "gencc_submissions.tsv").write_text(
        "gene_symbol\tclassification_title\tmoi_title\tdisease_title\n"
        "GENEB\tDefinitive\tAutosomal recessive\tSynthetic recessive disorder\n",
        encoding="utf-8",
    )
    _write_vcf(proc_dir / "snp_indel.variants.norm.vcf.gz", _personal_body())
    _write_vcf(proc_dir / "cnv.vcf.gz", _cnv_body())
    _write_vcf(proc_dir / "sv.vcf.gz", _sv_body())

    monkeypatch.setattr(step4, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(step4, "REFERENCE_DIR", ref_dir)
    monkeypatch.setattr(step4.shutil, "which", lambda _name: None)  # deterministic full scan
    monkeypatch.setattr(sys, "argv", ["04_carrier_screen.py", "--sample", sample])

    step4.main()

    reports = tmp_path / "results" / "reports" / sample
    assert (tmp_path / "results" / "qc" / sample).is_dir()
    for name in ("incidental_ad_acmg", "hom_hemi_comphet", "carrier_ar_xl",
                 "plp_unknown_moi", "conflicting_plp", "risk_or_drug"):
        assert (reports / f"snp_indel_{name}.tsv").exists()
    assert (reports / "cnv_sv_clinical_overlaps.tsv").exists()

    summary = json.loads((reports / "carrier_screen_raw.json").read_text(encoding="utf-8"))
    assert summary["sample"] == sample
    assert summary["reference_metadata"]["clinvar_date"] == "20260101"
    assert summary["personal_stats"] == {"total_variant_records": 6, "non_ref_calls": 5}
    assert summary["clinvar_plp_genes"] == ["GENEA", "GENEB", "GENEE", "GENEF", "GENEG"]
    assert summary["counts"] == {
        "incidental_ad_acmg": 0, "hom_hemi_comphet": 0, "carrier_ar_xl": 1,
        "plp_unknown_moi": 1, "conflicting_plp": 0, "risk_or_drug": 1,
    }
    assert summary["buckets"]["carrier_ar_xl"][0]["variant_id"] == "1-1000-A-G"
    assert summary["buckets"]["plp_unknown_moi"][0]["variant_id"] == "1-8000-A-T"
    # CNV/SV screening runs against the ClinVar-derived P/LP gene intervals (GENEA..GENEG on chr1)
    assert summary["cnv_sv_total"] == len(summary["cnv_sv_overlaps"])
    assert summary["cnv_sv_non_artifact"] == sum(1 for x in summary["cnv_sv_overlaps"] if x["artifact_flag"] == "OK")
