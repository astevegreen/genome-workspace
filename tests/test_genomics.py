"""Unit tests for core genomics classification, artifact flagging, interval math, and API formatting."""

from __future__ import annotations

import datetime
import importlib.util
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import pysam

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from lib.api_client import CachedAnnotationClient, format_af
from lib.constants import ACMG_SF_GENES, TARGETED_MARKERS
from lib.hla_traits import interpret_hla_associations
from lib.pharmcat import (
    build_outside_calls,
    compare_card_with_pharmcat,
    confirmed_reference_positions,
    cyrius_to_outside,
    hla_to_outside,
    parse_calls_only_tsv,
    parse_phenotype_json,
    render_crosscheck_report,
    write_pharmcat_input,
)
from lib.pgx import (
    interpret_cyp2d6_cyrius,
    interpret_hla_typing,
    interpret_pgx_profile,
    normalize_hla_allele,
    render_pgx_medication_card,
)
from lib.genomics import (
    assess_artifact_or_common,
    classify_clnsig,
    compute_gene_gvcf_coverage,
    derive_apoe_diplotype,
    extract_genes,
    is_strong_conflicting,
    merge_intervals,
    normalize_gt_unphased,
    parse_revstat_stars,
    reciprocal_overlap,
    resolve_gene_moi,
)


def _load_script_module(filename: str, mod_name: str):
    spec = importlib.util.spec_from_file_location(mod_name, SCRIPT_DIR / filename)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_acmg_sf_v33_gene_count_and_additions() -> None:
    assert len(ACMG_SF_GENES) == 84
    for added in ("ABCD1", "CYP27A1", "PLN"):
        assert added in ACMG_SF_GENES


def test_classify_clnsig() -> None:
    assert classify_clnsig("Pathogenic") == "PLP"
    assert classify_clnsig("Pathogenic/Likely_pathogenic") == "PLP"
    assert classify_clnsig("Likely_pathogenic|risk_factor") == "PLP"
    assert classify_clnsig("Conflicting_classifications_of_pathogenicity", "Pathogenic(3)|Uncertain_significance(1)") == "CONFLICTING_PLP"
    assert classify_clnsig("Conflicting_classifications_of_pathogenicity", "Benign(3)|Uncertain_significance(1)") is None
    assert classify_clnsig("drug_response") == "RISK_OR_DRUG"
    assert classify_clnsig("Benign") is None
    assert classify_clnsig(".") is None


def test_parse_revstat_stars() -> None:
    assert parse_revstat_stars("practice_guideline")[1] == 4
    assert parse_revstat_stars("reviewed_by_expert_panel")[1] == 3
    assert parse_revstat_stars("criteria_provided,_multiple_submitters,_no_conflicts")[1] == 2
    assert parse_revstat_stars("criteria_provided,_single_submitter")[1] == 1
    assert parse_revstat_stars("no_assertion_criteria_provided")[1] == 0


def test_extract_genes() -> None:
    assert extract_genes("BRCA1:672|NBR2:10230") == ["BRCA1", "NBR2"]
    assert extract_genes("") == []


def test_is_strong_conflicting() -> None:
    assert is_strong_conflicting({"clnsigconf": "Pathogenic_(18),Uncertain_significance_(1)"}) is True
    assert is_strong_conflicting({"clnsigconf": "Pathogenic_(1),Benign_(5)"}) is False
    assert is_strong_conflicting({"clnsigconf": "Likely_pathogenic_(2),Likely_benign_(2)"}) is True
    assert is_strong_conflicting({"clnsigconf": ""}) is False


def test_assess_artifact_or_common() -> None:
    # Common BA1 polymorphism / sequencing artifact (>= 5% AF)
    flag, reason = assess_artifact_or_common({"gnomad_af": 0.20, "clinvar_stars": 2, "moi": "AD", "clndn": "Example autosomal dominant disorder"})
    assert flag == "LIKELY_ARTIFACT_OR_COMMON"
    assert "BA1" in reason

    # Common benign blood-group trait (0-star)
    flag, reason = assess_artifact_or_common({"gnomad_af": 0.30, "clinvar_stars": 0, "moi": "XL", "clndn": "EXAMPLE BLOOD GROUP SYSTEM"})
    assert flag == "LIKELY_ARTIFACT_OR_COMMON"
    assert "blood-group" in reason.lower()

    # Legacy 0-star somatic entry (> 1% AF)
    flag, reason = assess_artifact_or_common({"gnomad_af": 0.02, "clinvar_stars": 0, "moi": "UNKNOWN", "clndn": "Example carcinoma"})
    assert flag == "LIKELY_ARTIFACT_OR_COMMON"

    # True rare AR carrier (textbook example, 2 stars)
    flag, _ = assess_artifact_or_common({"gnomad_af": 0.001, "clinvar_stars": 2, "moi": "AR", "clndn": "Cystic fibrosis"})
    assert flag == "OK"


def test_interval_math() -> None:
    assert merge_intervals([(10, 20), (15, 30), (40, 50), (50, 60)]) == [(10, 30), (40, 60)]
    assert merge_intervals([]) == []
    assert reciprocal_overlap(0, 100, 0, 100) == 1.0
    assert reciprocal_overlap(0, 100, 50, 150) == 0.5
    assert reciprocal_overlap(0, 100, 200, 300) == 0.0


def test_format_af_distinguishes_absent_vs_error_vs_unqueried() -> None:
    assert format_af(None, "absent") == "absent"
    assert format_af(None, "api_error") == "API error"
    assert format_af(None, "not_applicable") == "N/A (MT)"
    assert format_af(None, None) == "not queried"
    assert format_af(0.0025, "ok") == "0.2500%"
    assert format_af(1e-5, "ok") == "1.00e-05"


def test_targeted_markers_unique_rsids() -> None:
    rsids = [m[2] for m in TARGETED_MARKERS]
    assert len(rsids) == len(set(rsids))
    assert len(TARGETED_MARKERS) >= 30


def test_resolve_gene_moi_multigene_and_chrom_fallback() -> None:
    gencc = {
        "REALGENE": {"moi": "AR", "gencc_diseases": "Test AR disease"},
        "OTHER": {"moi": "UNKNOWN", "gencc_diseases": ""},
    }
    gene, moi, dis = resolve_gene_moi(["READTHROUGH", "REALGENE"], gencc, "1")
    assert gene == "REALGENE"
    assert moi == "AR"
    assert dis == "Test AR disease"

    gene_x, moi_x, _ = resolve_gene_moi(["UNCURATED_X"], gencc, "X")
    assert gene_x == "UNCURATED_X"
    assert moi_x == "XL"

    gene_mt, moi_mt, _ = resolve_gene_moi(["MT-ND1"], gencc, "MT")
    assert gene_mt == "MT-ND1"
    assert moi_mt == "MT"


def test_derive_apoe_diplotype_phased_and_unphased() -> None:
    assert normalize_gt_unphased("1|0") == "0/1"
    assert normalize_gt_unphased("1|1") == "1/1"
    assert derive_apoe_diplotype("0/0 (REF)", "0/0 (REF)").startswith("ε3/ε3")
    assert derive_apoe_diplotype("1|0", "0/0 (REF)") == "ε3/ε4"
    assert derive_apoe_diplotype("0/0", "0|1") == "ε2/ε3"
    assert derive_apoe_diplotype("1|1", "0|0") == "ε4/ε4"
    assert derive_apoe_diplotype("./.", "0/0 (REF)").startswith("Unresolved")


def test_api_cache_ttl_and_refresh(tmp_path: Path) -> None:
    cache_file = tmp_path / "api_cache.json"
    old_date = (datetime.datetime.now(datetime.timezone.utc) - datetime.timedelta(days=400)).isoformat()
    cache_file.write_text(
        json.dumps({
            "_meta": {"created_at": old_date, "updated_at": old_date},
            "gnomad_variants": {"1-100-A-G": {"gnomad_af": 0.001, "gnomad_status": "ok"}},
            "gnomad_genes": {},
            "ensembl_vep": {},
        }),
        encoding="utf-8",
    )
    # Expired (>365 days) -> ignored
    expired_client = CachedAnnotationClient(cache_file, max_age_days=365)
    assert expired_client._cache["gnomad_variants"] == {}

    # Non-expired when max_age_days=500 -> loaded
    fresh_client = CachedAnnotationClient(cache_file, max_age_days=500)
    assert "1-100-A-G" in fresh_client._cache["gnomad_variants"]

    # Explicit refresh=True -> cleared
    refreshed = CachedAnnotationClient(cache_file, max_age_days=500, refresh=True)
    assert refreshed._cache["gnomad_variants"] == {}


def test_evaluate_personal_call_and_stratify_hits() -> None:
    step4 = _load_script_module("04_carrier_screen.py", "step4_mod")

    class FakeFilter:
        def __init__(self, keys: list[str]) -> None:
            self._keys = keys

        def __len__(self) -> int:
            return len(self._keys)

        def keys(self) -> list[str]:
            return self._keys

    def make_rec(gt, dp, gq, ad, flt=None):
        return SimpleNamespace(
            samples={"S1": {"GT": gt, "DP": dp, "GQ": gq, "AD": ad}},
            filter=FakeFilter(flt or []),
            info={"MQ": 60},
            qual=100.0,
        )

    high = step4.evaluate_personal_call(make_rec((0, 1), 30, 99, (15, 15)))
    assert high["zygosity"] == "HET"
    assert high["qc_tier"] == "HIGH"

    hemi = step4.evaluate_personal_call(make_rec((1,), 8, 50, (0, 8)))
    assert hemi["zygosity"] == "HEMI_ALT"
    assert hemi["qc_tier"] == "HIGH"

    low_ab = step4.evaluate_personal_call(make_rec((0, 1), 30, 99, (26, 4)))
    assert low_ab["qc_tier"] == "LOW_CONFIDENCE"

    hits = [
        {
            "clinvar_category": "PLP", "clinvar_stars": 2, "qc_tier": "HIGH",
            "gene": "CFTR", "chrom": "7", "pos": 100, "zygosity": "HET",
            "acmg_sf": False, "moi": "AR",
        },
        {
            "clinvar_category": "PLP", "clinvar_stars": 2, "qc_tier": "HIGH",
            "gene": "CFTR", "chrom": "7", "pos": 200, "zygosity": "HET",
            "acmg_sf": False, "moi": "AR",
        },
        {
            "clinvar_category": "PLP", "clinvar_stars": 3, "qc_tier": "HIGH",
            "gene": "BRCA1", "chrom": "17", "pos": 300, "zygosity": "HET",
            "acmg_sf": True, "moi": "AD",
        },
    ]
    buckets = step4.stratify_hits(hits)
    assert len(buckets["hom_hemi_comphet"]) == 2
    assert all(r["potential_comphet"] for r in buckets["hom_hemi_comphet"])
    assert len(buckets["incidental_ad_acmg"]) == 1
    assert buckets["incidental_ad_acmg"][0]["gene"] == "BRCA1"


def test_compute_gene_gvcf_coverage_and_sex_qc_synthetic_vcf(tmp_path: Path) -> None:
    # Build a tiny bgzipped + tabix-indexed synthetic gVCF
    gvcf_raw = tmp_path / "test.gvcf"
    gvcf_raw.write_text(
        "\n".join([
            "##fileformat=VCFv4.2",
            '##FILTER=<ID=PASS,Description="All filters passed">',
            '##FILTER=<ID=LowQual,Description="Low quality">',
            '##INFO=<ID=END,Number=1,Type=Integer,Description="End position">',
            '##INFO=<ID=MinDP,Number=1,Type=Integer,Description="Minimum DP">',
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
            '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read Depth">',
            '##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="Minimum DP">',
            "##contig=<ID=1,length=10000>",
            "##contig=<ID=X,length=160000000>",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
            # Bases 1..50 (0-based 0..50): PASS, MinDP=20 -> >=10x PASS
            "1\t1\t.\tA\t.\t.\tPASS\tEND=50;MinDP=20\tGT:DP\t0/0:25",
            # Bases 51..75 (0-based 50..75): LowQual, DP=20 -> >=1x only, NOT >=10x PASS
            "1\t51\t.\tC\t.\t.\tLowQual\tEND=75\tGT:DP:MIN_DP\t0/0:20:20",
            # Bases 76..90 (0-based 75..90): PASS, MIN_DP=5 -> >=1x only, NOT >=10x PASS
            "1\t76\t.\tG\t.\t.\tPASS\tEND=90\tGT:DP:MIN_DP\t0/0:15:5",
            # Bases 91..100: uncovered (0x)
            # Non-PAR X het variants for sex QC (female)
            "X\t10000000\t.\tA\tG\t99\tPASS\t.\tGT:DP\t0/1:30",
            "X\t20000000\t.\tC\tT\t99\tPASS\t.\tGT:DP\t0/1:30",
            "X\t30000000\t.\tG\tA\t99\tPASS\t.\tGT:DP\t1/1:30",
        ]) + "\n",
        encoding="utf-8",
    )
    gvcf_gz = tmp_path / "test.gvcf.gz"
    pysam.tabix_compress(str(gvcf_raw), str(gvcf_gz), force=True)
    pysam.tabix_index(str(gvcf_gz), preset="vcf", force=True)

    with pysam.VariantFile(str(gvcf_gz)) as vf:
        cov = compute_gene_gvcf_coverage(vf, "1", [(0, 100)], min_pass_dp=10)
    assert cov["cds_bp"] == 100
    assert cov["pct_ge_10x"] == 50.0
    assert cov["pct_ge_1x"] == 90.0
    assert cov["pct_0x_nocall"] == 10.0

    step8 = _load_script_module("08_couple_carrier_screen.py", "step8_mod")
    sex_res = step8.check_sex_qc(gvcf_gz, "F")
    assert sex_res["inferred_sex"] == "F"
    assert sex_res["concordant"] is True
    assert sex_res["non_par_x_het"] == 2
    assert sex_res["non_par_x_hom_hemi"] == 1


def test_cpic_pgx_medication_card_interpretation() -> None:
    markers = [
        # CYP2C19 *2/*17 -> Intermediate Metabolizer (ACTIONABLE)
        {"rsid": "rs4244285", "status": "VARIANT_PRESENT", "gt": "0/1"},
        {"rsid": "rs4986893", "status": "REF_CONFIRMED", "gt": "0/0 (REF)"},
        {"rsid": "rs28399504", "status": "REF_CONFIRMED", "gt": "0/0 (REF)"},
        {"rsid": "rs12248560", "status": "VARIANT_PRESENT", "gt": "0/1"},
        # SLCO1B1 *1/*5 -> Decreased Function (ACTIONABLE)
        {"rsid": "rs4149056", "status": "VARIANT_PRESENT", "gt": "0/1"},
        # DPYD c.2846A>T het -> AS=1.5 Intermediate Metabolizer (ACTIONABLE)
        {"rsid": "rs3918290", "status": "REF_CONFIRMED", "gt": "0/0 (REF)"},
        {"rsid": "rs55886062", "status": "REF_CONFIRMED", "gt": "0/0 (REF)"},
        {"rsid": "rs67376798", "status": "VARIANT_PRESENT", "gt": "0/1"},
        {"rsid": "rs75017182", "status": "REF_CONFIRMED", "gt": "0/0 (REF)"},
        # TPMT *3B + *3C het -> *1/*3A cis assumption (ACTIONABLE)
        {"rsid": "rs1800462", "status": "REF_CONFIRMED", "gt": "0/0 (REF)"},
        {"rsid": "rs1800460", "status": "VARIANT_PRESENT", "gt": "0/1"},
        {"rsid": "rs1142345", "status": "VARIANT_PRESENT", "gt": "0/1"},
        # CYP3A5 *3/*3 -> Non-Expressor (NORMAL standard tacrolimus dose)
        {"rsid": "rs776746", "status": "VARIANT_PRESENT", "gt": "1/1"},
        # CYP2D6 *4 negative -> PARTIAL
        {"rsid": "rs3892097", "status": "REF_CONFIRMED", "gt": "0/0 (REF)"},
    ]
    entries = {e["gene"]: e for e in interpret_pgx_profile(markers)}
    assert entries["CYP2C19"]["tier"] == "ACTIONABLE"
    assert "Intermediate" in entries["CYP2C19"]["phenotype"]
    assert entries["SLCO1B1"]["tier"] == "ACTIONABLE"
    assert "AS=1.5" in entries["DPYD"]["phenotype"]
    assert "*1/*3A" in entries["TPMT"]["diplotype"]
    assert entries["CYP3A5"]["diplotype"] == "*3/*3"
    assert entries["CYP2D6"]["tier"] == "PARTIAL"

    card_md = render_pgx_medication_card("test", {"run_date": "2026-11-20"}, list(entries.values()))
    assert "Personal Pharmacogenomics (PGx) Medication Card" in card_md
    assert "[ACTIONABLE]" in card_md


def test_prs_weight_orientation_and_exact_scoring(tmp_path: Path) -> None:
    step9 = _load_script_module("09_polygenic_risk.py", "step9_mod")

    # Effect allele == ALT: dosage(ALT) * w
    assert step9.orient_weight_to_alt("G", "A", 0.5, "A", "G") == (0.5, 0.0)
    # Effect allele == REF: 2*w + dosage(ALT)*(-w)
    assert step9.orient_weight_to_alt("A", "G", 0.5, "A", "G") == (-0.5, 1.0)
    # Incompatible alleles -> None
    assert step9.orient_weight_to_alt("T", "C", 0.5, "A", "G") is None

    # Empirical percentile
    assert step9.compute_empirical_percentile(5.0, [1.0, 2.0, 3.0, 4.0, 6.0]) == 80.0
    assert step9.risk_tier_from_percentile(96.0).startswith("High")

    # End-to-end exact raw score verification across 3 SNPs:
    # SNP1: 1:100 A>G, eff=G (ALT), w=+1.0, personal=0/1 -> contributes 1 * 1.0 = +1.0
    # SNP2: 1:200 C>T, eff=C (REF), w=+2.0, personal=0/1 -> contributes 1 * 2.0 = +2.0 (offset 4.0 + 1*(-2.0) = 2.0)
    # SNP3: 1:300 G>A, eff=G (REF), w=+0.5, personal=0/0 (absent from VCF) -> contributes 2 * 0.5 = +1.0
    # Expected exact raw score = 1.0 + 2.0 + 1.0 = 4.0
    vcf_raw = tmp_path / "p.vcf"
    vcf_raw.write_text(
        "\n".join([
            "##fileformat=VCFv4.2",
            '##FILTER=<ID=PASS,Description="All filters passed">',
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
            "##contig=<ID=1,length=10000>",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
            "1\t100\t.\tA\tG\t99\tPASS\t.\tGT\t0/1",
            "1\t200\t.\tC\tT\t99\tPASS\t.\tGT\t0/1",
        ]) + "\n",
        encoding="utf-8",
    )
    vcf_gz = tmp_path / "p.vcf.gz"
    pysam.tabix_compress(str(vcf_raw), str(vcf_gz), force=True)
    pysam.tabix_index(str(vcf_gz), preset="vcf", force=True)

    score_tsv = tmp_path / "scores.tsv"
    score_tsv.write_text(
        "ID\tALT\tPGS_TEST\n"
        "1:100:A:G\tG\t1.0\n"
        "1:200:C:T\tT\t-2.0\n"
        "1:300:G:A\tA\t-0.5\n",
        encoding="utf-8",
    )
    dists = {"scores": {"PGS_TEST": {"ref_offset": 4.0 + 1.0}}}
    raw_scores, hits = step9.score_personal_wgs(vcf_gz, score_tsv, dists)
    assert abs(raw_scores["PGS_TEST"] - 4.0) < 1e-9
    assert hits["PGS_TEST"] == 2


def test_cyp2d6_cyrius_interpretation_and_bam_helpers() -> None:
    # CPIC 2019 consensus CYP2D6 star-allele / CNV / hybrid activity scoring
    im = interpret_cyp2d6_cyrius("*1/*4", "PASS")
    assert im["activity_score"] == 1.0
    assert "Intermediate Metabolizer" in im["phenotype"]
    assert im["tier"] == "ACTIONABLE"

    pm = interpret_cyp2d6_cyrius("*4/*5", "PASS")
    assert pm["activity_score"] == 0.0
    assert "Poor Metabolizer" in pm["phenotype"]

    um = interpret_cyp2d6_cyrius("*1/*2x2", "PASS")
    assert um["activity_score"] == 3.0
    assert "Ultrarapid Metabolizer" in um["phenotype"]

    nm = interpret_cyp2d6_cyrius("*1/*2", "PASS")
    assert nm["activity_score"] == 2.0
    assert nm["tier"] == "NORMAL"

    hybrid = interpret_cyp2d6_cyrius("*1/*68+*4", "PASS")
    assert hybrid["activity_score"] == 1.0
    assert "Intermediate Metabolizer" in hybrid["phenotype"]

    # Step 10 repeat-expansion and SV depth classification helpers
    step10 = _load_script_module("10_bam_blind_spots.py", "step10_mod")
    assert step10.classify_repeat_size("FMR1", "29/31") == ("NORMAL", 31)
    assert step10.classify_repeat_size("FMR1", "30/50") == ("INTERMEDIATE_GRAY_ZONE", 50)
    assert step10.classify_repeat_size("FMR1", "30/75") == ("PREMUTATION", 75)
    assert step10.classify_repeat_size("FMR1", "30/250") == ("FULL_MUTATION", 250)
    assert step10.classify_repeat_size("HTT", "17/21") == ("NORMAL", 21)
    assert step10.classify_repeat_size("HTT", "17/42") == ("EXPANDED_PATHOGENIC_RANGE", 42)

    assert step10.classify_sv_bam_support("DEL", 0.02, 55.0, 20, 15) == "DEPTH_SUPPORTS_HOM_DEL"
    assert step10.classify_sv_bam_support("DEL", 0.51, 55.0, 12, 10) == "DEPTH_SUPPORTS_HET_DEL"
    assert step10.classify_sv_bam_support("DEL", 0.98, 55.0, 4, 2) == "NO_DEPTH_DROP_LIKELY_ARTIFACT_OR_REPEAT"
    assert step10.classify_sv_bam_support("DUP", 1.48, 55.0, 10, 8) == "DEPTH_SUPPORTS_DUP_GAIN"
    assert step10.classify_sv_bam_support("DUP", 1.01, 55.0, 5, 3) == "NO_DEPTH_GAIN_LIKELY_ARTIFACT_OR_REPEAT"


def _g6pd_mt_markers(overrides: dict[str, tuple[str, str, float | None]]) -> list[dict]:
    rsids = [
        "rs1050828", "rs1050829", "rs137852328", "rs76723693", "rs5030868", "rs72554665", "rs72554664",
        "rs267606617", "rs267606619", "rs267606618",
    ]
    rows = []
    for rs in rsids:
        status, gt, ab = overrides.get(rs, ("REF_CONFIRMED", "0/0 (REF)", None))
        rows.append({"rsid": rs, "status": status, "gt": gt, "ab": ab})
    return rows


def test_g6pd_mt_rnr1_interpretation_is_sex_and_ploidy_aware() -> None:
    a_minus = {
        "rs1050828": ("VARIANT_PRESENT", "1", None),   # haploid male X call
        "rs1050829": ("VARIANT_PRESENT", "1", None),
    }
    male = {e["gene"]: e for e in interpret_pgx_profile(_g6pd_mt_markers(a_minus), sex="M")}
    assert male["G6PD"]["phenotype"] == "Deficient"
    assert male["G6PD"]["tier"] == "ACTIONABLE"
    assert male["G6PD"]["diplotype"].startswith("A- (c.202A)")
    assert male["MT-RNR1"]["tier"] == "NORMAL"

    het = {"rs1050828": ("VARIANT_PRESENT", "0/1", 0.5), "rs1050829": ("VARIANT_PRESENT", "0/1", 0.5)}
    female = {e["gene"]: e for e in interpret_pgx_profile(_g6pd_mt_markers(het), sex="F")}
    assert female["G6PD"]["phenotype"].startswith("Variable")
    assert female["G6PD"]["diplotype"] == "A- (c.202A)/B (reference)"

    # c.376A>G alone (G6PD A) is non-deficient
    g6pd_a = {"rs1050829": ("VARIANT_PRESENT", "1/1", 1.0)}
    a_only = {e["gene"]: e for e in interpret_pgx_profile(_g6pd_mt_markers(g6pd_a), sex="F")}
    assert a_only["G6PD"]["phenotype"] == "Normal"
    assert a_only["G6PD"]["diplotype"] == "A (c.376G)/A (c.376G)"

    mt = {"rs267606617": ("VARIANT_PRESENT", "0/1", 0.35)}
    mt_res = {e["gene"]: e for e in interpret_pgx_profile(_g6pd_mt_markers(mt), sex="F")}
    assert mt_res["MT-RNR1"]["tier"] == "ACTIONABLE"
    assert "m.1555A>G (heteroplasmic, AF=0.35)" in mt_res["MT-RNR1"]["diplotype"]

    # Missing coverage -> INCOMPLETE; markers absent entirely (old TSV) -> no entry
    lowcov = {"rs5030868": ("NOT_COVERED", "./.", None)}
    inc = {e["gene"]: e for e in interpret_pgx_profile(_g6pd_mt_markers(lowcov), sex="M")}
    assert inc["G6PD"]["tier"] == "INCOMPLETE"
    assert "G6PD" not in {e["gene"] for e in interpret_pgx_profile([], sex="M")}

    # Low-depth REF: hemizygous male X at >= 6x is callable; female at 6x is not
    shallow = _g6pd_mt_markers({})
    for row in shallow:
        if row["rsid"] == "rs1050828":
            row.update(status="REF_LOW_DP", dp=6)
    male_ok = {e["gene"]: e for e in interpret_pgx_profile(shallow, sex="M")}
    assert male_ok["G6PD"]["phenotype"] == "Normal"
    female_shallow = {e["gene"]: e for e in interpret_pgx_profile(shallow, sex="F")}
    assert female_shallow["G6PD"]["tier"] == "INCOMPLETE"


def test_hla_t1k_parsing_and_cpic_risk_alleles(tmp_path: Path) -> None:
    assert normalize_hla_allele("HLA-B*57:01:01") == "HLA-B*57:01"
    assert normalize_hla_allele("B*58:01") == "HLA-B*58:01"
    assert normalize_hla_allele("HLA-A*24:09N") == "HLA-A*24:09N"  # a null allele keeps its N (W-03)
    assert normalize_hla_allele("HLA-A*02") is None
    assert normalize_hla_allele(".") is None

    step10 = _load_script_module("10_bam_blind_spots.py", "step10_hla_mod")
    tsv = tmp_path / "s_genotype.tsv"
    tsv.write_text(
        "HLA-A\t2\tHLA-A*02:01\t40.1\t60\tHLA-A*31:01\t35.2\t55\t.\n"
        "HLA-B\t2\tHLA-B*57:01\t30.0\t48\tHLA-B*07:02\t28.0\t0\t.\n"
        "HLA-C\t1\tHLA-C*07:02\t50.0\t60\t.\t0\t-1\t.\n",
        encoding="utf-8",
    )
    parsed = step10.parse_t1k_genotype(tsv)
    assert parsed["genotypes"]["HLA-A"] == ["HLA-A*02:01", "HLA-A*31:01"]
    assert parsed["genotypes"]["HLA-B"] == ["HLA-B*57:01"]  # quality 0 allele dropped
    assert parsed["genotypes"]["HLA-C"] == ["HLA-C*07:02"]

    entries = {e["gene"]: e for e in interpret_hla_typing({"status": "OK", **parsed})}
    assert entries["HLA-A"]["tier"] == "ACTIONABLE"
    assert "A*31:01" in entries["HLA-A"]["phenotype"]
    assert entries["HLA-B"]["tier"] == "ACTIONABLE"
    assert "Abacavir" in entries["HLA-B"]["drugs"]

    negative = interpret_hla_typing({"status": "OK", "genotypes": {"HLA-A": ["A*01:01", "A*02:01"], "HLA-B": []}})
    by_gene = {e["gene"]: e for e in negative}
    assert by_gene["HLA-A"]["tier"] == "NORMAL"
    assert by_gene["HLA-B"]["tier"] == "INCOMPLETE"
    assert interpret_hla_typing({"status": "TOOL_NOT_FOUND"}) == []

    card = render_pgx_medication_card("t", {"run_date": "2026-11-24"}, list(entries.values()))
    assert "BAM-typed via T1K" in card


def test_hla_tied_candidates_and_low_quality(tmp_path: Path) -> None:
    step10 = _load_script_module("10_bam_blind_spots.py", "step10_hla_tie_mod")
    tsv = tmp_path / "s_genotype.tsv"
    tsv.write_text(
        "HLA-A\t2\tHLA-A*01:01\t30.0\t20\tHLA-A*11:99\t5.0\t1\t.\n"
        "HLA-B\t2\tHLA-B*08:01\t20.0\t12\tHLA-B*57:03,HLA-B*57:01\t13.6\t8\t.\n",
        encoding="utf-8",
    )
    parsed = step10.parse_t1k_genotype(tsv)
    assert parsed["qualities"]["HLA-A"] == [20.0, 1.0]
    entries = {e["gene"]: e for e in interpret_hla_typing({"status": "OK", **parsed})}

    # A risk allele inside a tie must not read as negative
    assert entries["HLA-B"]["tier"] == "ACTIONABLE"
    assert "possible B*57:01 (tied call)" in entries["HLA-B"]["phenotype"]
    assert "B*57:03 (tie: B*57:01)" in entries["HLA-B"]["diplotype"]

    # A quality-1 allele is flagged, not silently trusted
    assert entries["HLA-A"]["tier"] == "NORMAL"
    assert entries["HLA-A"]["diplotype"].startswith("A*01:01/A*11:99?")
    assert "A*11:99 is a low-confidence call" in entries["HLA-A"]["guidance"]
    assert "standard prescribing" not in entries["HLA-A"]["guidance"]

    # Results saved before qualities existed still interpret
    old = interpret_hla_typing({"status": "OK", "genotypes": parsed["genotypes"]})
    assert {e["gene"]: e for e in old}["HLA-B"]["tier"] == "ACTIONABLE"


def _hla(genotypes: dict[str, list[str]], qualities: dict[str, list[float]] | None = None) -> dict:
    return {"status": "OK", "genotypes": genotypes, "qualities": qualities or {}}


def test_celiac_hla_dq2_dq8() -> None:
    by_trait = lambda h: {e["trait"].split(" ")[0]: e for e in interpret_hla_associations(h)}  # noqa: E731

    # DQ2.5 in trans (alpha and beta chains on different haplotypes) still counts
    dq25 = by_trait(_hla({"HLA-DQA1": ["DQA1*05:05", "DQA1*02:01"], "HLA-DQB1": ["DQB1*02:01", "DQB1*04:02"], "HLA-B": ["B*44:02", "B*13:02"]}))
    assert dq25["Celiac"]["tier"] == "PRESENT"
    assert dq25["Celiac"]["result"] == "Carries DQ2.5"
    assert "highest-risk" not in dq25["Celiac"]["meaning"]

    # Two DQB1*02 copies (homozygous call, or DQ2.5 with DQ2.2) get the dose note
    homo = by_trait(_hla({"HLA-DQA1": ["DQA1*05:01"], "HLA-DQB1": ["DQB1*02:01"]}))
    assert homo["Celiac"]["result"] == "Carries DQ2.5 (two DQB1*02 copies)"
    assert "highest-risk" in homo["Celiac"]["meaning"]
    both = by_trait(_hla({"HLA-DQA1": ["DQA1*05:01", "DQA1*02:01"], "HLA-DQB1": ["DQB1*02:01", "DQB1*02:02"]}))
    assert both["Celiac"]["result"] == "Carries DQ2.5, DQ2.2 (two DQB1*02 copies)"

    dq8 = by_trait(_hla({"HLA-DQA1": ["DQA1*03:01"], "HLA-DQB1": ["DQB1*03:02", "DQB1*06:02"]}))
    assert dq8["Celiac"]["result"] == "Carries DQ8"
    assert "DQA1*03:01/DQA1*03:01" in dq8["Celiac"]["genotype"]  # homozygous shown twice

    half = by_trait(_hla({"HLA-DQA1": ["DQA1*01:03", "DQA1*01:02"], "HLA-DQB1": ["DQB1*02:02", "DQB1*06:02"]}))
    assert half["Celiac"]["tier"] == "PARTIAL"
    assert "DQB1*02" in half["Celiac"]["result"]

    none = by_trait(_hla({"HLA-DQA1": ["DQA1*01:03", "DQA1*01:02"], "HLA-DQB1": ["DQB1*06:03", "DQB1*06:02"]}))
    assert none["Celiac"]["tier"] == "ABSENT"
    assert "very unlikely" in none["Celiac"]["meaning"]
    assert "Low-confidence" not in none["Celiac"]["meaning"]

    # A risk chain inside a tie must not read as absent
    tied = by_trait(_hla({"HLA-DQA1": ["DQA1*05:01", "DQA1*01:02"], "HLA-DQB1": ["DQB1*02:01,DQB1*06:02", "DQB1*06:03"]}))
    assert tied["Celiac"]["tier"] == "PRESENT"
    assert "possible DQ2.5 (tied call)" in tied["Celiac"]["result"]

    # Low quality keeps the result but flags it
    low = by_trait(_hla(
        {"HLA-DQA1": ["DQA1*01:03", "DQA1*01:02"], "HLA-DQB1": ["DQB1*06:03", "DQB1*06:02"]},
        {"HLA-DQA1": [30.0, 30.0], "HLA-DQB1": [30.0, 2.0]},
    ))
    assert low["Celiac"]["tier"] == "ABSENT"
    assert "DQB1*06:02?" in low["Celiac"]["genotype"]
    assert "Low-confidence call for DQB1*06:02" in low["Celiac"]["meaning"]

    untyped = by_trait(_hla({"HLA-DQA1": ["DQA1*05:01"], "HLA-DQB1": []}))
    assert untyped["Celiac"]["tier"] == "INCOMPLETE"
    assert interpret_hla_associations({"status": "TOOL_NOT_FOUND"}) == []


def test_hla_b27() -> None:
    def b27(alleles: list[str]) -> dict:
        return interpret_hla_associations(_hla({"HLA-B": alleles, "HLA-DQA1": [], "HLA-DQB1": []}))[1]

    assert b27(["B*27:05", "B*44:02"])["tier"] == "PRESENT"
    assert b27(["B*27:05", "B*44:02"])["result"] == "HLA-B27 positive: B*27:05"
    assert b27(["B*27:06", "B*44:02"])["tier"] == "PARTIAL"
    assert b27(["B*44:02", "B*15:01"])["tier"] == "ABSENT"
    tied = b27(["B*44:02", "B*27:05,B*27:06"])
    assert tied["tier"] == "PRESENT"
    assert "possible B*27:05 (tied call)" in tied["result"]
    assert b27([])["tier"] == "INCOMPLETE"


def test_bam_report_shows_hla_associations(tmp_path: Path) -> None:
    step10 = _load_script_module("10_bam_blind_spots.py", "step10_hla_assoc_mod")
    hla = _hla({"HLA-A": ["A*01:01", "A*02:01"], "HLA-B": ["B*27:05", "B*44:02"],
                "HLA-DQA1": ["DQA1*05:01", "DQA1*01:02"], "HLA-DQB1": ["DQB1*02:01", "DQB1*06:02"]})
    md = step10.render_bam_report("t", tmp_path / "t.bam", {}, {}, {}, [], [], hla)
    assert "## 7. HLA Disease Associations" in md
    assert "Carries DQ2.5" in md
    assert "HLA-B27 positive" in md
    assert "needs T1K HLA typing" in step10.render_bam_report("t", tmp_path / "t.bam", {}, {}, {}, [], [], None)


def _write_vcf(path: Path, body: list[str], contigs: tuple[str, ...] = ("1",), info_end: bool = True,
               extra_head: tuple[str, ...] = ()) -> Path:
    head = ["##fileformat=VCFv4.2", '##FILTER=<ID=PASS,Description="All filters passed">',
            '##FILTER=<ID=LowQual,Description="Low quality">', *extra_head]
    if info_end:
        head += ['##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
                 '##INFO=<ID=MinDP,Number=1,Type=Integer,Description="Min DP">']
    head += ['##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
             '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">']
    head += [f"##contig=<ID={c},length=100000>" for c in contigs]
    head.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1")
    raw = path.with_suffix("")
    raw.write_text("\n".join(head + body) + "\n", encoding="utf-8")
    pysam.tabix_compress(str(raw), str(path), force=True)
    pysam.tabix_index(str(path), preset="vcf", force=True)
    return path


def test_pharmcat_input_fills_only_well_covered_reference(tmp_path: Path) -> None:
    gvcf = _write_vcf(tmp_path / "s.genome.vcf.gz", [
        "1\t100\t.\tA\t.\t.\tPASS\tEND=149;MinDP=20\tGT:DP\t0/0:20",
        "1\t150\t.\tC\tT\t99\tPASS\t.\tGT:DP\t0/1:25",
        "1\t151\t.\tG\t.\t.\tPASS\tEND=200;MinDP=18\tGT:DP\t0/0:18",
        "1\t201\t.\tA\t.\t.\tPASS\tEND=260;MinDP=30\tGT:DP\t0/0:30",
        "1\t300\t.\tT\t.\t.\tPASS\tEND=400;MinDP=5\tGT:DP\t0/0:5",
        "1\t401\t.\tG\t.\t.\tLowQual\tEND=450;MinDP=40\tGT:DP\t0/0:40",
    ])
    # Vendor bcftools filter lines escape quotes, which PharmCAT's parser rejects
    escaped = '##FILTER=<ID=LowDP,Description="Set if true: (CHROM=\\"X\\" && FORMAT/DP<6)">'
    variants = _write_vcf(tmp_path / "s.variants.vcf.gz", ["1\t150\t.\tC\tT\t99\tPASS\t.\tGT:DP\t0/1:25"],
                          extra_head=(escaped, '##bcftools_viewCommand=view -e ALT="." in.vcf.gz'))
    positions = _write_vcf(tmp_path / "positions.vcf.gz", [
        "chr1\t120\trsA\tG\tA\t.\tPASS\t.\tGT\t./.",       # inside a 20x 0/0 block -> 0/0
        "chr1\t150\trsB\tC\tT\t.\tPASS\t.\tGT\t./.",       # sample variant -> keep the real call
        "chr1\t198\trsC\tGATTA\tG\t.\tPASS\t.\tGT\t./.",   # deletion spanning two adjacent blocks -> 0/0
        "chr1\t258\trsG\tAAAAAA\tA\t.\tPASS\t.\tGT\t./.",  # REF runs past the block end -> no-call
        "chr1\t350\trsD\tT\tC\t.\tPASS\t.\tGT\t./.",       # 5x block -> stays a no-call
        "chr1\t420\trsE\tG\tA\t.\tPASS\t.\tGT\t./.",       # LowQual block -> stays a no-call
        "chr1\t500\trsF\tA\tG\t.\tPASS\t.\tGT\t./.",       # no gVCF record -> stays a no-call
    ], contigs=("chr1",), info_end=False)

    confirmed = {pos for _, pos, _, _ in confirmed_reference_positions(gvcf, positions)}
    assert confirmed == {120, 198}

    out = tmp_path / "s.vcf.bgz"
    stats = write_pharmcat_input(variants, gvcf, positions, out)
    assert stats == {"variant_records": 1, "variant_records_withheld": 0, "reference_fills": 2, "positions_confirmed_ref": 2}
    with pysam.VariantFile(str(out)) as vf:
        calls = {(r.pos, r.ref): r.samples[0]["GT"] for r in vf}
    assert calls == {(120, "G"): (0, 0), (150, "C"): (0, 1), (198, "GATTA"): (0, 0)}
    with pysam.VariantFile(str(out)) as vf:
        head = str(vf.header)
    assert "\\" not in head and "bcftools_viewCommand" not in head
    assert "##FILTER=<ID=LowDP," in head

    # Male non-PAR chrX uses the 6x hemizygous floor; female chrX keeps 10x
    xgvcf = _write_vcf(tmp_path / "x.genome.vcf.gz", ["X\t5000000\t.\tA\t.\t.\tPASS\tEND=5000100;MinDP=7\tGT:DP\t0:7"], contigs=("X",))
    xpos = _write_vcf(tmp_path / "xpos.vcf.gz", ["chrX\t5000050\trsX\tC\tT\t.\tPASS\t.\tGT\t./."], contigs=("chrX",), info_end=False)
    assert [p for _, p, _, _ in confirmed_reference_positions(xgvcf, xpos, male=True)] == [5000050]
    assert confirmed_reference_positions(xgvcf, xpos, male=False) == []


def test_pharmcat_outside_calls() -> None:
    assert cyrius_to_outside("*1/*36+*10") == "*1/[*36 + *10]"
    assert cyrius_to_outside("*1x3/*2") == "*1≥3/*2"
    assert cyrius_to_outside("*2x2/*4") == "*2x2/*4"
    assert cyrius_to_outside("None") is None
    assert cyrius_to_outside("*1/*2;*1/*3") is None

    hla = _hla({"HLA-A": ["A*03:01", "A*24:02"], "HLA-B": ["B*44:02,B*44:27", "B*13:02"]})
    calls = build_outside_calls({"cyrius_cyp2d6": {"status": "OK", "genotype": "*1/*4"}, "hla_t1k": hla})
    assert calls == {"CYP2D6": "*1/*4", "HLA-A": "*03:01/*24:02"}  # tied HLA-B is not passed
    assert hla_to_outside(_hla({"HLA-B": ["B*44:02"]}), "HLA-B") == "*44:02/*44:02"


def test_pharmcat_comparison(tmp_path: Path) -> None:
    tsv = tmp_path / "s.report.tsv"
    cols = ["Gene", "Source Diplotype", "Phenotype", "Activity Score", "Outside Call", "Missing positions"]
    lines = ["# PharmCAT calls", "\t".join(cols)] + ["\t".join(r) for r in [
        ["CYP2C19", "*1/*17", "Rapid Metabolizer", "", "no", ""],
        ["CYP2C9", "*1/*2", "Intermediate Metabolizer", "1.5", "no", ""],
        ["SLCO1B1", "*1/*1", "Normal Function", "", "no", "yes"],
        ["TPMT", "*1/*3A OR *3B/*3C", "", "", "no", ""],
        ["VKORC1", "rs9923231 reference (C)/rs9923231 variant (T)", "", "", "no", ""],
        ["CYP4F2", "*1/*3", "", "", "no", ""],
        ["NAT2", "*4/*5", "Intermediate Acetylator", "", "no", ""],
        ["UGT1A1", "*1/*28", "Intermediate Metabolizer", "", "no", ""],
        ["CYP2D6", "*1/*4", "Intermediate Metabolizer", "1.0", "yes", ""],
    ]]
    tsv.write_text("\n".join(lines) + "\n", encoding="utf-8")
    pc = parse_calls_only_tsv(tsv)
    assert set(pc) >= {"CYP2C19", "NAT2"} and pc["CYP2C9"]["Activity Score"] == "1.5"

    card = [
        {"gene": "CYP2C19", "diplotype": "*1/*17", "phenotype": "Rapid Metabolizer (RM)", "tier": "MODERATE"},
        {"gene": "CYP2C9", "diplotype": "*1/*1", "phenotype": "Normal Metabolizer (AS=2.0)", "tier": "NORMAL"},
        {"gene": "SLCO1B1", "diplotype": "*1/*5", "phenotype": "Normal Function", "tier": "NORMAL"},
        {"gene": "TPMT", "diplotype": "*1/*1", "phenotype": "Normal Metabolizer (NM)", "tier": "NORMAL"},
        {"gene": "VKORC1", "diplotype": "G/A (-1639 C/T fwd)", "phenotype": "Intermediate Warfarin Sensitivity", "tier": "MODERATE"},
        {"gene": "CYP4F2", "diplotype": "*1/*1", "phenotype": "Normal", "tier": "NORMAL"},
        {"gene": "UGT1A1", "diplotype": "No *6 (*28 unassessed)", "phenotype": "Partial — *6 Negative", "tier": "PARTIAL"},
        {"gene": "BCHE", "diplotype": "Normal", "phenotype": "Normal Activity", "tier": "NORMAL"},
        {"gene": "CYP2D6", "diplotype": "*1/*4 (BAM Cyrius)", "phenotype": "Intermediate Metabolizer", "tier": "ACTIONABLE"},
    ]
    rows = {r["gene"]: r for r in compare_card_with_pharmcat(card, pc, {"CYP2D6": "*1/*4"})}
    assert rows["CYP2C19"]["status"] == "AGREE"
    assert rows["CYP2C9"]["status"] == "DISAGREE"
    assert rows["SLCO1B1"]["status"] == "DIPLOTYPE_DIFFERS"
    assert rows["TPMT"]["status"] == "PHARMCAT_NO_CALL"
    assert "more than one possible diplotype" in rows["TPMT"]["note"]
    assert rows["VKORC1"]["status"] == "AGREE"
    assert rows["CYP4F2"]["status"] == "DISAGREE"
    assert rows["UGT1A1"]["status"] == "CARD_INCOMPLETE"
    assert rows["NAT2"]["status"] == "PHARMCAT_ONLY"
    assert rows["BCHE"]["status"] == "CARD_ONLY"
    assert rows["CYP2D6"]["status"] == "AGREE" and "phenotype translation only" in rows["CYP2D6"]["note"]

    md = render_crosscheck_report("t", list(rows.values()), {"run_date": "2026-11-25", "variant_records": 3, "reference_fills": 9})
    assert md.index("**CYP2C9**") < md.index("**CYP2C19**")  # disagreements listed first
    assert "Some defining positions had no call" in md

    # CYP4F2 compares copies of rs2108622 (V433M): PharmCAT's *4 is *2+*3 on one haplotype
    v433m = compare_card_with_pharmcat(
        [{"gene": "CYP4F2", "diplotype": "*3/*3", "phenotype": "Reduced", "tier": "MODERATE"}],
        {"CYP4F2": {"Source Diplotype": "*4/*22", "Phenotype": ""}}, {})[0]
    assert v433m["status"] == "DIPLOTYPE_DIFFERS" and "rs2108622" in v433m["note"]


def test_pharmcat_phenotype_json(tmp_path: Path) -> None:
    def dip(label: str, phenos: list[str], score: object = None) -> dict:
        return {"label": label, "phenotypes": phenos, "activityScore": score}

    reports = {
        "DPYD": {"callSource": "MATCHER", "recommendationDiplotypes": [dip("c.1A>G/c.2C>T", ["Normal Metabolizer"], 2.0)]},
        "HLA-A": {"callSource": "OUTSIDE", "recommendationDiplotypes": [dip("*03:01/*11:01", ["*31:01 negative"])]},
        "HLA-B": {"callSource": "OUTSIDE", "recommendationDiplotypes": [dip("*13:02/*44:02", ["*57:01 negative", "*58:01 negative"])]},
        "CYP2D6": {"callSource": "NONE", "recommendationDiplotypes": [dip("Unknown/Unknown", ["No Result"], "No Result")]},
        "TPMT": {"callSource": "MATCHER", "recommendationDiplotypes": [dip("*1/*3A", ["Intermediate Metabolizer"]),
                                                                       dip("*3B/*3C", ["Poor Metabolizer"])]},
    }
    js = tmp_path / "s.phenotype.json"
    js.write_text(json.dumps({"geneReports": reports}), encoding="utf-8")
    pc = parse_phenotype_json(js, {"DPYD": {"Missing positions": "yes"}})
    assert pc["DPYD"]["Phenotype"] == "Normal Metabolizer" and pc["DPYD"]["Activity Score"] == "2.0"
    assert pc["DPYD"]["Missing positions"] == "yes" and pc["HLA-A"]["Call Source"] == "OUTSIDE"

    card = [
        {"gene": "DPYD", "diplotype": "Normal/Normal", "phenotype": "Normal Metabolizer (AS=2.0)", "tier": "NORMAL"},
        {"gene": "HLA-A", "diplotype": "A*03:01/A*11:01", "phenotype": "Negative for A*31:01", "tier": "NORMAL"},
        {"gene": "HLA-B", "diplotype": "B*13:02/B*44:02", "phenotype": "Negative for B*57:01, B*58:01", "tier": "NORMAL"},
        {"gene": "CYP2D6", "diplotype": "*1/*2 (partial)", "phenotype": "Normal Metabolizer", "tier": "NORMAL"},
        {"gene": "TPMT", "diplotype": "*1/*1", "phenotype": "Normal Metabolizer", "tier": "NORMAL"},
    ]
    rows = {r["gene"]: r for r in compare_card_with_pharmcat(card, pc, {"HLA-A": "*03:01/*11:01"})}
    assert rows["DPYD"]["status"] == "AGREE"
    assert rows["HLA-A"]["status"] == "AGREE"
    assert pc["HLA-B"]["Phenotype"] == "*57:01 negative, *58:01 negative" and rows["HLA-B"]["status"] == "AGREE"
    assert rows["CYP2D6"]["status"] == "PHARMCAT_NO_CALL" and "outside call" in rows["CYP2D6"]["note"]
    assert rows["TPMT"]["status"] == "PHARMCAT_NO_CALL"


def test_t1k_space_free_alignment_links(tmp_path: Path) -> None:
    step10 = _load_script_module("10_bam_blind_spots.py", "step10_space_mod")
    src_dir = tmp_path / "My Data"
    src_dir.mkdir()
    bam = src_dir / "x.bam"
    bam.write_bytes(b"")
    (src_dir / "x.bam.bai").write_bytes(b"")
    out = tmp_path / "t1k"
    out.mkdir()
    link = step10._space_free_alignment(bam, out)
    assert " " not in str(link.relative_to(tmp_path))
    assert link.resolve() == bam.resolve()
    assert Path(str(link) + ".bai").resolve() == (src_dir / "x.bam.bai").resolve()
    # Re-running replaces the links instead of failing
    assert step10._space_free_alignment(bam, out) == link
    plain = tmp_path / "plain.bam"
    plain.write_bytes(b"")
    assert step10._space_free_alignment(plain, out) == plain.resolve()