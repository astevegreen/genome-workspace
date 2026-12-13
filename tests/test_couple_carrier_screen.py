"""Unit tests for Step 8 (scripts/08_couple_carrier_screen.py) on tiny synthetic inputs.

Sample labels are generic (sampleA = male partner, sampleB = female partner); every
genotype, variant and finding below is synthetic. The annotation API is always faked.
"""

from __future__ import annotations

import gzip
import importlib.util
import json
import sys
from pathlib import Path
from typing import Any

import pandas as pd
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


step8 = _load_script_module("08_couple_carrier_screen.py", "step8_couple_under_test")

_HEADER = [
    "##fileformat=VCFv4.2",
    '##FILTER=<ID=PASS,Description="All filters passed">',
    '##FILTER=<ID=LowQual,Description="Low quality">',
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
    '##INFO=<ID=MinDP,Number=1,Type=Integer,Description="Min DP">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
    '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">',
]
_CONTIGS = {"1": 1_000_000, "X": 160_000_000, "Y": 60_000_000}


def _write_vcf(path: Path, body: list[str], contigs: dict[str, int] | None = None) -> Path:
    contigs = contigs or _CONTIGS
    order = {c: i for i, c in enumerate(contigs)}
    body = sorted(body, key=lambda ln: (order[ln.split("\t")[0]], int(ln.split("\t")[1])))
    head = list(_HEADER) + [f"##contig=<ID={c},length={n}>" for c, n in contigs.items()]
    head.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample")
    path.parent.mkdir(parents=True, exist_ok=True)
    raw = path.with_suffix("")
    raw.write_text("\n".join(head + body) + "\n", encoding="utf-8")
    pysam.tabix_compress(str(raw), str(path), force=True)
    pysam.tabix_index(str(path), preset="vcf", force=True)
    return path


class FakeApi:
    """Stands in for CachedAnnotationClient: no network, canned VEP + gnomAD answers."""

    def __init__(self, vep: dict[str, dict[str, Any]] | None = None,
                 gnomad: dict[str, dict[str, Any]] | None = None) -> None:
        self.vep = vep or {}
        self.gnomad = gnomad or {}
        self.vep_calls: list[list[tuple]] = []
        self.gnomad_calls: list[str] = []
        self.saved = False

    def query_ensembl_vep_batch(self, inputs):
        self.vep_calls.append(list(inputs))
        return {vid: self.vep[vid] for vid, *_ in inputs if vid in self.vep}

    def query_gnomad_variant(self, variant_id: str) -> dict[str, Any]:
        self.gnomad_calls.append(variant_id)
        return self.gnomad.get(variant_id, {"gnomad_af": None, "gnomad_status": "absent"})

    def save(self) -> None:
        self.saved = True


def _hit(vid: str, gene: str, chrom: str, **kw: Any) -> dict[str, Any]:
    row = {
        "variant_id": vid, "gene": gene, "chrom": chrom, "rsid": ".", "moi": "AR",
        "clnsig": "Pathogenic", "clnsigconf": "", "clinvar_stars": 2, "artifact_flag": "OK",
        "artifact_reason": "", "gt": "0/1", "qc_tier": "HIGH", "dp": 30, "gq": 99, "ab": 0.5,
        "mq": 60, "gnomad_af": None, "gnomad_status": "absent", "clndn": "synthetic_condition",
        "acmg_sf": False,
    }
    row.update(kw)
    return row


# ---------------------------------------------------------------------------
# Sex concordance QC
# ---------------------------------------------------------------------------

def test_check_sex_qc_male_profile_and_par_exclusion(tmp_path: Path) -> None:
    vcf = _write_vcf(tmp_path / "m.vcf.gz", [
        "X\t1000000\t.\tA\tG\t99\tPASS\t.\tGT\t0/1",       # PAR1: ignored
        "X\t10000000\t.\tA\tG\t99\tPASS\t.\tGT\t1/1",
        "X\t20000000\t.\tC\tT\t99\tPASS\t.\tGT\t1",         # haploid hemizygous call
        "X\t30000000\t.\tG\tA\t99\tPASS\t.\tGT\t1/1",
        "X\t40000000\t.\tG\tA\t99\tPASS\t.\tGT\t./.",       # no-call: not counted
        "X\t50000000\t.\tG\tA\t99\tPASS\t.\tGT\t0/0",       # reference: not counted
        "X\t156000000\t.\tA\tG\t99\tPASS\t.\tGT\t0/1",     # PAR2: ignored
        "Y\t3000000\t.\tA\tG\t99\tPASS\t.\tGT\t1",
        "Y\t4000000\t.\tA\tG\t99\tPASS\t.\tGT\t0",
    ])
    res = step8.check_sex_qc(vcf, "M")
    assert res == {
        "expected_sex": "M", "inferred_sex": "M", "concordant": True,
        "non_par_x_het": 0, "non_par_x_hom_hemi": 3, "non_par_x_het_ratio": 0.0,
        "y_variant_count": 1,
    }


def test_check_sex_qc_flags_discordance_and_tolerates_missing_y(tmp_path: Path) -> None:
    vcf = _write_vcf(tmp_path / "f.vcf.gz", [
        "X\t10000000\t.\tA\tG\t99\tPASS\t.\tGT\t0/1",
        "X\t20000000\t.\tC\tT\t99\tPASS\t.\tGT\t0/1",
        "X\t30000000\t.\tG\tA\t99\tPASS\t.\tGT\t1/1",
    ], contigs={"1": 1_000_000, "X": 160_000_000})
    res = step8.check_sex_qc(vcf, "M")
    assert res["inferred_sex"] == "F"
    assert res["concordant"] is False
    assert res["non_par_x_het_ratio"] == round(2 / 3, 4)
    assert res["y_variant_count"] == 0


# ---------------------------------------------------------------------------
# Partner clinical hits
# ---------------------------------------------------------------------------

def test_collect_partner_clinical_hits_dedupes_and_splits(tmp_path: Path) -> None:
    data = {
        "buckets": {
            "incidental_ad_acmg": [_hit("1-100-A-G", "GENEA", "1", moi="AD", acmg_sf=True)],
            "carrier_ar_xl": [
                _hit("1-100-A-G", "GENEA", "1"),  # duplicate of the ACMG row: dropped
                _hit("1-200-C-T", "GENEB", "1", artifact_flag="LIKELY_ARTIFACT_OR_COMMON",
                     artifact_reason="BA1"),
            ],
            "hom_hemi_comphet": [],
            "plp_unknown_moi": [_hit("X-300-G-A", "GENEX", "X", moi="UNKNOWN")],
            "conflicting_plp": [
                _hit("1-400-T-C", "GENEC", "1", clnsigconf="Pathogenic_(2)|Uncertain_significance_(1)"),
                _hit("1-500-T-C", "GENED", "1", clnsigconf="Pathogenic_(1)|Benign_(3)"),
            ],
        },
        "novel_acmg_lof": [{"variant_id": "1-600-A-T", "gene": "GENEA"}],
    }
    path = tmp_path / "carrier_screen_enriched.json"
    path.write_text(json.dumps(data), encoding="utf-8")

    clean, artifacts, novel = step8.collect_partner_clinical_hits(path)
    assert [(h["variant_id"], h["evidence_tier"]) for h in clean] == [
        ("1-100-A-G", "CLINVAR_PLP"),
        ("X-300-G-A", "CLINVAR_PLP"),
        ("1-400-T-C", "STRONG_CONFLICTING_PLP"),
    ]
    assert clean[0]["moi"] == "AD"  # first bucket wins on duplicates
    assert [a["variant_id"] for a in artifacts] == ["1-200-C-T"]
    assert novel == [{"variant_id": "1-600-A-T", "gene": "GENEA"}]


def test_collect_partner_clinical_hits_without_novel_key(tmp_path: Path) -> None:
    path = tmp_path / "e.json"
    path.write_text(json.dumps({"buckets": {}, "novel_acmg_lof": None}), encoding="utf-8")
    assert step8.collect_partner_clinical_hits(path) == ([], [], [])


# ---------------------------------------------------------------------------
# Partner-gene rare coding rescue
# ---------------------------------------------------------------------------

def test_scan_partner_gene_filters_by_window_impact_and_frequency(tmp_path: Path) -> None:
    # CDS exons (0-based half-open): [1000, 1100) and [2000, 2050); splice pad 10
    vcf = _write_vcf(tmp_path / "p.vcf.gz", [
        "1\t985\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ:AD\t0/1:30:99:15,15",    # 0-based 984: outside pad
        "1\t995\trsSPL\tA\tG\t50\tPASS\t.\tGT:DP:GQ:AD\t0/1:30:99:20,10",  # in splice pad
        "1\t1050\t.\tC\tT\t50\tPASS\t.\tGT:DP:GQ:AD\t0/0:30:99:30,0",    # reference GT: skipped
        "1\t1060\t.\tC\tT,G\t50\tLowQual\t.\tGT:DP:GQ:AD\t1/2:30:99:0,12,18",  # two alts present
        "1\t2010\t.\tG\tA\t50\tPASS\t.\tGT:DP:GQ\t1/1:25:80",              # no AD
        "1\t2030\t.\tG\tA\t50\tPASS\t.\tGT:DP:GQ:AD\t0/1:25:80:12,13",    # LOW impact
    ])
    api = FakeApi(
        vep={
            "1-995-A-G": {"impact": "HIGH", "consequence": "splice_donor_variant"},
            "1-1060-C-T": {"impact": "MODERATE", "consequence": "missense_variant"},
            "1-1060-C-G": {"impact": "MODERATE", "consequence": "missense_variant"},
            "1-2010-G-A": {"impact": "HIGH", "consequence": "stop_gained"},
            "1-2030-G-A": {"impact": "LOW", "consequence": "synonymous_variant"},
        },
        gnomad={
            "1-1060-C-T": {"gnomad_af": 0.2, "gnomad_status": "found"},   # common: dropped
            "1-1060-C-G": {"gnomad_af": 0.0005, "gnomad_status": "found"},
            "1-2010-G-A": {"gnomad_af": 0.0099, "gnomad_status": "found"},
        },
    )
    out = step8.scan_partner_gene_for_rare_coding_variants(
        vcf, "GENEAR", "1", [(1000, 1100), (2000, 2050)], api
    )
    by_vid = {r["variant_id"]: r for r in out}
    assert set(by_vid) == {"1-995-A-G", "1-1060-C-G", "1-2010-G-A"}

    spl = by_vid["1-995-A-G"]
    assert spl["rsid"] == "rsSPL"
    assert spl["ab"] == round(10 / 30, 3)
    assert spl["gnomad_status"] == "absent"
    assert spl["consequence"] == "splice_donor_variant"
    assert spl["gene"] == "GENEAR"

    multi = by_vid["1-1060-C-G"]
    assert multi["gt"] == "1/2"
    assert multi["ab"] == 1.0  # per-alt balance against REF only: 18 / (0 + 18)
    assert multi["filter"] == "LowQual"

    assert by_vid["1-2010-G-A"]["ab"] is None
    # VEP called once per gene with every candidate; gnomAD only for HIGH/MODERATE
    assert len(api.vep_calls) == 1 and len(api.vep_calls[0]) == 5
    assert "1-2030-G-A" not in api.gnomad_calls


def test_scan_partner_gene_no_candidates_skips_api(tmp_path: Path) -> None:
    vcf = _write_vcf(tmp_path / "p.vcf.gz", ["1\t5000\t.\tA\tG\t50\tPASS\t.\tGT\t0/1"])
    api = FakeApi()
    assert step8.scan_partner_gene_for_rare_coding_variants(vcf, "G", "1", [(10, 20)], api) == []
    assert api.vep_calls == []


def test_scan_partner_gene_tolerates_missing_allele_depths(tmp_path: Path) -> None:
    vcf = _write_vcf(tmp_path / "p.vcf.gz", ["1\t15\t.\tA\tG\t50\tPASS\t.\tGT:AD\t0/1:.,."])
    api = FakeApi(vep={"1-15-A-G": {"impact": "HIGH", "consequence": "stop_gained"}})
    out = step8.scan_partner_gene_for_rare_coding_variants(vcf, "G", "1", [(10, 20)], api)
    assert len(out) == 1 and out[0]["ab"] is None


# ---------------------------------------------------------------------------
# BAM SV verdicts
# ---------------------------------------------------------------------------

def test_sv_bam_verdict_by_gene() -> None:
    assert step8._sv_bam_verdict_by_gene(None) == {}
    out = step8._sv_bam_verdict_by_gene({"sv_verification": [
        {"svtype": "DEL", "depth_ratio": 0.012, "bam_verdict": "CONFIRMED_HOM_DEL", "cds_genes": "GENEA, GENEB"},
        {"svtype": "DUP", "depth_ratio": 1.0, "bam_verdict": "NOT_SUPPORTED", "cds_genes": "GENEA"},
        {"svtype": "DEL", "depth_ratio": 0.5, "bam_verdict": "X", "cds_genes": None},
    ]})
    assert out == {
        "GENEA": ["DEL ratio=0.01 (DEPTH_SUPPORTS_HOM_DEL)", "DUP ratio=1.00 (NOT_SUPPORTED)"],
        "GENEB": ["DEL ratio=0.01 (DEPTH_SUPPORTS_HOM_DEL)"],
    }


# ---------------------------------------------------------------------------
# Plain-language summary
# ---------------------------------------------------------------------------

_REF_META = {"run_date": "2000-01-01", "clinvar_date": "c-date", "gencc_date": "g-date",
             "acmg_sf_version": "v3.3 (84 genes)", "gencode_release": "v46"}


def _tm_merged(m: str = "sampleA", f: str = "sampleB") -> pd.DataFrame:
    return pd.DataFrame([
        {"category": "clinical", "gene": "APOE", "rsid": "rs429358", "locus": "19:1 T>C",
         "description": "apoe4", f"gt_{m}": "0/1", f"dp_{m}": 30, f"gt_{f}": "0/0 (REF)", f"dp_{f}": 30},
        {"category": "clinical", "gene": "APOE", "rsid": "rs7412", "locus": "19:2 C>T",
         "description": "apoe2", f"gt_{m}": "0/0 (REF)", f"dp_{m}": 30, f"gt_{f}": "0/0 (REF)", f"dp_{f}": 30},
        {"category": "pgx", "gene": "GENEPGX", "rsid": "rs10", "locus": "1:10 A>G",
         "description": "pgx-variant-row", f"gt_{m}": "0/0 (REF)", f"dp_{m}": 30, f"gt_{f}": "0/1", f"dp_{f}": 30},
        {"category": "pgx", "gene": "GENEQUIET", "rsid": "rs11", "locus": "1:11 A>G",
         "description": "pgx-ref-row", f"gt_{m}": "0/0 (REF)", f"dp_{m}": 30, f"gt_{f}": "0/0 (REF)", f"dp_{f}": 30},
        {"category": "pgx", "gene": "DPYD", "rsid": "rs12", "locus": "1:12 C>T",
         "description": "always-shown-toxicity-gene", f"gt_{m}": "0/0 (REF)", f"dp_{m}": 30,
         f"gt_{f}": "0/0 (REF)", f"dp_{f}": 30},
        {"category": "common_trait", "gene": "GENETRAIT", "rsid": "rs13", "locus": "1:13 G>A",
         "description": "trait-row", f"gt_{m}": "1/1", f"dp_{m}": 30, f"gt_{f}": "0/1", f"dp_{f}": 30},
    ])


def _summary(**overrides: Any) -> str:
    kwargs: dict[str, Any] = dict(
        male_lbl="sampleA", fem_lbl="sampleB", ref_meta=_REF_META,
        shared_snv_matches=[], shared_sv_only=[], partner_rescue_rows=[],
        maternal_x_snv=[], maternal_x_sv=[], maternal_mt_snv=[], ad_acmg_hits=[],
        novel_acmg_lofs=[], filtered_artifacts=[], tm_merged=_tm_merged(),
    )
    kwargs.update(overrides)
    return step8.render_plain_language_summary(**kwargs)


def test_plain_summary_reassuring_path_without_bam() -> None:
    md = _summary(include_apoe=True)
    assert md.startswith("# Genetic Carrier Screening & Genome Comparison Summary (sampleA & sampleB)")
    # No BAM results: Fragile X and SMA were not assessed, so no overall statement is made
    assert step8.NOT_ASSESSED_HEADLINE in md and "very reassuring" not in md
    assert "### sampleA's Carrier / Strong Conflicting Variants (Checked in sampleB)\n_None identified._" in md
    assert "- **sampleA:** `ε3/ε4`" in md
    assert "- **sampleB:** `ε3/ε3 (most common / neutral reference)`" in md
    assert f"- _{step8._step7.APOE_CONTEXT}_" in md
    # 3B comes from the medication cards (F-04), never from the raw marker genotypes
    assert "pgx-variant-row" not in md and "pgx-ref-row" not in md and "always-shown-toxicity-gene" not in md
    assert "_No medication card was found for either partner" in md
    assert "| Common Trait | **GENETRAIT** |" in md
    assert "apoe4" not in md  # APOE is summarised separately, not in the trait table
    assert "## 4. Technical false alarms filtered out automatically\n\n_None._" in md
    assert "Short-read 30x WGS cannot reliably clear these five" in md
    assert "documented transparently in the technical couple report for future BAM/IGV verification" in md
    assert "```" not in md  # the bash workflow block is gone (F-04)


def test_plain_summary_with_findings_and_bam() -> None:
    rescue = [{
        "carrier_partner": "sampleA", "checked_partner": "sampleB", "gene": "GENEAR", "moi": "AR",
        "carrier_variant": "1-100-A-G", "carrier_rsid": ".", "carrier_evidence": "CLINVAR_PLP (Pathogenic)",
        "partner_pct_ge_10x": 99.04, "partner_rare_coding_count": 0, "partner_exonic_sv_count": 0,
    }, {
        "carrier_partner": "sampleB", "checked_partner": "sampleA", "gene": "GENEAR2", "moi": "AR",
        "carrier_variant": "1-200-C-T", "carrier_rsid": "rsQ", "carrier_evidence": "CLINVAR_PLP (Pathogenic)",
        "partner_pct_ge_10x": 87.5, "partner_rare_coding_count": 1, "partner_exonic_sv_count": 2,
    }]
    bam_ok = {
        "smn": {"status": "OK", "smn1_cn": 2, "smn2_cn": 1, "is_carrier": False, "interpretation": "typical"},
        "expansion_hunter": {"status": "OK", "n_loci": 31, "n_flagged": 1,
                             "fmr1": {"genotype": "30/31", "ci": "29-32/30-33", "classification": "Normal"},
                             "flagged": [{"locus": "LOCUSQ", "genotype": "10/50", "classification": "Intermediate"}]},
        "cyrius_cyp2d6": {"status": "OK", "genotype": "None", "total_cn_raw": 2.4},
        "hla_associations": [{"trait": "Celiac HLA", "result": "Not carried", "tier": "risk"}],
    }
    bam_partial = {
        "expansion_hunter": {"status": "OK", "n_loci": 31, "n_flagged": 0, "fmr1": None, "flagged": []},
        "cyrius_cyp2d6": {"status": "OK", "genotype": "*1/*2", "filter": "PASS", "cpic_phenotype": "Normal"},
    }
    md = _summary(
        shared_snv_matches=[{"gene": "GENEAR"}],
        shared_sv_only=[{"gene": "KANSL1", "is_known_polymorphic": True},
                        {"gene": "GENESV", "is_known_polymorphic": False}],
        partner_rescue_rows=rescue,
        maternal_x_snv=[{"gene": "GENEX"}],
        ad_acmg_hits=[{"gene": "GENEAD"}],
        novel_acmg_lofs=[{"gene": "GENELOF"}],
        filtered_artifacts=[{"partner": "sampleA", "gene": "", "variant_id": "1-9-A-G", "rsid": "rsA",
                             "gnomad_af": 0.3, "gnomad_status": "found", "artifact_reason": "BA1 common"}],
        male_bam=bam_ok, fem_bam=bam_partial,
    )
    # sampleB's BAM results lack SMA and FMR1 calls, so no overall statement is made
    assert step8.NOT_ASSESSED_HEADLINE in md and "Summary of the joint comparison" not in md
    assert "- SMA (SMN1/SMN2): sampleB (not run)\n- Fragile X (FMR1): sampleB (not called)\n" in md
    assert "**1** shared SNV/indel" in md
    assert "2 gene(s) had shared short-read structural variant calls—1 in known common/HLA regions and 1 in other loci" in md
    assert "| **ACMG SF v3.3 (84 Actionable Genes) & AD** | **2 flagged item(s)** |" in md
    assert "**Cleared** (0 rare coding, 0 exonic SVs)" in md
    assert "**99.0%**" in md
    assert "**Review:** 1 rare coding, 2 exonic SV(s)" in md
    assert "| **sampleA** | **.** | `1-9-A-G` (rsA) | 30.0000% | BA1 common |" in md
    assert "SMN1 CN=2, SMN2 CN=1, isCarrier=False (typical)" in md
    assert "`30/31` CGG repeats (CI `29-32/30-33` — **Normal**)" in md
    assert "1/31 flagged: LOCUSQ `10/50` (Intermediate)" in md
    assert "Cyrius no-call (Total_CN_raw=2.4;" in md
    assert "| **Fragile X (*FMR1* CGG Repeats)** | `30/31` CGG repeats (CI `29-32/30-33` — **Normal**) | Not called |" in md
    assert "All 31 loci normal" in md
    assert "`*1/*2` (PASS) — **Normal**" in md
    assert "| **Celiac HLA (*HLA-DQ2/DQ8*)** | **Not carried** (risk) | Not run |" in md
    assert "| ***HLA-B27*** | Not run | Not run |" in md
    assert "### Still Unscreened by Short-Read 30x WGS" in md


def test_plain_summary_does_not_call_uncalled_repeat_loci_normal() -> None:
    eh = {"status": "OK", "n_loci": 31, "n_flagged": 0, "flagged": [], "fmr1": None,
          "n_no_call": 1, "no_call": [{"locus": "LOCUSN"}]}
    md = _summary(male_bam={"expansion_hunter": eh}, fem_bam={"expansion_hunter": eh})
    assert "30/31 loci normal; no call (not assessed): LOCUSN" in md and "All 31 loci normal" not in md


def test_sv_verdict_without_flank_coverage_has_no_ratio() -> None:
    sv = {"svtype": "DEL", "depth_ratio": None, "bam_verdict": "NO_FLANK_COVERAGE", "cds_genes": "GENEA"}
    assert step8._sv_bam_verdict_by_gene({"sv_verification": [sv]}) == {"GENEA": ["DEL ratio=n/a (NO_FLANK_COVERAGE)"]}


# ---------------------------------------------------------------------------
# main() end-to-end on a synthetic repo layout
# ---------------------------------------------------------------------------

def _write_markers(path: Path, gts: dict[str, str]) -> None:
    pd.DataFrame([
        {"category": "clinical", "gene": "APOE", "rsid": "rs429358", "locus": "19:1 T>C",
         "description": "apoe4", "gt": gts.get("rs429358", "0/0 (REF)"), "dp": 30, "status": "x"},
        {"category": "clinical", "gene": "APOE", "rsid": "rs7412", "locus": "19:2 C>T",
         "description": "apoe2", "gt": "0/0 (REF)", "dp": 30, "status": "x"},
        {"category": "pgx", "gene": "DPYD", "rsid": "rs12", "locus": "1:12 C>T",
         "description": "dpyd-row", "gt": "0/0 (REF)", "dp": 31, "status": "x"},
    ]).to_csv(path, sep="\t", index=False)


def _setup_fresh_run(root: Path) -> None:
    ref = root / "data" / "reference"
    ref.mkdir(parents=True)
    with gzip.open(ref / "gencode.v46.cds.nochr.bed.gz", "wt", encoding="utf-8") as f:
        f.write("1\t1000\t1100\tGENEAR\n1\t3000\t3100\tBRCA1\nX\t50000000\t50000100\tGENEX\n")

    for lbl in ("sampleA", "sampleB"):
        (root / "results" / "reports" / lbl).mkdir(parents=True)

    # sampleA (male): AR carrier in GENEAR, ACMG hit in BRCA1, one filtered artifact
    _write_vcf(root / "data/processed/sampleA/snp_indel.variants.norm.vcf.gz", [
        "1\t1050\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ:AD\t0/1:30:99:15,15",
        "X\t10000000\t.\tA\tG\t99\tPASS\t.\tGT\t1",
        "Y\t3000000\t.\tA\tG\t99\tPASS\t.\tGT\t1",
    ])
    _write_vcf(root / "data/processed/sampleA/snp_indel.genome.vcf.gz", [
        "1\t1001\t.\tA\t.\t.\tPASS\tEND=1100;MinDP=30\tGT:DP\t0/0:30",
    ])
    (root / "results/reports/sampleA/carrier_screen_enriched.json").write_text(json.dumps({"buckets": {
        "carrier_ar_xl": [
            _hit("1-1050-A-G", "GENEAR", "1"),
            _hit("1-7000-C-T", "GENEART", "1", artifact_flag="LIKELY_ARTIFACT_OR_COMMON",
                 artifact_reason="BA1 common", gnomad_af=0.2, gnomad_status="found"),
        ],
        "incidental_ad_acmg": [_hit("1-3050-G-A", "BRCA1", "1", moi="AD", acmg_sf=True)],
    }, "novel_acmg_lof": []}), encoding="utf-8")
    pd.DataFrame([{
        "source": "Manta_SV", "chrom": "1", "start": 1001, "end": 1101, "length_bp": 100, "svtype": "DEL",
        "call_id": "MantaDEL:1", "gt_or_cn": "0/1", "qual_or_qs": 50.0, "support": "PR=1;SR=1",
        "acmg_cds_genes": "", "n_cds_genes": 1, "cds_genes": "GENEAR", "note": "n",
    }]).to_csv(root / "results/reports/sampleA/cnv_sv_exonic_clinical.tsv", sep="\t", index=False)
    _write_markers(root / "results/reports/sampleA/targeted_markers.tsv", {"rs429358": "0/1"})

    # sampleB (female): GENEAR carrier too (shared gene), X-linked hit, no exonic SVs at all
    _write_vcf(root / "data/processed/sampleB/snp_indel.variants.norm.vcf.gz", [
        "1\t1080\t.\tC\tT\t50\tPASS\t.\tGT:DP:GQ:AD\t0/1:30:99:14,16",
        "X\t10000000\t.\tA\tG\t99\tPASS\t.\tGT\t0/1",
        "X\t20000000\t.\tA\tG\t99\tPASS\t.\tGT\t0/1",
    ])
    _write_vcf(root / "data/processed/sampleB/snp_indel.genome.vcf.gz", [
        "1\t1001\t.\tA\t.\t.\tPASS\tEND=1050;MinDP=30\tGT:DP\t0/0:30",
        "1\t1051\t.\tA\t.\t.\tPASS\tEND=1100;MinDP=4\tGT:DP\t0/0:4",
    ])
    (root / "results/reports/sampleB/carrier_screen_enriched.json").write_text(json.dumps({"buckets": {
        "carrier_ar_xl": [
            _hit("1-1080-C-T", "GENEAR", "1"),
            _hit("X-50000050-G-A", "GENEX", "X", moi="XL"),
        ],
    }}), encoding="utf-8")
    # Step 7 writes an empty DataFrame as a bare newline when nothing overlaps coding exons
    pd.DataFrame([]).to_csv(root / "results/reports/sampleB/cnv_sv_exonic_clinical.tsv", sep="\t", index=False)
    _write_markers(root / "results/reports/sampleB/targeted_markers.tsv", {})


def test_main_fresh_run_end_to_end(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    _setup_fresh_run(tmp_path)
    api = FakeApi(vep={
        "1-1080-C-T": {"impact": "MODERATE", "consequence": "missense_variant", "hgvsp": "p.Syn1X"},
        "1-1050-A-G": {"impact": "LOW", "consequence": "synonymous_variant"},
    })
    monkeypatch.setattr(step8, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(step8, "REFERENCE_DIR", tmp_path / "data" / "reference")
    monkeypatch.setattr(step8, "CachedAnnotationClient", lambda *a, **k: api)
    monkeypatch.setattr(sys, "argv", ["08", "--male", "sampleA", "--female", "sampleB", "--include-apoe"])
    step8.main()
    assert api.saved

    out = tmp_path / "results" / "reports" / "couple"
    payload = json.loads((out / "couple_carrier_screen.json").read_text(encoding="utf-8"))
    assert payload["sex_qc"]["sampleA"]["concordant"] is True
    assert payload["sex_qc"]["sampleB"]["inferred_sex"] == "F"
    assert [m["gene"] for m in payload["shared_clinical_matches"]] == ["GENEAR"]
    assert len(payload["shared_clinical_matches"][0]["sampleA_sv"]) == 1
    assert payload["shared_sv_only_matches"] == []
    assert [h["gene"] for h in payload["maternal_x_snv"]] == ["GENEX"]
    assert payload["maternal_x_sv"] == []
    assert [(h["partner"], h["gene"]) for h in payload["ad_acmg_hits"]] == [("sampleA", "BRCA1")]
    assert [(a["partner"], a["gene"]) for a in payload["filtered_artifacts"]] == [("sampleA", "GENEART")]

    rescue = {(r["carrier_partner"], r["gene"]): r for r in payload["partner_rescue"]}
    # The X-linked hit is not checked in the partner; BRCA1 has no partner VCF coverage here
    assert set(rescue) == {("sampleA", "GENEAR"), ("sampleA", "BRCA1"), ("sampleB", "GENEAR")}
    a_in_b = rescue[("sampleA", "GENEAR")]
    assert a_in_b["checked_partner"] == "sampleB"
    assert a_in_b["partner_pct_ge_10x"] == 50.0
    assert a_in_b["partner_rare_coding_count"] == 1
    assert a_in_b["partner_exonic_sv_count"] == 0
    b_in_a = rescue[("sampleB", "GENEAR")]
    assert b_in_a["partner_pct_ge_10x"] == 100.0
    assert b_in_a["partner_rare_coding_count"] == 0  # LOW impact only
    assert b_in_a["partner_exonic_sv_count"] == 1

    audit = pd.read_csv(out / "partner_gene_reciprocal_audit.tsv", sep="\t")
    assert "partner_rare_coding_variants" not in audit.columns
    tm = pd.read_csv(out / "couple_targeted_markers.tsv", sep="\t")
    assert {"gt_sampleA", "gt_sampleB", "dp_sampleA", "dp_sampleB"} <= set(tm.columns)

    report = (out / "couple_carrier_screening_report.md").read_text(encoding="utf-8")
    assert "- **`GENEAR`**: sampleA=1 SNV / 1 SV; sampleB=1 SNV / 0 SV" in report
    assert "`1-1080-C-T` (0/1, MODERATE missense_variant, p.Syn1X, gnomAD=absent)" in report
    assert "| **GENEX** | `X-50000050-G-A` |" in report
    assert "## 8. Essential Reproductive Blind-Spot Checklist" in report

    plain = (out / "plain_language_summary.md").read_text(encoding="utf-8")
    assert "- **sampleA:** `ε3/ε4`" in plain
    assert f"- _{step8._step7.APOE_CONTEXT}_" in plain
    assert "**Review:** 1 rare coding, 0 exonic SV(s)" in plain


def test_main_from_existing_json_rerenders_with_bam(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    out = tmp_path / "results" / "reports" / "couple"
    out.mkdir(parents=True)
    sv_a = {"svtype": "DEL", "length_bp": 1500, "gt_or_cn": "0/1"}
    sv_b = {"svtype": "DUP", "length_bp": 2500, "gt_or_cn": "CN=3"}
    prev = {
        "reference_metadata": dict(_REF_META),
        "sex_qc": {
            lbl: {"expected_sex": s, "inferred_sex": s, "concordant": True, "non_par_x_het": 1000,
                  "non_par_x_hom_hemi": 2000, "non_par_x_het_ratio": 0.3333, "y_variant_count": 5}
            for lbl, s in (("sampleA", "M"), ("sampleB", "F"))
        },
        "shared_clinical_matches": [],
        "shared_sv_only_matches": [
            {"gene": "KANSL1", "sampleA_sv": [sv_a], "sampleB_sv": [sv_b], "sampleA_snv": [], "sampleB_snv": [],
             "is_known_polymorphic": True, "note": "poly-note"},
            {"gene": "GENESV", "sampleA_sv": [sv_a], "sampleB_sv": [sv_a], "sampleA_snv": [], "sampleB_snv": [],
             "is_known_polymorphic": False, "note": "verify-note"},
        ],
        "partner_rescue": [],
        "maternal_x_snv": [],
        "maternal_x_sv": [{"source": "Canvas_CNV", "svtype": "LOSS", "chrom": "X", "start": 1000, "end": 5000,
                           "length_bp": 4000, "gt_or_cn": "CN=1", "support": "BC=1;RC=2", "cds_genes": "GENEX"}],
        "maternal_mt_snv": [_hit("MT-100-A-G", "MT-GENE", "MT", gt="1/1", moi="MT")],
        "ad_acmg_hits": [{"partner": "sampleB", **_hit("1-1-A-G", "GENEAD", "1", moi="AD")}],
        "novel_acmg_lofs": [{"partner": "sampleA", "gene": "GENELOF", "variant_id": "1-2-A-T", "gt": "0/1",
                             "dp": 20, "gq": 50, "ab": 0.45, "consequence": "stop_gained", "hgvsc": "c.1A>T",
                             "gnomad_af": None, "gnomad_status": "absent"}],
        "filtered_artifacts": [],
    }
    (out / "couple_carrier_screen.json").write_text(json.dumps(prev), encoding="utf-8")
    _tm_merged().to_csv(out / "couple_targeted_markers.tsv", sep="\t", index=False)
    rep_a = tmp_path / "results" / "reports" / "sampleA"
    rep_a.mkdir(parents=True)
    (rep_a / "bam_blind_spots.json").write_text(json.dumps({
        "smn": {"status": "OK", "smn1_cn": 2, "smn2_cn": 2, "is_carrier": False, "g27134tg": False,
                "interpretation": "typical"},
        "sv_verification": [{"svtype": "DEL", "depth_ratio": 0.98, "bam_verdict": "NOT_SUPPORTED",
                             "cds_genes": "GENESV"}],
    }), encoding="utf-8")

    monkeypatch.setattr(step8, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(step8, "REFERENCE_DIR", tmp_path / "data" / "reference")
    monkeypatch.setattr(step8, "CachedAnnotationClient", lambda *a, **k: pytest.fail("API must not be built"))
    monkeypatch.setattr(sys, "argv", ["08", "--male", "sampleA", "--female", "sampleB", "--from-existing-json"])
    step8.main()

    payload = json.loads((out / "couple_carrier_screen.json").read_text(encoding="utf-8"))
    assert payload["reference_metadata"]["run_date"] == "2000-01-01"  # the original analysis date
    assert payload["bam_blind_spots"]["sampleB"] is None
    assert payload["bam_blind_spots"]["sampleA"]["smn"]["smn1_cn"] == 2

    report = (out / "couple_carrier_screening_report.md").read_text(encoding="utf-8")
    assert "| **sampleA** | M | M | PASS | 1,000 | 2,000 | 0.333 | 5 |" in report
    assert ("| **GENESV** | DEL 1,500bp (0/1) | DEL 1,500bp (0/1) | "
            "sampleA: `DEL ratio=0.98 (NOT_SUPPORTED)` / sampleB: `-` | BAM audited (sampleA only): verify-note |") in report
    assert "| **KANSL1** | DEL 1,500bp (0/1) | DUP 2,500bp (CN=3) |" in report
    assert "Known polymorphic/complex locus: poly-note" in report
    assert "`X:1,000-5,000` (4,000 bp, GT=`CN=1`, BC=1;RC=2) — CDS genes: **GENEX**" in report
    assert "- **MT-GENE** `MT-100-A-G`" in report
    assert "| **sampleB** | **GENEAD** | `1-1-A-G` |" in report
    assert "HIGH (30/99/0.5/60)" in report
    assert "| **sampleA** | **GENELOF** | `1-2-A-T` | `0/1` | 20/50/0.45 | stop_gained | c.1A>T | absent |" in report
    assert "## 6. Filtered False Alarms" in report and "_None._" in report
    assert "SMN1=2, SMN2=2, isCarrier=False, g.27134T>G=False" in report
    assert "## 9. Remaining Reproductive Blind-Spot Checklist" in report

    plain = (out / "plain_language_summary.md").read_text(encoding="utf-8")
    assert "only sampleA's calls have been audited for read-level depth/breakpoint support" in plain
    assert "**1** X-linked exonic SV(s)" in plain
