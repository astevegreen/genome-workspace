#!/usr/bin/env python3
"""
Step 7: Deep-Dive Clinical & QC Analysis
  1. Exonic CNV/SV Filtering: intersect Canvas CNVs & Manta SVs against GENCODE
     coding exons (CDS) of ClinVar P/LP & ACMG SF v3.3 genes, requiring >=50%
     reciprocal Canvas overlap for Manta DEL/DUP > 1 Mb.
  2. gVCF Coding Coverage Audit: compute per-gene CDS coverage (>=10x PASS using
     conservative MinDP, >=1x, and 0x/no-call) from snp_indel.genome.vcf.gz across
     ACMG SF v3.3 (84 genes) + carrier core + blind spots + sample-specific carrier hits.
  3. Categorized Canonical Marker Audit: clinical risk/carrier markers, CPIC Tier-1
     pharmacogenomics (PGx), and common/non-actionable traits, plus ClinVar drug/risk hits.
"""

from __future__ import annotations

import argparse
import json
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

import pandas as pd
import pysam

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from lib.constants import (
    ACMG_SF_GENES,
    ACMG_SF_VERSION,
    CARRIER_AND_BLINDSPOT_GENES,
    KNOWN_POLYMORPHIC_SV_GENES,
    PRIMARY_CHROMS_SET,
    TARGETED_MARKERS,
)
from lib.genomics import (
    CLINVAR_RISK_TERMS,
    compute_gene_gvcf_coverage,
    derive_apoe_diplotype,
    get_reference_metadata,
    load_gencode_cds,
    read_sample_sex,
    reciprocal_overlap,
    record_effective_min_dp,
    record_is_pass,
    resolve_gencode_cds,
)
from lib.identity import (
    GRCH38_X_PARS,
    bam_results_usable,
    bam_target_changed,
    load_bam_results,
    load_identity_qc,
)
from lib.pgx import (
    BAM_WITHHELD_IDENTITY_QC,
    bam_run_date_of,
    interpret_pgx_profile,
    render_pgx_medication_card,
)
from lib.report_md import bottom_line, condition_cell, count_phrase, md_cell, qc_triplet
from lib.identity import IDENTITY_FAILED_PREFIX as IDENTITY_FAILED_PREFIX  # re-exported for the tests
from lib.versions import report_heading

REPO_ROOT = SCRIPT_DIR.parent
REFERENCE_DIR = REPO_ROOT / "data" / "reference"

# Short-read sensitivity is reduced in a gene with fewer than this share of its CDS bases at the depth cutoff
# (the report's low-coverage list). Step 8 marks a partner's gene "Cleared" only at or above it.
REDUCED_SENSITIVITY_PCT = 95.0
DIPLOID_MIN_PASS_DP = 10
# A male's chrX outside the pseudoautosomal regions has one copy, so it reads at about half the diploid depth
HEMIZYGOUS_MIN_PASS_DP = DIPLOID_MIN_PASS_DP // 2
# Printed under every APOE diplotype, here and in Step 8's couple summary (owner decision D-10)
APOE_CONTEXT = (
    "APOE modifies risk for cholesterol levels and late-onset Alzheimer's disease; it does not diagnose either."
)


def coverage_min_pass_dp(chrom: str, exons: list[tuple[int, int]], sex: str) -> int:
    """Depth cutoff for a gene's CDS coverage: 5x for a male's hemizygous chrX gene (no CDS base in a
    pseudoautosomal region), else 10x. `exons` are 0-based half-open; `sex` is 'M', 'F' or '' (unknown,
    judged as diploid). A gene with any CDS base in a PAR is judged as diploid."""
    if sex != "M" or chrom not in ("X", "chrX"):
        return DIPLOID_MIN_PASS_DP
    in_par = any(s < b and e >= a for s, e in exons for a, b in GRCH38_X_PARS)
    return DIPLOID_MIN_PASS_DP if in_par else HEMIZYGOUS_MIN_PASS_DP


def load_clinvar_plp_genes(clinvar_vcf: Path) -> set[str]:
    genes: set[str] = set()
    with pysam.VariantFile(str(clinvar_vcf)) as cvf:
        for rec in cvf:
            clnsig = str(rec.info.get("CLNSIG") or "").lower()
            if "conflicting" in clnsig or "pathogenic" not in clnsig:
                continue
            rev = str(rec.info.get("CLNREVSTAT") or "")
            if "no_assertion" in rev or "no_classification" in rev:
                continue
            gi = str(rec.info.get("GENEINFO") or "")
            for item in gi.split("|"):
                sym = item.split(":")[0].strip()
                if sym:
                    genes.add(sym)
    return genes


def _sv_annotation_note(genes: list[str], source: str) -> str:
    poly_notes = [KNOWN_POLYMORPHIC_SV_GENES[g] for g in genes if g in KNOWN_POLYMORPHIC_SV_GENES]
    if poly_notes:
        return poly_notes[0]
    if source == "Canvas_CNV":
        return "Exonic CNV overlap"
    return "Exonic SV overlap (verify in IGV/BAM if actionable)"


def run_exonic_cnv_sv_filter(
    cnv_vcf: Path,
    sv_vcf: Path,
    cds_by_chrom: dict[str, list[tuple[int, int, str]]],
    clinvar_genes: set[str],
) -> list[dict[str, Any]]:
    """Intersect Canvas CNVs & Manta SVs against GENCODE CDS of clinical genes."""
    clinical_genes = clinvar_genes | ACMG_SF_GENES
    clin_cds: dict[str, list[tuple[int, int, str]]] = {
        chrom: [x for x in ivs if x[2] in clinical_genes]
        for chrom, ivs in cds_by_chrom.items()
    }

    def overlapping_cds_genes(chrom: str, start: int, end: int) -> list[str]:
        found: set[str] = set()
        for c_start, c_end, gene in clin_cds.get(chrom, []):
            if c_end <= start:
                continue
            if c_start >= end:
                break
            found.add(gene)
        return sorted(found)

    results: list[dict[str, Any]] = []
    canvas_pass_cnvs: dict[str, list[tuple[int, int, str]]] = defaultdict(list)

    # 1. Canvas PASS CNVs (LOSS / GAIN)
    with pysam.VariantFile(str(cnv_vcf)) as vf:
        for rec in vf:
            if not rec.alts or rec.alts == (".",) or "Canvas:REF" in (rec.id or ""):
                continue
            flt = ";".join(rec.filter.keys()) if len(rec.filter) > 0 else "PASS"
            svtype = str(rec.info.get("SVTYPE") or "")
            if flt != "PASS" or svtype == "LOH":
                continue
            start0 = rec.pos - 1
            end = rec.stop or rec.info.get("END") or rec.pos
            canvas_pass_cnvs[rec.chrom].append((start0, end, rec.id or ""))
            genes = overlapping_cds_genes(rec.chrom, start0, end)
            if not genes:
                continue
            sample = next(iter(rec.samples.values()))
            acmg = [g for g in genes if g in ACMG_SF_GENES]
            results.append({
                "source": "Canvas_CNV",
                "chrom": rec.chrom,
                "start": rec.pos,
                "end": end,
                "length_bp": end - rec.pos,
                "svtype": "LOSS" if "LOSS" in (rec.id or "") else "GAIN",
                "call_id": rec.id,
                "gt_or_cn": f"CN={sample.get('CN')}",
                "qual_or_qs": round(float(sample.get("QS") or rec.qual or 0), 1),
                "support": f"BC={sample.get('BC')};RC={sample.get('RC')}",
                "acmg_cds_genes": ",".join(acmg),
                "n_cds_genes": len(genes),
                "cds_genes": ",".join(genes),
                "note": _sv_annotation_note(genes, "Canvas_CNV"),
            })

    # 2. Manta PASS SVs overlapping CDS (require >=50% reciprocal Canvas support for DEL/DUP > 1 Mb)
    dropped_mega = 0
    with pysam.VariantFile(str(sv_vcf)) as vf:
        for rec in vf:
            if rec.chrom not in PRIMARY_CHROMS_SET:
                continue
            flt = ";".join(rec.filter.keys()) if len(rec.filter) > 0 else "PASS"
            if flt != "PASS":
                continue
            svtype = str(rec.info.get("SVTYPE") or "")
            if svtype == "BND":
                alt_str = ",".join(rec.alts or ())
                if any(k in alt_str for k in ("decoy", "random", "Un_")):
                    continue
                start0, end, length = rec.pos - 1, rec.pos, 1
            else:
                start0 = rec.pos - 1
                end = rec.stop or rec.info.get("END") or rec.pos
                svlen_raw = rec.info.get("SVLEN")
                if isinstance(svlen_raw, (tuple, list)) and svlen_raw:
                    length = abs(int(svlen_raw[0]))
                elif svlen_raw is not None:
                    length = abs(int(svlen_raw))
                else:
                    length = abs(end - rec.pos)

            if svtype in ("DEL", "DUP") and length > 1_000_000:
                max_rec_ov = max(
                    (
                        reciprocal_overlap(start0, end, c_s, c_e)
                        for c_s, c_e, _ in canvas_pass_cnvs.get(rec.chrom, [])
                    ),
                    default=0.0,
                )
                if max_rec_ov < 0.50:
                    dropped_mega += 1
                    continue

            genes = overlapping_cds_genes(rec.chrom, start0, end)
            if not genes:
                continue
            sample = next(iter(rec.samples.values()))
            gt = sample.get("GT")
            gt_str = "/".join("." if a is None else str(a) for a in gt) if gt else "./."
            acmg = [g for g in genes if g in ACMG_SF_GENES]
            results.append({
                "source": "Manta_SV",
                "chrom": rec.chrom,
                "start": rec.pos,
                "end": end,
                "length_bp": length,
                "svtype": svtype,
                "call_id": rec.id,
                "gt_or_cn": gt_str,
                "qual_or_qs": round(float(rec.qual), 1) if rec.qual is not None else None,
                "support": f"PR={sample.get('PR')};SR={sample.get('SR')}",
                "acmg_cds_genes": ",".join(acmg),
                "n_cds_genes": len(genes),
                "cds_genes": ",".join(genes),
                "note": _sv_annotation_note(genes, "Manta_SV"),
            })

    print(
        f"[Exonic CNV/SV] {len(results)} coding-exon clinical overlaps retained "
        f"({dropped_mega} unconfirmed Manta mega-SVs >1 Mb filtered out)."
    )
    return results


def run_gvcf_coverage_audit(
    gvcf_path: Path,
    cds_by_gene: dict[str, tuple[str, list[tuple[int, int]]]],
    sample_carrier_genes: set[str],
    sex: str = "",
) -> list[dict[str, Any]]:
    """Compute per-gene CDS coverage >=10x (PASS, conservative MinDP), >=1x, and 0x. For a male (`sex`
    'M'), a hemizygous chrX gene is judged at 5x instead (coverage_min_pass_dp)."""
    audit_genes: dict[str, str] = {}
    for g in sorted(ACMG_SF_GENES):
        audit_genes[g] = f"ACMG_SF_{ACMG_SF_VERSION}"
    for g, cat in CARRIER_AND_BLINDSPOT_GENES.items():
        audit_genes[g] = f"ACMG+{cat}" if g in audit_genes else cat
    for g in sorted(sample_carrier_genes):
        if g not in audit_genes:
            audit_genes[g] = "Sample_Carrier_Hit"
        elif "Carrier_Hit" not in audit_genes[g]:
            audit_genes[g] = f"{audit_genes[g]}+Sample_Carrier_Hit"

    rows: list[dict[str, Any]] = []
    with pysam.VariantFile(str(gvcf_path)) as gvf:
        for gene, panel in sorted(audit_genes.items()):
            entry = cds_by_gene.get(gene)
            if not entry:
                rows.append({
                    "gene": gene,
                    "panel": panel,
                    "chrom": "NOT_IN_GTF",
                    "n_cds_exons": 0,
                    "cds_bp": 0,
                    "pct_ge_10x": 0.0,
                    "pct_ge_1x": 0.0,
                    "pct_0x_nocall": 100.0,
                })
                continue
            chrom, exons = entry
            min_dp = coverage_min_pass_dp(chrom, exons, sex)
            try:
                cov = compute_gene_gvcf_coverage(gvf, chrom, exons, min_pass_dp=min_dp)
            except ValueError:
                # Contig absent from the gVCF header (e.g. no MT contig): every CDS base is a
                # no-call, as in the marker lookup below
                cds_bp = sum(e - s for s, e in exons)
                cov = {"cds_bp": cds_bp, "pct_ge_10x": 0.0, "pct_ge_1x": 0.0, "pct_0x_nocall": 100.0}
            rows.append({
                "gene": gene,
                "panel": panel,
                "chrom": chrom,
                "n_cds_exons": len(exons),
                "cds_bp": cov["cds_bp"],
                "pct_ge_10x": cov["pct_ge_10x"],
                "pct_ge_1x": cov["pct_ge_1x"],
                "pct_0x_nocall": cov["pct_0x_nocall"],
            })

    rows.sort(key=lambda x: (x["pct_ge_10x"], x["gene"]))
    print(f"[Coverage Audit] Audited {len(rows)} ACMG/carrier/blind-spot genes (strict PASS + MinDP >= 10x).")
    return rows


def _is_reference_record(rec: pysam.VariantRecord, sample: Any) -> bool:
    """True for a gVCF reference block, or a site genotyped 0/0. A record that calls another ALT is neither."""
    gt = sample.get("GT") or ()
    real_alts = [a for a in rec.alts or () if not a.startswith("<") and a not in (".", "*")]
    if real_alts:
        return bool(gt) and all(a == 0 for a in gt)
    return not any(a for a in gt)


def _calls_another_alt(rec: pysam.VariantRecord, sample: Any) -> bool:
    """True when the genotype holds a real ALT allele; a symbolic one (<NON_REF>) says nothing about the base."""
    alts = rec.alts or ()
    return any(a and a <= len(alts) and not alts[a - 1].startswith("<") and alts[a - 1] != "." for a in sample.get("GT") or ())


def _apoe_marker_text(status: str, gt_str: str, dp: int | None) -> str:
    """Genotype text an APOE marker feeds into derive_apoe_diplotype. As on the medication card (lib/pgx.py
    _alt_dosage), a low-confidence variant (not PASS) or a reference call below 10x or not PASS is no call, so
    the diplotype comes out unresolved rather than built from an allele the caller did not confirm. Step 8's
    _marker_cell applies the same rule."""
    if status == "VARIANT_LOW_CONFIDENCE":
        return "no call (low quality)"
    if status == "REF_LOW_DP":
        return "no call (low quality)" if dp is not None and dp >= 10 else "no call (low depth)"
    return gt_str


def run_targeted_marker_genotyping(
    gvcf_path: Path,
    norm_vcf_path: Path,
) -> tuple[list[dict[str, Any]], str]:
    """Directly genotype canonical clinical, PGx, and common-trait markers in VCF + gVCF."""
    rows: list[dict[str, Any]] = []
    apoe_gts: dict[str, str] = {}

    with pysam.VariantFile(str(norm_vcf_path)) as nvf, pysam.VariantFile(str(gvcf_path)) as gvf:
        # A tabix index lists only contigs that carry records; fetch() raises on any other contig. No calls on a
        # contig (often MT) still leaves the gVCF to say whether the site was covered.
        var_contigs = set(nvf.index.keys()) if nvf.index is not None else None
        for category, gene, rsid, chrom, pos, ref, alt, desc in TARGETED_MARKERS:
            gt_str = "0/0 (REF)"
            dp = None
            gq = None
            ab = None
            flt = "PASS"
            status = "REF_CONFIRMED"

            found_var = False
            no_calls = var_contigs is not None and chrom not in var_contigs
            var_recs = [] if no_calls else list(nvf.fetch(chrom, pos - 1, pos + len(ref)))
            try:
                gvcf_recs = list(gvf.fetch(chrom, pos - 1, pos))
            except ValueError:
                gvcf_recs = []  # contig absent from the gVCF: not covered
            for rec in var_recs:
                if rec.pos == pos and rec.ref == ref and rec.alts and alt in rec.alts:
                    sample = next(iter(rec.samples.values()))
                    gt = sample.get("GT")
                    alt_idx = rec.alts.index(alt) + 1
                    if not gt or alt_idx not in gt:
                        continue
                    gt_str = "/".join("." if a is None else str(a) for a in gt)
                    dp = sample.get("DP")
                    if dp is None:
                        dp = rec.info.get("DP")
                    gq = sample.get("GQ")
                    ad = sample.get("AD")
                    if (
                        ad and len(ad) > alt_idx and ad[0] is not None and ad[alt_idx] is not None
                        and (ad[0] + ad[alt_idx]) > 0
                    ):
                        ab = round(ad[alt_idx] / (ad[0] + ad[alt_idx]), 3)
                    flt = ";".join(rec.filter.keys()) if len(rec.filter) > 0 else "PASS"
                    status = "VARIANT_PRESENT" if record_is_pass(rec) else "VARIANT_LOW_CONFIDENCE"
                    found_var = True
                    break

            if not found_var:
                best_pass_dp = None
                best_any_dp = None
                best_any_flt = "NO_CALL"
                other_alt = False
                for rec in gvcf_recs:
                    r_start = rec.pos
                    r_end = rec.stop or rec.info.get("END") or rec.pos
                    if r_start <= pos <= r_end:
                        sample = next(iter(rec.samples.values()))
                        if not _is_reference_record(rec, sample):
                            other_alt = other_alt or _calls_another_alt(rec, sample)
                            continue
                        d = record_effective_min_dp(rec, sample)
                        is_pass = record_is_pass(rec)
                        if is_pass and (best_pass_dp is None or d > best_pass_dp):
                            best_pass_dp = d
                        if best_any_dp is None or d > best_any_dp:
                            best_any_dp = d
                            best_any_flt = ";".join(rec.filter.keys()) if len(rec.filter) > 0 else "PASS"
                if best_pass_dp is not None:
                    dp = best_pass_dp
                    flt = "PASS"
                else:
                    dp = best_any_dp
                    flt = best_any_flt
                if dp is None:
                    gt_str = "./."
                    status = "DIFFERENT_ALT" if other_alt else "NOT_COVERED"
                elif dp < 10 or flt != "PASS":
                    status = "REF_LOW_DP"

            if rsid in ("rs429358", "rs7412"):
                apoe_gts[rsid] = _apoe_marker_text(status, gt_str, dp)

            rows.append({
                "category": category,
                "gene": gene,
                "rsid": rsid,
                "locus": f"{chrom}:{pos} {ref}>{alt}",
                "status": status,
                "gt": gt_str,
                "dp": dp,
                "gq": gq,
                "ab": ab,
                "filter": flt,
                "description": desc,
            })

    apoe_diplotype = derive_apoe_diplotype(
        apoe_gts.get("rs429358", ""), apoe_gts.get("rs7412", "")
    )
    return rows, apoe_diplotype


def summarize_risk_and_drug(risk_tsv: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    if not risk_tsv.exists() or risk_tsv.stat().st_size <= 2:
        return pd.DataFrame(), pd.DataFrame()
    # Step 4 writes blank cells for an empty CLNDN, gene or QC value; keep them blank rather than NaN,
    # which the report tables would print as "nan"
    df = pd.read_csv(risk_tsv, sep="\t", dtype=str, keep_default_na=False)
    if df.empty:
        return pd.DataFrame(), pd.DataFrame()
    df["clinvar_stars_num"] = pd.to_numeric(df["clinvar_stars"], errors="coerce").fillna(0).astype(int)
    drug_df = df[df["clnsig"].str.contains("drug_response", case=False, na=False)].copy()
    drug_df = drug_df.sort_values(["clinvar_stars_num", "gene"], ascending=[False, True])
    risk_df = df[
        ~df["clnsig"].str.contains("drug_response", case=False, na=False)
        # Same terms Step 4 routes here (classify_clnsig): `association` is shown, not only counted (S0308-9), and so
        # are Established_risk_allele and Likely_risk_allele (D-17); Uncertain_risk_allele matches none of them
        & df["clnsig"].str.contains("|".join(CLINVAR_RISK_TERMS), case=False, na=False, regex=True)
    ].copy()
    risk_df = risk_df.sort_values(["clinvar_stars_num", "gene"], ascending=[False, True])
    return drug_df, risk_df


# Rows shown in the drug-response and risk-factor tables; the rest stay in snp_indel_risk_or_drug.tsv
RISK_TABLE_MAX_ROWS = 30


def table_rows_note(shown: int, total: int, tsv_name: str, empty_text: str = "_None._") -> list[str]:
    """The line under a capped table (REP-23): why it is empty, or how many rows were cut and where the rest are."""
    if total == 0:
        return [empty_text]
    if shown < total:
        return ["", f"_Showing the first {shown} of {total}; the full list is in `{tsv_name}`._"]
    return []


def deep_dive_bottom_line(n_exonic_sv: int, n_low_cov: int, n_drug: int, n_risk: int) -> list[str]:
    """The deep dive's bottom line (D-16): the counts behind sections 1, 2, 4 and 5."""
    return bottom_line([
        f"{count_phrase(n_exonic_sv, 'coding-exon CNV/SV overlap', 'coding-exon CNV/SV overlaps')} in clinical genes (section 1)",
        f"{count_phrase(n_low_cov, 'gene', 'genes')} not fully checked (section 2)",
        f"{count_phrase(n_drug, 'ClinVar drug-response hit', 'ClinVar drug-response hits')} (section 4)",
        f"{count_phrase(n_risk, 'ClinVar risk-factor or protective hit', 'ClinVar risk-factor or protective hits')} "
        "(section 5)",
    ])


def _render_marker_table(rows: list[dict[str, Any]]) -> list[str]:
    lines = [
        "| Gene | rsID | Locus (GRCh38) | Status | Genotype | DP | GQ | AB | Description |",
        "|---|---|---|---|---|---:|---:|---:|---|",
    ]
    for r in rows:
        bold = "**" if r["status"] == "VARIANT_PRESENT" else ""
        lines.append(
            f"| {bold}{r['gene']}{bold} | {r['rsid']} | `{r['locus']}` | {bold}{r['status']}{bold} | "
            f"`{r['gt']}` | {r['dp'] if r['dp'] is not None else '-'} | "
            f"{r['gq'] if r['gq'] is not None else '-'} | {r['ab'] if r['ab'] is not None else '-'} | {r['description']} |"
        )
    return lines


def main() -> None:
    parser = argparse.ArgumentParser(description="Run deep-dive exonic CNV/SV, gVCF coverage & PGx audit.")
    parser.add_argument("--sample", required=True, help="Sample label from config/samples.tsv (e.g. partner_a, partner_b)")
    args = parser.parse_args()

    processed_dir = REPO_ROOT / "data" / "processed" / args.sample
    reports_dir = REPO_ROOT / "results" / "reports" / args.sample
    reports_dir.mkdir(parents=True, exist_ok=True)

    cds_bed, gencode_release = resolve_gencode_cds(REFERENCE_DIR)
    clinvar_vcf = REFERENCE_DIR / "clinvar_GRCh38.norm.vcf.gz"
    cnv_vcf = processed_dir / "cnv.vcf.gz"
    sv_vcf = processed_dir / "sv.vcf.gz"
    gvcf = processed_dir / "snp_indel.genome.vcf.gz"
    norm_vcf = processed_dir / "snp_indel.variants.norm.vcf.gz"
    risk_tsv = reports_dir / "snp_indel_risk_or_drug.tsv"
    enriched_json = reports_dir / "carrier_screen_enriched.json"

    ref_meta = get_reference_metadata(REFERENCE_DIR)
    raw_cnv_sv_non_artifact: int | None = None
    sample_carrier_genes: set[str] = set()
    clinvar_genes: set[str] = set()
    if enriched_json.exists():
        with open(enriched_json, encoding="utf-8") as f:
            edata = json.load(f)
        raw_cnv_sv_non_artifact = edata.get("cnv_sv_non_artifact")
        if isinstance(edata.get("clinvar_plp_genes"), list):
            clinvar_genes = set(edata["clinvar_plp_genes"])
        for bname in ("carrier_ar_xl", "incidental_ad_acmg", "hom_hemi_comphet", "plp_unknown_moi"):
            for r in edata.get("buckets", {}).get(bname, []):
                if r.get("gene") and r.get("artifact_flag", "OK") == "OK":
                    sample_carrier_genes.add(r["gene"])

    print(f"[Step 7: {args.sample}] Loading GENCODE {gencode_release} CDS intervals...")
    cds_by_chrom, cds_by_gene = load_gencode_cds(cds_bed)
    print(f"[Step 7] Loaded CDS for {len(cds_by_gene):,} genes.")

    if clinvar_genes:
        print(f"[Step 7] Reusing {len(clinvar_genes):,} ClinVar P/LP (>=1*) genes from Step 4.")
    else:
        print("[Step 7] Indexing ClinVar P/LP (>=1*) gene symbols...")
        clinvar_genes = load_clinvar_plp_genes(clinvar_vcf)

    exonic_svs = run_exonic_cnv_sv_filter(cnv_vcf, sv_vcf, cds_by_chrom, clinvar_genes)
    pd.DataFrame(exonic_svs).to_csv(
        reports_dir / "cnv_sv_exonic_clinical.tsv", sep="\t", index=False
    )

    sex = read_sample_sex(REPO_ROOT / "config" / "samples.tsv", args.sample)
    cov_rows = run_gvcf_coverage_audit(gvcf, cds_by_gene, sample_carrier_genes, sex=sex)
    cov_df = pd.DataFrame(cov_rows)
    cov_df.to_csv(reports_dir / "gvcf_coding_coverage_audit.tsv", sep="\t", index=False)

    marker_rows, apoe_diplotype = run_targeted_marker_genotyping(gvcf, norm_vcf)
    pd.DataFrame(marker_rows).to_csv(
        reports_dir / "targeted_markers.tsv", sep="\t", index=False
    )
    # Step 10 BAM calls, unless the Step 3 identity QC failed for this sample. The card dates them with the BAM run
    # they come from, labels them medium confidence when that run was on another alignment file than the current
    # link's (Step 3 could not check the new file yet), and names them withheld when the identity QC failed.
    bam_payload = load_bam_results(reports_dir) or {}
    bam_withheld = None if bam_results_usable(reports_dir) else BAM_WITHHELD_IDENTITY_QC
    pgx_entries = interpret_pgx_profile(
        marker_rows,
        cyrius_cyp2d6=bam_payload.get("cyrius_cyp2d6"),
        sex=sex,
        hla=bam_payload.get("hla_t1k"),
        ugt1a1_ta=bam_payload.get("ugt1a1_ta_repeat"),
        bam_run_date=bam_run_date_of(bam_payload),
        bam_medium_confidence=bool(bam_payload) and bam_target_changed(reports_dir),
    )
    # identity_qc as loaded (None with no QC file), so Step 11's re-render of this card matches it
    pgx_card_md = render_pgx_medication_card(
        args.sample, ref_meta, pgx_entries, bam_withheld=bam_withheld, identity_qc=load_identity_qc(reports_dir)
    )
    pgx_card_path = reports_dir / "pgx_medication_card.md"
    pgx_card_path.write_text(pgx_card_md, encoding="utf-8")
    pd.DataFrame(pgx_entries).to_csv(
        reports_dir / "pgx_medication_card.tsv", sep="\t", index=False
    )
    print(f"[Step 7: {args.sample}] CPIC Medication Card written to {pgx_card_path}")
    drug_df, risk_df = summarize_risk_and_drug(risk_tsv)

    acmg_cov = cov_df[cov_df["panel"].str.contains("ACMG")]
    low_cov = cov_df[cov_df["pct_ge_10x"] < REDUCED_SENSITIVITY_PCT]
    gene_body_note = (
        f" (down from {raw_cnv_sv_non_artifact} gene-body overlaps after restricting to CDS exons and filtering unconfirmed Manta mega-SVs >1 Mb lacking ≥50% reciprocal Canvas CNV support)"
        if raw_cnv_sv_non_artifact is not None
        else ""
    )

    md = [
        *report_heading(
            f"Personal 30x WGS Deep-Dive Audit ({args.sample.title()}): Exonic CNV/SV, gVCF Coverage & PGx/Risk Markers",
            args.sample, reports_dir, ref_meta["run_date"],
        ),
        "",
        f"**Run Date:** {ref_meta['run_date']} | **ClinVar:** {ref_meta['clinvar_date']} | "
        f"**GenCC:** {ref_meta['gencc_date']} | **ACMG SF:** {ref_meta['acmg_sf_version']} | **GENCODE:** {ref_meta['gencode_release']}",
        "",
        *deep_dive_bottom_line(len(exonic_svs), len(low_cov), len(drug_df), len(risk_df)),
        f"## 1. Coding-Exon (GENCODE {ref_meta['gencode_release']} CDS) CNV & SV Clinical Overlaps",
        f"- **Retained coding-exon overlaps in ClinVar P/LP / ACMG SF {ACMG_SF_VERSION} genes:** **{len(exonic_svs)}**{gene_body_note}.",
        "",
    ]

    if exonic_svs:
        md.append("| Source | Type | Region (GRCh38) | Size | GT/CN | Support | ACMG CDS Genes | CDS Genes Overlapped | Note |")
        md.append("|---|---|---|---:|---|---|---|---|---|")
        for r in exonic_svs:
            sz = f"{r['length_bp']/1000:,.1f} kb" if r["length_bp"] >= 1000 else f"{r['length_bp']} bp"
            gene_list = [g for g in str(r["cds_genes"]).split(",") if g]
            genes_preview = ",".join(gene_list[:15]) + ("..." if len(gene_list) > 15 else "")
            md.append(
                f"| {r['source']} | {r['svtype']} | `{r['chrom']}:{r['start']:,}-{r['end']:,}` | "
                f"{sz} | `{r['gt_or_cn']}` | {r['support']} | **{r['acmg_cds_genes'] or '-'}** | "
                f"{genes_preview} ({r['n_cds_genes']}) | {r['note']} |"
            )
    else:
        md.append(f"_No coding-exon CNV/SV overlaps detected in ClinVar P/LP or ACMG SF {ACMG_SF_VERSION} genes._")

    md.extend([
        "",
        f"## 2. gVCF Coding Coverage Audit (ACMG SF {ACMG_SF_VERSION} + Carrier & Blind-Spot Panel)",
        f"- **ACMG SF {ACMG_SF_VERSION} ({len(ACMG_SF_GENES)} genes):** median **{acmg_cov['pct_ge_10x'].median():.2f}%** of CDS bases at ≥10x (`FILTER == PASS`, conservative `MinDP`); **{int((acmg_cov['pct_ge_10x'] >= 98.0).sum())}/{len(ACMG_SF_GENES)}** genes have ≥98% CDS at ≥10x.",
        f"- **Genes with <95% CDS at ≥10x (`PASS`)** (confirms where short-read WGS has reduced sensitivity / blind spots):",
        "",
    ])
    if low_cov.empty:
        md.append(f"_None: every audited gene has ≥{REDUCED_SENSITIVITY_PCT:g}% of its CDS at ≥10x (`PASS`)._")
    else:
        md.extend([
            "| Gene | Panel | Chrom | CDS Exons | CDS bp | ≥10x (`PASS`) % | ≥1x % | 0x / No-Call % |",
            "|---|---|---|---:|---:|---:|---:|---:|",
        ])
    for _, r in low_cov.iterrows():
        md.append(
            f"| **{r['gene']}** | {r['panel']} | {r['chrom']} | {r['n_cds_exons']} | "
            f"{r['cds_bp']:,} | **{r['pct_ge_10x']:.2f}%** | {r['pct_ge_1x']:.2f}% | {r['pct_0x_nocall']:.2f}% |"
        )

    md.extend([
        "",
        f"_Full {len(cov_df)}-gene table in `gvcf_coding_coverage_audit.tsv`, in this sample's report folder._",
        "",
        "## 3. Targeted Canonical Clinical, Pharmacogenomic & Trait Markers",
        f"- **Derived *APOE* Diplotype:** **`{apoe_diplotype}`**",
        f"- _{APOE_CONTEXT}_",
        "",
        "### 3a. Clinical Risk & Core Carrier Markers",
        *_render_marker_table([r for r in marker_rows if r["category"] == "clinical"]),
        "",
        "### 3b. Pharmacogenomics (CPIC Tier-1 & Drug Safety Markers)",
        *_render_marker_table([r for r in marker_rows if r["category"] == "pgx"]),
        "",
        "### 3c. Common / Non-Actionable Traits (Informational Only)",
        *_render_marker_table([r for r in marker_rows if r["category"] == "common_trait"]),
        "",
        f"## 4. ClinVar Drug-Response Hits (`{len(drug_df)}` total in `snp_indel_risk_or_drug.tsv`)",
    ])
    drug_shown = drug_df.head(RISK_TABLE_MAX_ROWS)
    if not drug_shown.empty:
        md.extend([
            "| Gene | rsID | GT | QC (DP/GQ/AB) | ClinVar Stars | Drug / Trait |",
            "|---|---|---|---|---:|---|",
        ])
    for _, r in drug_shown.iterrows():
        cond = condition_cell(r.get("clndn", ""), limit=90)
        md.append(
            f"| **{r.get('gene') or '.'}** | {r.get('rsid') or '.'} | `{r.get('gt') or '.'}` | "
            f"{r.get('qc_tier')} ({qc_triplet(r)}) | {r['clinvar_stars_num']}★ | {md_cell(cond)} |"
        )

    md.extend(table_rows_note(len(drug_shown), len(drug_df), "snp_indel_risk_or_drug.tsv"))

    risk_rated = risk_df[risk_df["clinvar_stars_num"] >= 1] if not risk_df.empty else risk_df
    risk_shown = risk_rated.head(RISK_TABLE_MAX_ROWS)
    md.extend([
        "",
        f"## 5. ClinVar Risk-Factor / Protective Hits (`{len(risk_df)}` total; showing ≥1★)",
        "_Includes ClinVar `association` records._",
        "",
    ])
    if not risk_shown.empty:
        md.extend([
            "| Gene | rsID | GT | ClinVar Sig | Stars | Condition / Trait |",
            "|---|---|---|---|---:|---|",
        ])
    for _, r in risk_shown.iterrows():
        cond = condition_cell(r.get("clndn", ""), limit=90)
        md.append(
            f"| **{r.get('gene') or '.'}** | {r.get('rsid') or '.'} | `{r.get('gt') or '.'}` | "
            f"{md_cell(r.get('clnsig', ''))} | {r['clinvar_stars_num']}★ | {md_cell(cond)} |"
        )
    unrated = len(risk_df) - len(risk_rated)
    if risk_rated.empty and unrated:
        md.append(f"_None with ≥1★; the {unrated} with 0★ are in `snp_indel_risk_or_drug.tsv`._")
    else:
        md.extend(table_rows_note(len(risk_shown), len(risk_rated), "snp_indel_risk_or_drug.tsv"))

    out_md = reports_dir / "deep_dive_report.md"
    out_md.write_text("\n".join(md), encoding="utf-8")
    print(f"[Step 7: {args.sample}] Deep-dive report written to {out_md}")


if __name__ == "__main__":
    main()
