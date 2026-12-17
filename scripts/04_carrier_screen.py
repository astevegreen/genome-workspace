#!/usr/bin/env python3
"""
Step 4: Clinical Pathology & Carrier Screening Pipeline (Offline / Local)
Intersects normalized personal SNP/indel, CNV, and SV VCFs against normalized
NCBI ClinVar GRCh38, maps Mode of Inheritance via GenCC + ACMG SF v3.3 (84 genes),
computes call QC tiers, and stratifies findings into clinical buckets.
"""

from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import sys
import tempfile
from collections import defaultdict
from collections.abc import Callable
from pathlib import Path
from typing import Any

import pandas as pd
import pysam

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from lib.constants import (
    ACMG_SF_BIALLELIC,
    ACMG_SF_GENES,
    ACMG_SF_HFE_C282Y,
    ACMG_SF_VERSION,
    GENCC_MIN_GENES,
    GENCODE_CDS_BED_NAME as GENCODE_CDS_BED_NAME,  # re-exported for the tests
    PRIMARY_CHROMS_SET,
)
from lib.genomics import (
    classify_clnsig,
    extract_genes,
    gencc_file_problem,
    get_reference_metadata,
    load_gencc_moi,
    load_gencode_cds,
    parse_info_str,
    parse_revstat_stars,
    resolve_gencode_gene_bounds,
    resolve_gene_moi,
)

REPO_ROOT = SCRIPT_DIR.parent
REFERENCE_DIR = REPO_ROOT / "data" / "reference"

_CATEGORY_PRIORITY = {"PLP": 3, "CONFLICTING_PLP": 2, "RISK_OR_DRUG": 1}

# QC tiers whose het calls count toward a potential compound het (S0308-2); a LOW_CONFIDENCE call does not
COMPHET_QC_TIERS = frozenset({"HIGH", "MODERATE"})
_QC_TIER_RANK = {"HIGH": 0, "MODERATE": 1, "LOW_CONFIDENCE": 2}

# D-4 (F-03): the note a single het carries when it is filed as carrier status rather than as a dominant finding
GENCC_AD_AR_CARRIER_NOTE = (
    "GenCC also lists a dominant form of this condition. One variant is reported here as carrier status; "
    "a genetic counsellor can say whether the dominant form applies."
)
ACMG_SF_BIALLELIC_CARRIER_NOTE = (
    "ACMG reports this gene only when two variants are found (HFE: only p.C282Y homozygotes). "
    "One variant is carrier status."
)

# Genotype quality a call needs; a call with no GQ counts as below it. Step 5's LoF scan uses the same rule (DEC-4)
MIN_GQ = 20


def gq_below_min(gq: Any) -> bool:
    """True when a call's GQ is missing or below MIN_GQ."""
    return gq is None or gq < MIN_GQ


def evaluate_personal_call(rec: pysam.VariantRecord, alt_idx: int | None = None) -> dict[str, Any]:
    """Compute zygosity, depth/GQ/allele-balance metrics, and transparent QC tier.

    `alt_idx` is the GT index of the ALT being scored; by default the first ALT the sample carries. A call with two
    different ALTs (1/2 at an unsplit site) is HET for each of them, with a note in `qc_notes`.
    """
    sample = next(iter(rec.samples.values()))
    gt = sample.get("GT")
    gt_str = "/".join("." if a is None else str(a) for a in gt) if gt else "./."
    non_ref_count = sum(1 for a in (gt or ()) if a is not None and a > 0)
    ploidy = len(gt) if gt else 0
    called_alts = sorted({a for a in (gt or ()) if a is not None and a > 0})
    if alt_idx is None:
        alt_idx = called_alts[0] if called_alts else 1
    two_alts = ploidy == 2 and len(called_alts) == 2

    if ploidy == 1 and non_ref_count == 1:
        zygosity = "HEMI_ALT"
    elif ploidy == 2 and non_ref_count == 2 and not two_alts:
        zygosity = "HOM_ALT"
    elif two_alts or (ploidy == 2 and non_ref_count == 1):
        zygosity = "HET"
    else:
        zygosity = f"OTHER({gt_str})"

    flt = ";".join(rec.filter.keys()) if len(rec.filter) > 0 else "PASS"
    dp = sample.get("DP")
    if dp is None:
        dp = rec.info.get("DP")
    gq = sample.get("GQ")
    ad = sample.get("AD")
    ad_ref = ad[0] if ad and len(ad) >= 1 else None
    ad_alt = ad[alt_idx] if ad and len(ad) > alt_idx else None
    ab = None
    if ad_ref is not None and ad_alt is not None:
        # With two ALTs called, the other ALT's reads belong in the denominator, or each would look homozygous
        other = sum(ad[a] or 0 for a in called_alts if a != alt_idx and a < len(ad)) if two_alts else 0
        if ad_ref + ad_alt + other > 0:
            ab = round(ad_alt / (ad_ref + ad_alt + other), 3)
    mq = rec.info.get("MQ")

    reasons: list[str] = []
    if flt != "PASS":
        reasons.append(f"FILTER={flt}")
    min_dp = 6 if zygosity == "HEMI_ALT" else 10
    if dp is None or dp < min_dp:
        reasons.append(f"DP={dp}<{min_dp}")
    if gq_below_min(gq):
        reasons.append(f"GQ={gq}<{MIN_GQ}")
    if ab is not None:
        if zygosity == "HET" and (ab < 0.25 or ab > 0.75):
            reasons.append(f"AB={ab}")
        elif zygosity in ("HOM_ALT", "HEMI_ALT") and ab < 0.85:
            reasons.append(f"AB={ab}")

    if flt != "PASS" or (ab is not None and ab < 0.20) or (dp is not None and dp < 6):
        qc_tier = "LOW_CONFIDENCE"
    elif reasons:
        qc_tier = "MODERATE"
    else:
        qc_tier = "HIGH"

    notes = reasons + ([f"two different ALTs at this site (GT={gt_str})"] if two_alts else [])
    return {
        "gt": gt_str,
        "zygosity": zygosity,
        "filter": flt,
        "qual": round(float(rec.qual), 1) if rec.qual is not None else None,
        "dp": dp,
        "gq": gq,
        "ad_ref": ad_ref,
        "ad_alt": ad_alt,
        "ab": ab,
        "mq": mq,
        "qc_tier": qc_tier,
        "qc_notes": "; ".join(notes) if notes else "OK",
    }


def load_clinvar_index(
    clinvar_vcf: Path,
    custom_vcf: Path | None = None,
) -> tuple[
    dict[tuple[str, int, str, str], dict[str, Any]],
    dict[str, list[tuple[int, int, str, int]]],
    list[str],
]:
    """
    Single-pass loader for ClinVar (and optional custom clinical VCF) that builds:
      1. clin_index: {(chrom, pos, ref, alt): clinical metadata}
      2. gene_intervals: per-chrom span of each P/LP (>=1*) gene's ClinVar positions; main() widens it to the
         GENCODE gene bounds (widen_to_gencode_gene_bounds) before CNV/SV overlap screening
      3. clinvar_plp_genes: sorted list of >=1* P/LP gene symbols (reused by Step 7)
    """
    print(f"[ClinVar] Single-pass indexing from {clinvar_vcf.name}...")
    clin_index: dict[tuple[str, int, str, str], dict[str, Any]] = {}
    clin_counts: dict[str, int] = defaultdict(int)
    gene_bounds: dict[tuple[str, str], list[int]] = {}
    gene_plp_counts: dict[tuple[str, str], int] = defaultdict(int)
    plp_genes_set: set[str] = set()

    def _ingest_vcf(vcf_path: Path, is_custom: bool = False) -> None:
        with pysam.VariantFile(str(vcf_path)) as cvf:
            for rec in cvf:
                if rec.chrom not in PRIMARY_CHROMS_SET or not rec.alts:
                    continue
                clnsig = parse_info_str(rec.info.get("CLNSIG"))
                clnsigconf = parse_info_str(rec.info.get("CLNSIGCONF"))
                if is_custom and not clnsig:
                    clnsig = "Pathogenic"
                cat = classify_clnsig(clnsig, clnsigconf)
                if cat is None:
                    continue
                clin_counts[cat] += 1
                revstat, stars = parse_revstat_stars(rec.info.get("CLNREVSTAT"))
                if is_custom and stars == 0 and not revstat:
                    revstat = "custom_clinical_panel"
                    stars = 2
                geneinfo = parse_info_str(rec.info.get("GENEINFO"))
                genes = extract_genes(geneinfo)
                clndn = parse_info_str(rec.info.get("CLNDN"))
                mc = parse_info_str(rec.info.get("MC"))
                rs = parse_info_str(rec.info.get("RS"))

                if cat == "PLP" and stars >= 1:
                    end = rec.stop or rec.pos
                    for g in genes:
                        plp_genes_set.add(g)
                        k = (rec.chrom, g)
                        if k not in gene_bounds:
                            gene_bounds[k] = [rec.pos, end]
                        else:
                            if rec.pos < gene_bounds[k][0]:
                                gene_bounds[k][0] = rec.pos
                            if end > gene_bounds[k][1]:
                                gene_bounds[k][1] = end
                        gene_plp_counts[k] += 1

                for alt in rec.alts:
                    key = (rec.chrom, rec.pos, rec.ref, alt)
                    candidate = {
                        "clinvar_id": rec.id,
                        "clinvar_category": cat,
                        "clnsig": clnsig,
                        "clnsigconf": clnsigconf,
                        "clnrevstat": revstat,
                        "clinvar_stars": stars,
                        "genes": genes,
                        "gene_primary": genes[0] if genes else "",
                        "clndn": clndn,
                        "mc": mc,
                        "rsid_clinvar": f"rs{rs}" if rs else "",
                    }
                    existing = clin_index.get(key)
                    if existing is not None:
                        old_rank = (_CATEGORY_PRIORITY.get(existing["clinvar_category"], 0), existing["clinvar_stars"])
                        new_rank = (_CATEGORY_PRIORITY.get(cat, 0), stars)
                        if new_rank <= old_rank:
                            continue
                    clin_index[key] = candidate

    _ingest_vcf(clinvar_vcf, is_custom=False)
    if custom_vcf is not None and custom_vcf.exists():
        print(f"[Custom] Merging optional custom clinical panel: {custom_vcf.name}...")
        _ingest_vcf(custom_vcf, is_custom=True)

    gene_intervals: dict[str, list[tuple[int, int, str, int]]] = defaultdict(list)
    for (chrom, gene), (start, end) in gene_bounds.items():
        gene_intervals[chrom].append((start, end, gene, gene_plp_counts[(chrom, gene)]))
    for chrom in gene_intervals:
        gene_intervals[chrom].sort()

    print(
        f"[ClinVar] Indexed {len(clin_index):,} clinical alleles "
        f"(PLP={clin_counts['PLP']:,}, CONFLICTING_PLP={clin_counts['CONFLICTING_PLP']:,}, "
        f"RISK_OR_DRUG={clin_counts['RISK_OR_DRUG']:,}; {len(plp_genes_set):,} P/LP >=1* genes)"
    )
    return clin_index, gene_intervals, sorted(plp_genes_set)


def widen_to_gencode_gene_bounds(
    gene_intervals: dict[str, list[tuple[int, int, str, int]]],
    cds_bed_gz: Path,
    bounds: str = "CDS",
) -> dict[str, list[tuple[int, int, str, int]]]:
    """Widen each P/LP gene's interval from its ClinVar span to its GENCODE gene bounds (audit S0308-7).

    The ClinVar span runs only from a gene's first to its last >=1* P/LP position, so a CNV/SV elsewhere in the
    gene was missed. GENCODE bounds here are the first to last base of the gene on that chromosome, read from the
    4-column BED `cds_bed_gz`: main() passes the gene-bounds BED (whole `gene` features, UTRs included) when
    setup_references.sh has built it, and otherwise the CDS BED Steps 5, 7 and 8 use (coding exons and the introns
    between them; `bounds` names which, for the console line). The new
    interval is the union of those bounds and the ClinVar span, so it is never narrower than before (ClinVar
    positions in a UTR or promoter stay covered). The gene list itself is unchanged: only genes that already have
    a >=1* P/LP ClinVar entry are screened.

    Fallback: a gene with no CDS row on that chromosome (e.g. a non-coding gene, or a symbol GENCODE names
    differently) keeps its ClinVar span; a missing or unreadable CDS BED keeps every ClinVar span.
    """
    if not cds_bed_gz.exists():
        print(f"[CNV/SV] WARNING: {cds_bed_gz.name} not found; CNV/SV overlap uses the ClinVar P/LP span per gene.")
        return gene_intervals
    try:
        cds_by_chrom, _ = load_gencode_cds(cds_bed_gz)
    except (OSError, EOFError, ValueError, UnicodeDecodeError) as exc:
        print(f"[CNV/SV] WARNING: could not read {cds_bed_gz.name} ({exc}); CNV/SV overlap uses the ClinVar P/LP span per gene.")
        return gene_intervals

    gencode_bounds: dict[tuple[str, str], list[int]] = {}
    for chrom, rows in cds_by_chrom.items():
        for start0, end, gene in rows:
            start1 = start0 + 1  # BED is 0-based half-open; ClinVar/VCF positions are 1-based inclusive
            b = gencode_bounds.get((chrom, gene))
            if b is None:
                gencode_bounds[(chrom, gene)] = [start1, end]
            else:
                b[0] = min(b[0], start1)
                b[1] = max(b[1], end)

    widened: dict[str, list[tuple[int, int, str, int]]] = defaultdict(list)
    n_gencode = n_fallback = 0
    for chrom, rows in gene_intervals.items():
        for start, end, gene, n_plp in rows:
            b = gencode_bounds.get((chrom, gene))
            if b is None:
                n_fallback += 1
                widened[chrom].append((start, end, gene, n_plp))
            else:
                n_gencode += 1
                widened[chrom].append((min(start, b[0]), max(end, b[1]), gene, n_plp))
    for chrom in widened:
        widened[chrom].sort()
    print(
        f"[CNV/SV] Gene bounds: {n_gencode:,} P/LP genes use GENCODE {bounds} bounds; "
        f"{n_fallback:,} without a {bounds} entry keep their ClinVar P/LP span."
    )
    return widened


def _bcftools_record_count(vcf_path: Path) -> int | None:
    if not shutil.which("bcftools"):
        return None
    try:
        out = subprocess.check_output(["bcftools", "index", "-n", str(vcf_path)], text=True).strip()
        return int(out) if out.isdigit() else None
    except Exception:
        return None


def screen_snp_indels(
    personal_vcf: Path,
    clin_index: dict[tuple[str, int, str, str], dict[str, Any]],
    gencc_moi: dict[str, dict[str, Any]],
    targets_vcf: Path | None = None,
) -> tuple[list[dict[str, Any]], dict[str, int]]:
    """
    Intersect normalized personal SNP/indel VCF against pre-loaded ClinVar index.
    When `bcftools` and `targets_vcf` are available, uses C-level `bcftools view -T`
    to pre-filter personal calls before Python inspection.
    """
    hits: list[dict[str, Any]] = []
    personal_stats: dict[str, int] = defaultdict(int)

    scan_vcf = personal_vcf
    tmp_path: Path | None = None
    used_prefilter = False

    if targets_vcf is not None and targets_vcf.exists() and shutil.which("bcftools"):
        total_records = _bcftools_record_count(personal_vcf)
        if total_records is not None:
            tmp_file = tempfile.NamedTemporaryFile(suffix=".vcf.gz", delete=False)
            tmp_file.close()
            tmp_path = Path(tmp_file.name)
            try:
                subprocess.run(
                    [
                        "bcftools", "view", "--threads", "2",
                        "-T", str(targets_vcf),
                        "-Oz", "-o", str(tmp_path),
                        str(personal_vcf),
                    ],
                    check=True,
                    stdout=subprocess.DEVNULL,
                    stderr=subprocess.PIPE,
                    text=True,
                )
                scan_vcf = tmp_path
                personal_stats["total_variant_records"] = total_records
                # No non_ref_calls here: the pre-filter never reads the records outside the targets
                used_prefilter = True
            except Exception as exc:
                # The full scan gives the same hits, only slower; say why the fast path was skipped
                stderr_lines = (getattr(exc, "stderr", None) or "").strip().splitlines()
                detail = stderr_lines[-1] if stderr_lines else str(exc)
                print(
                    f"[SNP/Indel] bcftools pre-filter failed ({detail}); falling back to a full scan.",
                    file=sys.stderr,
                )
                scan_vcf = personal_vcf
                tmp_path.unlink(missing_ok=True)
                tmp_path = None

    try:
        with pysam.VariantFile(str(scan_vcf)) as pvf:
            for rec in pvf:
                if not used_prefilter:
                    personal_stats["total_variant_records"] += 1
                if not rec.alts:
                    continue
                sample = next(iter(rec.samples.values()))
                gt = sample.get("GT")
                if not gt or all(a is None or a == 0 for a in gt):
                    continue
                if not used_prefilter:
                    personal_stats["non_ref_calls"] += 1

                present_alt_idxs = {a for a in gt if a is not None and a > 0}
                for idx in present_alt_idxs:
                    alt = rec.alts[idx - 1]
                    key = (rec.chrom, rec.pos, rec.ref, alt)
                    clin = clin_index.get(key)
                    if clin is None:
                        continue

                    qc = evaluate_personal_call(rec, idx)
                    primary_gene, moi, gencc_diseases = resolve_gene_moi(
                        clin["genes"], gencc_moi, rec.chrom
                    )
                    is_acmg = any(g in ACMG_SF_GENES for g in clin["genes"])

                    hits.append({
                        "chrom": rec.chrom,
                        "pos": rec.pos,
                        "ref": rec.ref,
                        "alt": alt,
                        "variant_id": f"{rec.chrom}-{rec.pos}-{rec.ref}-{alt}",
                        "rsid": rec.id or clin["rsid_clinvar"] or ".",
                        "gene": primary_gene,
                        "all_genes": ",".join(clin["genes"]),
                        "acmg_sf": is_acmg,
                        "acmg_sf_version": ACMG_SF_VERSION,
                        "moi": moi,
                        "gencc_diseases": gencc_diseases,
                        **clin,
                        **qc,
                    })
    finally:
        if tmp_path is not None and tmp_path.exists():
            tmp_path.unlink(missing_ok=True)

    mode_str = "bcftools-prefiltered" if used_prefilter else "full-scan"
    print(
        f"[SNP/Indel] Scanned {personal_stats['total_variant_records']:,} personal variant records "
        f"({mode_str}) -> {len(hits):,} ClinVar matches."
    )
    return hits, dict(personal_stats)


def acmg_sf_biallelic_unmet(h: dict[str, Any]) -> bool:
    """True when every ACMG SF gene of a hit is reported only when biallelic and this hit does not meet that.

    Such a hit is a carrier result, not a secondary finding. HFE counts only as a p.C282Y homozygote.
    """
    genes = [g for g in str(h.get("all_genes") or h.get("gene") or "").split(",") if g in ACMG_SF_GENES]
    if not genes or any(g not in ACMG_SF_BIALLELIC for g in genes):
        return False
    hom = h.get("zygosity") in ("HOM_ALT", "HEMI_ALT")
    if genes == ["HFE"]:
        return not (hom and (h.get("chrom"), h.get("pos"), h.get("ref"), h.get("alt")) == ACMG_SF_HFE_C282Y)
    return not (hom or h.get("potential_comphet"))


def _single_het(h: dict[str, Any]) -> bool:
    return h.get("zygosity") == "HET" and not h.get("potential_comphet")


def gencc_ad_ar_single_het(h: dict[str, Any]) -> bool:
    """True for a single het (no potential compound het) in a gene GenCC lists with dominant and recessive forms.

    D-4 files it as carrier status, not as a dominant finding. An ACMG SF gene is left out: ACMG reports its dominant
    genes on one variant, and its recessive genes are `acmg_sf_biallelic_unmet`'s.
    """
    return h.get("moi") == "AD/AR" and _single_het(h) and not h.get("acmg_sf")


def carrier_note(h: dict[str, Any]) -> str:
    """The D-4 note for a single het filed as carrier status in an AD/AR or ACMG SF recessive gene; "" otherwise.

    Reads `acmg_sf_biallelic_unmet` and `potential_comphet`, so call it after `stratify_hits` has set them.
    """
    if not _single_het(h):
        return ""
    if h.get("acmg_sf_biallelic_unmet"):
        return ACMG_SF_BIALLELIC_CARRIER_NOTE
    if gencc_ad_ar_single_het(h):
        return GENCC_AD_AR_CARRIER_NOTE
    return ""


def comphet_qc_ok(h: dict[str, Any]) -> bool:
    """True when a het call's QC tier lets it count toward a potential compound het."""
    return h.get("qc_tier") in COMPHET_QC_TIERS


def bucket_sort_key(x: dict[str, Any]) -> tuple[Any, ...]:
    """Order within a bucket: most ClinVar stars, then best QC tier, then gene and position."""
    return (-x["clinvar_stars"], _QC_TIER_RANK.get(x["qc_tier"], 9), x["gene"], x["chrom"], x["pos"])


def stratify_hits(
    hits: list[dict[str, Any]],
    comphet_eligible: Callable[[dict[str, Any]], bool] = comphet_qc_ok,
) -> dict[str, list[dict[str, Any]]]:
    """Stratify SNP/indel hits into clinical buckets.

    Only P/LP het calls that pass `comphet_eligible` count toward, and carry, `potential_comphet`. Step 5 calls this
    again with a stricter test once artifact and BA1 flags exist.
    """
    plp_hits = [h for h in hits if h["clinvar_category"] == "PLP"]
    conf_hits = [h for h in hits if h["clinvar_category"] == "CONFLICTING_PLP"]
    risk_drug_hits = [h for h in hits if h["clinvar_category"] == "RISK_OR_DRUG"]

    het_by_gene: dict[str, list[dict[str, Any]]] = defaultdict(list)
    eligible_ids: set[int] = set()
    for h in plp_hits:
        if h["zygosity"] == "HET" and h["gene"] and comphet_eligible(h):
            het_by_gene[h["gene"]].append(h)
            eligible_ids.add(id(h))
    comphet_genes = {g for g, lst in het_by_gene.items() if len(lst) >= 2}

    buckets: dict[str, list[dict[str, Any]]] = {
        "incidental_ad_acmg": [],
        "hom_hemi_comphet": [],
        "carrier_ar_xl": [],
        "plp_unknown_moi": [],
        "conflicting_plp": conf_hits,
        "risk_or_drug": risk_drug_hits,
    }

    for h in plp_hits:
        h["potential_comphet"] = id(h) in eligible_ids and h["gene"] in comphet_genes
    # Step 8 reads this flag too, so a single het in a biallelic-only ACMG SF gene stays out of its dominant list
    # carrier_note (D-4) goes into the TSVs and the JSON; Step 8 shows it with the partner check
    for h in hits:
        h["acmg_sf_biallelic_unmet"] = acmg_sf_biallelic_unmet(h)
        h["carrier_note"] = carrier_note(h)

    for h in plp_hits:
        biallelic_unmet = h["acmg_sf_biallelic_unmet"]
        # D-4: a single het in a GenCC AD/AR gene is carrier status, not a dominant finding
        ad_ar_single = gencc_ad_ar_single_het(h)
        incidental = (h["acmg_sf"] or h["moi"] in ("AD", "AD/AR", "MT")) and not biallelic_unmet and not ad_ar_single
        if incidental:
            buckets["incidental_ad_acmg"].append(h)

        if h["zygosity"] in ("HOM_ALT", "HEMI_ALT") or h["potential_comphet"]:
            buckets["hom_hemi_comphet"].append(h)
        elif (h["moi"] in ("AR", "XL") or biallelic_unmet or ad_ar_single) and h["zygosity"] == "HET":
            buckets["carrier_ar_xl"].append(h)
        elif not incidental:
            buckets["plp_unknown_moi"].append(h)

    for k in buckets:
        buckets[k].sort(key=bucket_sort_key)
    return buckets


def screen_cnv_sv(
    cnv_vcf: Path,
    sv_vcf: Path,
    gene_intervals: dict[str, list[tuple[int, int, str, int]]],
    gencc_moi: dict[str, dict[str, Any]],
) -> list[dict[str, Any]]:
    """Screen non-REF Canvas CNVs and Manta SVs against ClinVar P/LP gene intervals.

    main() passes intervals already widened to GENCODE gene bounds (widen_to_gencode_gene_bounds).
    """
    overlaps: list[dict[str, Any]] = []

    def find_overlapping_genes(chrom: str, start: int, end: int) -> list[tuple[str, int]]:
        hits = []
        for g_start, g_end, g_sym, n_plp in gene_intervals.get(chrom, []):
            if g_end < start:
                continue
            if g_start > end:
                break
            hits.append((g_sym, n_plp))
        return hits

    cnv_intervals_pass: dict[str, list[tuple[int, int]]] = defaultdict(list)
    with pysam.VariantFile(str(cnv_vcf)) as vf:
        for rec in vf:
            if not rec.alts or rec.alts == (".",) or "Canvas:REF" in (rec.id or ""):
                continue
            flt = ";".join(rec.filter.keys()) if len(rec.filter) > 0 else "PASS"
            svtype = parse_info_str(rec.info.get("SVTYPE"))
            end = rec.stop or rec.info.get("END") or rec.pos
            length = abs(end - rec.pos)
            sample = next(iter(rec.samples.values()))
            cn = sample.get("CN")
            qs = sample.get("QS")
            ft = sample.get("FT")
            if flt == "PASS" and svtype != "LOH":
                cnv_intervals_pass[rec.chrom].append((rec.pos, end))

            genes = find_overlapping_genes(rec.chrom, rec.pos, end)
            if not genes:
                continue
            gene_syms = [g for g, _ in genes]
            acmg_hits = [g for g in gene_syms if g in ACMG_SF_GENES]
            if flt != "PASS" and not acmg_hits:
                continue
            overlaps.append({
                "source": "Canvas_CNV",
                "chrom": rec.chrom,
                "start": rec.pos,
                "end": end,
                "length_bp": length,
                "svtype": svtype or ("LOSS" if "LOSS" in (rec.id or "") else "GAIN"),
                "call_id": rec.id,
                "filter": flt,
                "sample_ft": str(ft),
                "cn_or_gt": f"CN={cn}",
                "qual_or_qs": round(float(qs), 1) if qs is not None else rec.qual,
                "n_clinvar_genes": len(gene_syms),
                "acmg_genes": ",".join(acmg_hits),
                "genes_preview": ",".join(gene_syms[:12]) + ("..." if len(gene_syms) > 12 else ""),
                "moi_summary": ",".join(sorted({gencc_moi.get(g, {}).get("moi", "UNKNOWN") for g in gene_syms[:12]})),
                "artifact_flag": "LOH_BLOCK" if svtype == "LOH" else "OK",
            })

    with pysam.VariantFile(str(sv_vcf)) as vf:
        for rec in vf:
            if rec.chrom not in PRIMARY_CHROMS_SET:
                continue
            flt = ";".join(rec.filter.keys()) if len(rec.filter) > 0 else "PASS"
            if flt != "PASS":
                continue
            svtype = parse_info_str(rec.info.get("SVTYPE"))
            if svtype == "BND":
                alt_str = ",".join(rec.alts or ())
                if "decoy" in alt_str or "random" in alt_str or "Un_" in alt_str:
                    continue
                end = rec.pos + 1
                length = 1
            else:
                end = rec.stop or rec.info.get("END") or rec.pos
                svlen_raw = rec.info.get("SVLEN")
                if isinstance(svlen_raw, (tuple, list)) and svlen_raw:
                    length = abs(int(svlen_raw[0]))
                elif svlen_raw is not None:
                    length = abs(int(svlen_raw))
                else:
                    length = abs(end - rec.pos)

            artifact_flag = "OK"
            if svtype in ("DEL", "DUP") and length > 5_000_000:
                has_cnv_support = any(
                    not (c_end < rec.pos or c_start > end)
                    for c_start, c_end in cnv_intervals_pass.get(rec.chrom, [])
                )
                if not has_cnv_support:
                    artifact_flag = "LIKELY_ARTIFACT_MEGA_SV_NO_CNV_SUPPORT"

            genes = find_overlapping_genes(rec.chrom, rec.pos, end)
            if not genes:
                continue
            gene_syms = [g for g, _ in genes]
            acmg_hits = [g for g in gene_syms if g in ACMG_SF_GENES]
            sample = next(iter(rec.samples.values()))
            gt = sample.get("GT")
            gt_str = "/".join("." if a is None else str(a) for a in gt) if gt else "./."
            pr = sample.get("PR")
            sr = sample.get("SR")

            overlaps.append({
                "source": "Manta_SV",
                "chrom": rec.chrom,
                "start": rec.pos,
                "end": end,
                "length_bp": length,
                "svtype": svtype,
                "call_id": rec.id,
                "filter": flt,
                "sample_ft": f"PR={pr};SR={sr}",
                "cn_or_gt": gt_str,
                "qual_or_qs": round(float(rec.qual), 1) if rec.qual is not None else None,
                "n_clinvar_genes": len(gene_syms),
                "acmg_genes": ",".join(acmg_hits),
                "genes_preview": ",".join(gene_syms[:12]) + ("..." if len(gene_syms) > 12 else ""),
                "moi_summary": ",".join(sorted({gencc_moi.get(g, {}).get("moi", "UNKNOWN") for g in gene_syms[:12]})),
                "artifact_flag": artifact_flag,
            })

    overlaps.sort(
        key=lambda x: (
            0 if x["artifact_flag"] == "OK" else 1,
            0 if x["acmg_genes"] else 1,
            x["source"],
            x["chrom"],
            x["start"],
        )
    )
    return overlaps


def main() -> None:
    parser = argparse.ArgumentParser(description="Run per-sample clinical carrier screen.")
    parser.add_argument("--sample", required=True, help="Sample label from config/samples.tsv (e.g. partner_a, partner_b)")
    args = parser.parse_args()

    processed_dir = REPO_ROOT / "data" / "processed" / args.sample
    reports_dir = REPO_ROOT / "results" / "reports" / args.sample
    qc_dir = REPO_ROOT / "results" / "qc" / args.sample
    reports_dir.mkdir(parents=True, exist_ok=True)
    qc_dir.mkdir(parents=True, exist_ok=True)

    personal_vcf = processed_dir / "snp_indel.variants.norm.vcf.gz"
    clinvar_clinical_vcf = REFERENCE_DIR / "clinvar_clinical.norm.vcf.gz"
    clinvar_full_vcf = REFERENCE_DIR / "clinvar_GRCh38.norm.vcf.gz"
    clinvar_vcf = clinvar_clinical_vcf if clinvar_clinical_vcf.exists() else clinvar_full_vcf
    custom_vcf = REFERENCE_DIR / "custom_clinical.norm.vcf.gz"
    cnv_vcf = processed_dir / "cnv.vcf.gz"
    sv_vcf = processed_dir / "sv.vcf.gz"
    gencc_tsv = REFERENCE_DIR / "gencc_submissions.tsv"

    ref_meta = get_reference_metadata(REFERENCE_DIR)
    print(f"[Sample: {args.sample}] ClinVar={ref_meta['clinvar_date']}, GenCC={ref_meta['gencc_date']}, ACMG={ref_meta['acmg_sf_version']}")
    # A GenCC download that is an error page would leave every gene's MOI UNKNOWN and the carrier list empty
    problem = gencc_file_problem(gencc_tsv)
    if problem is None:
        gencc_moi = load_gencc_moi(gencc_tsv)
        if len(gencc_moi) < GENCC_MIN_GENES:
            problem = f"{gencc_tsv.name} gave MOI for only {len(gencc_moi):,} genes (expected at least {GENCC_MIN_GENES:,})"
    if problem is not None:
        print(
            f"ERROR: GenCC file unusable: {problem}. Fetch it again (bash scripts/setup_references.sh --refresh) and re-run Step 4.",
            file=sys.stderr,
        )
        sys.exit(1)
    print(f"[MOI] Loaded curated MOI for {len(gencc_moi):,} genes.")

    clin_index, gene_intervals, clinvar_plp_genes = load_clinvar_index(
        clinvar_vcf, custom_vcf if custom_vcf.exists() else None
    )
    # Use fast bcftools C-level target pre-filtering when no separate custom VCF is active
    targets_vcf = clinvar_vcf if not custom_vcf.exists() else None
    hits, stats = screen_snp_indels(personal_vcf, clin_index, gencc_moi, targets_vcf=targets_vcf)
    buckets = stratify_hits(hits)

    # Test CNV/SV overlap against each P/LP gene's GENCODE bounds, not only its span of ClinVar positions (S0308-7)
    sv_gene_intervals = widen_to_gencode_gene_bounds(gene_intervals, *resolve_gencode_gene_bounds(REFERENCE_DIR))
    cnv_sv_overlaps = screen_cnv_sv(cnv_vcf, sv_vcf, sv_gene_intervals, gencc_moi)

    for name, rows in buckets.items():
        out_tsv = reports_dir / f"snp_indel_{name}.tsv"
        pd.DataFrame(rows).to_csv(out_tsv, sep="\t", index=False)

    pd.DataFrame(cnv_sv_overlaps).to_csv(
        reports_dir / "cnv_sv_clinical_overlaps.tsv", sep="\t", index=False
    )

    summary = {
        "sample": args.sample,
        "reference_metadata": ref_meta,
        "personal_stats": stats,
        "clinvar_plp_genes": clinvar_plp_genes,
        "counts": {k: len(v) for k, v in buckets.items()},
        "cnv_sv_total": len(cnv_sv_overlaps),
        "cnv_sv_non_artifact": sum(1 for x in cnv_sv_overlaps if x["artifact_flag"] == "OK"),
        "buckets": buckets,
        "cnv_sv_overlaps": cnv_sv_overlaps,
    }
    with open(reports_dir / "carrier_screen_raw.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    print(f"\n================ STEP 4 SCREENING SUMMARY ({args.sample}) ================")
    for k, v in buckets.items():
        high = sum(1 for x in v if x["qc_tier"] == "HIGH")
        print(f"  {k:22s}: {len(v):4d} total ({high:4d} HIGH QC)")
    print(
        f"  {'cnv_sv_overlaps':22s}: {len(cnv_sv_overlaps):4d} total "
        f"({summary['cnv_sv_non_artifact']:4d} non-artifact)"
    )
    print(f"Outputs written to {reports_dir}/")


if __name__ == "__main__":
    main()
