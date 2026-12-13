#!/usr/bin/env python3
"""
Step 5: Enrich Candidate Hits with Cached gnomAD v4 + Ensembl Annotations,
Flag Likely Artifacts/Common Polymorphisms (BA1/BS1), Scan ACMG SF v3.3 Genes
for Novel/Unreported High-Impact LoF Variants, and Render the Carrier Report.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import sys
from pathlib import Path
from typing import Any

import pandas as pd
import pysam

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from lib.api_client import CachedAnnotationClient, format_af
from lib.constants import ACMG_SF_BIALLELIC, ACMG_SF_GENES, ACMG_SF_VERSION, BA1_COMMON_AF, NOVEL_LOF_MAX_AF
from lib.genomics import (
    assess_artifact_or_common,
    get_reference_metadata,
    is_strong_conflicting,
    load_gencode_cds,
    parse_info_str,
    parse_revstat_stars,
    resolve_gencode_cds,
)
from lib.identity import IDENTITY_FAILED_PREFIX as IDENTITY_FAILED_PREFIX  # re-exported for the tests
from lib.identity import bam_results_usable
from lib.lof_mechanism import CLINGEN_HI_RETRIEVED, TTN_PSI_MIN, lof_mechanism_reason
from lib.report_md import bottom_line, condition_cell, count_phrase, md_cell, qc_triplet, sections_ref
from lib.versions import report_heading

REPO_ROOT = SCRIPT_DIR.parent
REFERENCE_DIR = REPO_ROOT / "data" / "reference"

# ACMG reports HFE only for p.C282Y homozygotes, and an unreported loss-of-function variant is never p.C282Y
LOF_SCAN_GENES: tuple[str, ...] = tuple(sorted(ACMG_SF_GENES - {"HFE"}))

PRIMARY_BUCKET_NAMES: tuple[str, ...] = ("incidental_ad_acmg", "hom_hemi_comphet", "carrier_ar_xl", "plp_unknown_moi")


def _load_step4():
    # Step 5 re-buckets with Step 4's own routing, so the two steps cannot drift apart
    spec = importlib.util.spec_from_file_location("carrier_screen_step04", SCRIPT_DIR / "04_carrier_screen.py")
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


_step4 = _load_step4()


def _is_clinvar_benign(
    cvf: pysam.VariantFile | None,
    chrom: str,
    pos: int,
    ref: str,
    alt: str,
) -> bool:
    """Return True if exact allele is ClinVar Benign / Likely_benign (>=1 star)."""
    if cvf is None:
        return False
    try:
        for rec in cvf.fetch(chrom, max(0, pos - 1), pos + len(ref)):
            if rec.pos == pos and rec.ref == ref and rec.alts and alt in rec.alts:
                clnsig = parse_info_str(rec.info.get("CLNSIG")).lower()
                _, stars = parse_revstat_stars(rec.info.get("CLNREVSTAT"))
                if stars >= 1 and "conflicting" not in clnsig and "pathogenic" not in clnsig:
                    tokens = [t.strip() for t in clnsig.replace("|", "/").replace(",", "/").split("/")]
                    if any(t in ("benign", "likely_benign") for t in tokens):
                        return True
    except ValueError:
        pass
    return False


def scan_novel_acmg_lof(
    personal_vcf: Path,
    cds_bed_gz: Path,
    known_plp_vids: set[str],
    api: CachedAnnotationClient,
    clinvar_vcf: Path | None = None,
    scan_stats: dict[str, int] | None = None,
) -> list[dict[str, Any]]:
    """
    Scan the ACMG SF v3.3 genes except HFE (GENCODE CDS ±2 bp canonical splice sites)
    for unreported (non-ClinVar P/LP and non-ClinVar Benign/LB) HIGH-impact
    loss-of-function variants with passing call QC and gnomAD v4 AF < 0.1% (or absent).

    Candidate calls that Ensembl VEP could not annotate (api_error) are not assessed. When `scan_stats` is
    passed, it is filled with "candidates" (calls sent to VEP) and "vep_unavailable" (calls VEP could not
    annotate), so the caller can report the gap.
    """
    if not cds_bed_gz.exists() or not personal_vcf.exists():
        return []

    _, cds_by_gene = load_gencode_cds(cds_bed_gz)
    candidates: list[dict[str, Any]] = []
    vep_batch_inputs: list[tuple[str, str, str, int, str, str]] = []
    seen_vids: set[str] = set()

    cvf = pysam.VariantFile(str(clinvar_vcf)) if (clinvar_vcf and clinvar_vcf.exists()) else None
    if cvf is not None and cvf.index is None:
        # _is_clinvar_benign's fetch() needs the index; without it every lookup fails quietly
        print(
            f"[Novel ACMG LoF] {clinvar_vcf.name} has no tabix index, so ClinVar Benign/LB calls cannot be "
            "excluded; run `tabix -p vcf` on it.",
            file=sys.stderr,
        )
    try:
        with pysam.VariantFile(str(personal_vcf)) as vf:
            # A tabix index lists only contigs that carry records; fetch() raises on any other contig
            # (no index at all still raises, as it should)
            indexed_contigs = set(vf.index.keys()) if vf.index is not None else None
            for gene in LOF_SCAN_GENES:
                entry = cds_by_gene.get(gene)
                if not entry:
                    continue
                chrom, exons = entry
                if indexed_contigs is not None and chrom not in indexed_contigs:
                    continue
                for ex_s, ex_e in exons:
                    fetch_s = max(0, ex_s - 2)
                    fetch_e = ex_e + 2
                    for rec in vf.fetch(chrom, fetch_s, fetch_e):
                        if not rec.alts:
                            continue
                        sample = next(iter(rec.samples.values()))
                        gt = sample.get("GT")
                        if not gt or all(a is None or a == 0 for a in gt):
                            continue
                        flt = ";".join(rec.filter.keys()) if len(rec.filter) > 0 else "PASS"
                        if flt != "PASS":
                            continue

                        dp = sample.get("DP")
                        if dp is None:
                            dp = rec.info.get("DP")
                        gq = sample.get("GQ")
                        ploidy = len(gt)
                        min_dp = 6 if ploidy == 1 else 10
                        # Step 4's GQ rule: a call with no GQ counts as below the minimum (DEC-4)
                        if dp is None or dp < min_dp or _step4.gq_below_min(gq):
                            continue

                        ad = sample.get("AD")
                        present_alt_idxs = {a for a in gt if a is not None and a > 0}
                        for idx in present_alt_idxs:
                            alt = rec.alts[idx - 1]
                            vid = f"{rec.chrom}-{rec.pos}-{rec.ref}-{alt}"
                            if vid in known_plp_vids or vid in seen_vids:
                                continue
                            # AD of "." or ".,." reads as None per allele; treat it as missing
                            ad_ref = ad[0] if ad else None
                            ad_alt = ad[idx] if ad and len(ad) > idx else None
                            ab = (
                                round(ad_alt / (ad_ref + ad_alt), 3)
                                if ad_ref is not None and ad_alt is not None and (ad_ref + ad_alt) > 0
                                else None
                            )
                            if ab is not None and ab < 0.20:
                                continue
                            if _is_clinvar_benign(cvf, rec.chrom, rec.pos, rec.ref, alt):
                                continue
                            seen_vids.add(vid)
                            gt_str = "/".join("." if a is None else str(a) for a in gt)
                            candidates.append({
                                "gene": gene,
                                "variant_id": vid,
                                "chrom": rec.chrom,
                                "pos": rec.pos,
                                "ref": rec.ref,
                                "alt": alt,
                                "rsid": rec.id or ".",
                                "gt": gt_str,
                                "dp": dp,
                                "gq": gq,
                                "ab": ab,
                                "filter": flt,
                            })
                            vep_batch_inputs.append((vid, gene, rec.chrom, rec.pos, rec.ref, alt))
    finally:
        if cvf is not None:
            cvf.close()

    if not candidates:
        return []

    print(f"[Novel ACMG LoF] Running VEP on {len(candidates)} coding/splice calls across {len(LOF_SCAN_GENES)} ACMG SF {ACMG_SF_VERSION} genes...")
    vep_map = api.query_ensembl_vep_batch(vep_batch_inputs)
    vep_failed = [c["variant_id"] for c in candidates if vep_map.get(c["variant_id"], {}).get("vep_status") == "api_error"]
    if scan_stats is not None:
        scan_stats.update(candidates=len(candidates), vep_unavailable=len(vep_failed))
    if vep_failed:
        # These calls cannot be assessed this run; api_error results are not cached, so a re-run retries them
        print(
            f"[Novel ACMG LoF] Ensembl VEP failed for {len(vep_failed)} of {len(candidates)} candidate call(s); "
            "they were not assessed. Re-run Step 5 to retry.",
            file=sys.stderr,
        )

    novel_lofs: list[dict[str, Any]] = []
    for c in candidates:
        vinfo = vep_map.get(c["variant_id"], {})
        if vinfo.get("impact") != "HIGH":
            continue
        g_info = api.query_gnomad_variant(c["variant_id"])
        af = g_info.get("gnomad_af")
        if af is None or af < NOVEL_LOF_MAX_AF:
            novel_lofs.append({**c, **vinfo, **g_info})

    print(f"[Novel ACMG LoF] Identified {len(novel_lofs)} unreported rare HIGH-impact LoF candidate(s).")
    return novel_lofs


def lof_scan_status(scan_stats: dict[str, int]) -> str:
    """'assessed', 'partial' (VEP failed for some candidate calls) or 'not_assessed' (VEP failed for all)."""
    failed = scan_stats.get("vep_unavailable", 0)
    if not failed:
        return "assessed"
    return "not_assessed" if failed >= scan_stats.get("candidates", 0) else "partial"


def vep_not_assessed_text(n_variants: int) -> str:
    """The status text for calls the unreported-LoF scan could not assess because VEP failed."""
    return f"not assessed (VEP unavailable: {n_variants} variant{'' if n_variants == 1 else 's'})"


def _alt_allele_count(gt: str) -> int:
    return sum(1 for a in gt.replace("|", "/").split("/") if a not in ("0", "."))


def split_biallelic_lofs(
    novel_lofs: list[dict[str, Any]],
    plp_rows: list[dict[str, Any]],
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """Split LoF candidates into (reportable, carrier) by ACMG's biallelic-only gene list.

    In an ACMG_SF_BIALLELIC gene a candidate stays reportable only with a second hit in that gene: a homozygous
    call, another LoF candidate, or a clean (non-conflicting, non-artifact) ClinVar P/LP call. Otherwise it is a
    carrier candidate.
    """
    lof_count: dict[str, int] = {}
    for r in novel_lofs:
        lof_count[r["gene"]] = lof_count.get(r["gene"], 0) + 1
    plp_genes: set[str] = set()
    for r in plp_rows:
        conflicting = r.get("primary_bucket") == "conflicting_plp" or r.get("clinvar_category") == "CONFLICTING_PLP"
        if r.get("artifact_flag", "OK") == "OK" and not conflicting:
            plp_genes.update(g for g in str(r.get("all_genes") or r.get("gene") or "").split(",") if g)

    reportable: list[dict[str, Any]] = []
    carriers: list[dict[str, Any]] = []
    for r in novel_lofs:
        gene = r["gene"]
        second_hit = lof_count[gene] >= 2 or _alt_allele_count(str(r.get("gt", ""))) >= 2 or gene in plp_genes
        (carriers if gene in ACMG_SF_BIALLELIC and not second_hit else reportable).append(r)
    return reportable, carriers


def split_lof_mechanism(
    reportable: list[dict[str, Any]],
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """Split split_biallelic_lofs' reportable candidates into (listed, other) by D-11 (F-10).

    A candidate stays in section 2b only where loss of function is the gene's known mechanism (ClinGen HI score 3;
    TTN only in exons with PSI >= 90%). ACMG_SF_BIALLELIC genes keep W-08's two-hit rule and stay listed. The rest
    go to the appendix, each with its `mechanism_reason`.
    """
    listed: list[dict[str, Any]] = []
    other: list[dict[str, Any]] = []
    for r in reportable:
        reason = None if r["gene"] in ACMG_SF_BIALLELIC else lof_mechanism_reason(r["gene"], int(r["pos"]))
        if reason is None:
            listed.append(r)
        else:
            other.append({**r, "mechanism_reason": reason})
    return listed, other


def render_lof_table(rows: list[dict[str, Any]], include_reason: bool = False) -> list[str]:
    """The LoF candidate table of section 2b, or of the appendix with a column for why a row is not in 2b."""
    header = "| Gene | Variant (GRCh38) | GT | DP/GQ/AB | Consequence | HGVS | gnomAD v4 AF |"
    sep = "|---|---|---|---|---|---|---|"
    if include_reason:
        header += " Not in 2b because |"
        sep += "---|"
    lines = [header, sep]
    for r in rows:
        line = (
            f"| **{r['gene']}** | `{r['chrom']}:{r['pos']} {r['ref']}>{r['alt']}` | `{r['gt']}` | "
            f"{qc_triplet(r)} | {md_cell(r.get('consequence', ''))} | "
            f"{md_cell(r.get('hgvsp') or r.get('hgvsc') or '-')} | {format_af(r.get('gnomad_af'), r.get('gnomad_status'))} |"
        )
        if include_reason:
            line += f" {md_cell(r.get('mechanism_reason', ''))} |"
        lines.append(line)
    return [*lines, ""]


LOF_MECHANISM_NOTE = (
    "_Listed only in genes where loss of function is the known disease mechanism (ClinGen haploinsufficiency "
    f"score 3, retrieved {CLINGEN_HI_RETRIEVED}, except *APOB*, where loss of function lowers cholesterol; in *TTN*, "
    "only exons highly expressed in the heart, "
    f"PSI ≥ {TTN_PSI_MIN}%), and in recessive genes with two variants. A single variant in a recessive gene is in "
    "section 4; the other variants are in the Appendix._"
)
LOF_APPENDIX_HEADING = f"## Appendix. Other Rare `HIGH`-Impact Variants in ACMG SF {ACMG_SF_VERSION} Genes"


def lof_appendix_lines(rows: list[dict[str, Any]], lof_status: str, lof_gap: str) -> list[str]:
    """The appendix of rare HIGH-impact variants that D-11 keeps out of section 2b; not counted as findings."""
    lines = [
        LOF_APPENDIX_HEADING,
        "_Rare `HIGH`-impact variants from the section 2b scan in genes where loss of function is not the known "
        "disease mechanism, or in *TTN* exons with low expression in the heart. Not counted as findings._",
        "",
    ]
    if lof_status == "not_assessed":
        return [*lines, f"_{lof_gap[0].upper()}{lof_gap[1:]}. Re-run Step 5 to retry._", ""]
    if rows:
        return [*lines, *render_lof_table(rows, include_reason=True)]
    return [*lines, "_None identified among the assessed variants._" if lof_status == "partial" else "_None identified._", ""]


def comphet_eligible_after_flags(row: dict[str, Any]) -> bool:
    """True when a P/LP het call still counts toward a potential compound het once Step 5 has flagged it.

    It needs a Step 4 QC tier that counts, no artifact or common-polymorphism flag, and a gnomAD AF below BA1.
    """
    af = row.get("gnomad_af")
    ba1_common = isinstance(af, (int, float)) and af >= BA1_COMMON_AF
    return _step4.comphet_qc_ok(row) and row.get("artifact_flag", "OK") == "OK" and not ba1_common


def restratify_comphet(buckets: dict[str, list[dict[str, Any]]]) -> list[str]:
    """Re-set `potential_comphet` after the artifact and BA1 flags, moving demoted hets to their single-het buckets.

    A gene keeps the flag only on hets that pass `comphet_eligible_after_flags`, and only while it has two or more
    of them. Step 4 already flagged every possible pair, so this only ever removes the flag. A demoted het is routed
    by Step 4's `stratify_hits`, which also re-sets `acmg_sf_biallelic_unmet` (Step 8 reads it). Returns the
    demoted variant IDs.
    """
    rows = [r for b in PRIMARY_BUCKET_NAMES for r in buckets.get(b, [])]
    eligible_by_gene: dict[str, set[str]] = {}
    for r in rows:
        if r.get("zygosity") == "HET" and r.get("gene") and comphet_eligible_after_flags(r):
            eligible_by_gene.setdefault(r["gene"], set()).add(r["variant_id"])

    demoted: dict[str, dict[str, Any]] = {}
    for r in rows:
        if r.get("potential_comphet") and (
            not comphet_eligible_after_flags(r) or len(eligible_by_gene.get(r["gene"], set())) < 2
        ):
            demoted.setdefault(r["variant_id"], r)
    if not demoted:
        return []

    rerouted = _step4.stratify_hits(list(demoted.values()), comphet_eligible=lambda _r: False)
    for b in PRIMARY_BUCKET_NAMES:
        kept = [r for r in buckets.get(b, []) if r["variant_id"] not in demoted]
        buckets[b] = sorted(kept + rerouted[b], key=_step4.bucket_sort_key)
    return sorted(demoted)


def carrier_note_lines(rows: list[dict[str, Any]]) -> list[str]:
    """D-4 (F-03): one `- **GENE**: note` line per carrier row with a note, by Step 4's rule, then a blank line."""
    lines = [f"- **{r['gene']}**: {note}" for r in rows if (note := _step4.carrier_note(r))]
    return [*lines, ""] if lines else []


def render_variant_table(rows: list[dict[str, Any]], include_filter_reason: bool = False) -> str:
    if not rows:
        return "_None identified._\n"
    header = "| Gene | Variant (GRCh38) | rsID | ClinVar ID | GT / Zyg | QC (DP/GQ/AB) | ClinVar Sig (Stars) | MOI | gnomAD v4 AF (Popmax) | Condition(s) |"
    sep = "|---|---|---|---|---|---|---|---|---|---|"
    if include_filter_reason:
        header += " Filter Reason |"
        sep += "---|"
    lines = [header, sep]

    for r in rows:
        stars = "★" * r["clinvar_stars"] + "☆" * (4 - r["clinvar_stars"])
        acmg = " **[ACMG]**" if r.get("acmg_sf") else ""
        comp = " **[CompHet?]**" if r.get("potential_comphet") else ""
        qc_str = f"**{r['qc_tier']}** ({qc_triplet(r)})"
        af_str = format_af(r.get("gnomad_af"), r.get("gnomad_status"))
        if r.get("gnomad_popmax_af") is not None:
            af_str += f" ({r['gnomad_popmax_pop']}: {format_af(r['gnomad_popmax_af'], 'ok')})"
        cond = condition_cell(r.get("clndn"))
        # ClinVar joins several significances with "|", which would split the Markdown cell
        clnsig = md_cell(r["clnsig"])
        pos_str = f"`{r['chrom']}:{r['pos']} {r['ref']}>{r['alt']}`"
        if len(pos_str) > 36:
            pos_str = f"`{r['chrom']}:{r['pos']} {r['ref'][:8]}..>{r['alt'][:8]}..`"
        # Step 4 stores the ClinVar Variation ID as the ClinVar record's ID; "-" when absent
        cv_id = md_cell(str(r.get("clinvar_id") or "").strip()) if r.get("clinvar_id") not in (None, "", ".") else "-"
        row_str = (
            f"| **{r['gene'] or '.'}**{acmg}{comp} | {pos_str} | {r['rsid']} | {cv_id} | "
            f"`{r['gt']}` ({r['zygosity']}) | {qc_str} | {clnsig} ({stars}) | "
            f"{r['moi']} | {af_str} | {md_cell(cond)} |"
        )
        if include_filter_reason:
            row_str += f" {r.get('artifact_reason', '')} |"
        lines.append(row_str)
    return "\n".join(lines) + "\n"


def render_cnv_sv_table(rows: list[dict[str, Any]], max_rows: int = 40) -> str:
    if not rows:
        return "_None identified._\n"
    lines = [
        "| Source | Type | Region (GRCh38) | Size | Call / GT | Filter / Support | ACMG Genes | ClinVar P/LP Genes Overlapped | Notes |",
        "|---|---|---|---:|---|---|---|---|---|",
    ]
    for r in rows[:max_rows]:
        size_kb = f"{r['length_bp'] / 1000:,.1f} kb" if r["length_bp"] >= 1000 else f"{r['length_bp']} bp"
        lines.append(
            f"| {r['source']} | {r['svtype']} | `{r['chrom']}:{r['start']:,}-{r['end']:,}` | "
            f"{size_kb} | `{r['cn_or_gt']}` | {r['filter']} ({r['sample_ft']}) | "
            f"**{r['acmg_genes'] or '-'}** | {r['genes_preview']} ({r['n_clinvar_genes']}) | {r['artifact_flag']} |"
        )
    if len(rows) > max_rows:
        lines.append(f"\n_Showing top {max_rows} of {len(rows)} entries; see `cnv_sv_clinical_overlaps.tsv` for full table._")
    return "\n".join(lines) + "\n"


# Section 8's list of regions short-read WGS resolves poorly; the bottom line counts them as areas not fully checked
BLIND_SPOT_AREAS = (
    "SMN1/SMN2", "FMR1", "HBA1/HBA2", "CYP21A2", "GBA1", "PMS2", "PKD1", "CYP2D6", "Repeat Expansions",
)


def blind_spot_areas_text() -> str:
    """Section 8's bolded list of BLIND_SPOT_AREAS, the repeat genes named after the last one."""
    *head, last = BLIND_SPOT_AREAS
    return ", ".join(f"**{a}**" for a in head) + f", and **{last}** (*HTT*, *DMPK*, *FXN*, *C9orf72*, *ATXN* genes)"


def carrier_bottom_line(
    n_section2: int, n_section3: int, n_carrier: int, lof_status: str = "assessed"
) -> list[str]:
    """The carrier report's bottom line (D-16). Section 2 counts its ClinVar P/LP table and the 2b LoF candidates,
    section 4 its carrier table and the possible-carrier LoF lines. A 2b scan that was not fully run counts as one
    more area not fully checked, next to section 8's blind spots."""
    areas = len(BLIND_SPOT_AREAS)
    area_sections = ["8"]
    if lof_status != "assessed":
        areas += 1
        area_sections.append("2b")
    return bottom_line([
        f"{count_phrase(n_section2, 'finding', 'findings')} to discuss with a clinician (section 2)",
        f"{count_phrase(n_section3, 'homozygous, hemizygous or possible compound-het result', 'homozygous, hemizygous or possible compound-het results')} (section 3)",
        f"{count_phrase(n_carrier, 'carrier result', 'carrier results')} (section 4)",
        f"{count_phrase(areas, 'area', 'areas')} not fully checked {sections_ref(area_sections)}",
    ])


def blind_spot_bam_pointer(bam_usable: bool) -> list[str]:
    """Section 8's pointer to Step 10's report (REP-27). Step 10 runs after this step, so the line is conditional;
    it is left out when the identity QC failed, because Step 10's results are then withheld."""
    if not bam_usable:
        return []
    return [
        "",
        "If Step 10 ran on this sample's alignment file, *SMN1*/*SMN2*, *CYP2D6* and the repeat expansions "
        "(*FMR1* among them) are called from the BAM: see `bam_blind_spots_report.md`.",
    ]


def main() -> None:
    parser = argparse.ArgumentParser(description="Annotate candidate P/LP & conflicting hits via cached gnomAD v4 & Ensembl.")
    parser.add_argument("--sample", required=True, help="Sample label from config/samples.tsv (e.g. partner_a, partner_b)")
    parser.add_argument("--refresh-cache", action="store_true", help="Ignore existing api_cache.json and re-query APIs")
    args = parser.parse_args()

    processed_dir = REPO_ROOT / "data" / "processed" / args.sample
    reports_dir = REPO_ROOT / "results" / "reports" / args.sample
    raw_path = reports_dir / "carrier_screen_raw.json"
    with open(raw_path, encoding="utf-8") as f:
        data = json.load(f)

    ref_meta = data.get("reference_metadata") or get_reference_metadata(REFERENCE_DIR)
    data["reference_metadata"] = ref_meta

    buckets = data["buckets"]
    primary_bucket_names = list(PRIMARY_BUCKET_NAMES)
    annotate_bucket_names = primary_bucket_names + ["conflicting_plp"]

    unique_variants: set[str] = set()
    unique_genes: set[str] = set()
    for bname in annotate_bucket_names:
        for row in buckets.get(bname, []):
            unique_variants.add(row["variant_id"])
            if row["gene"]:
                unique_genes.add(row["gene"])

    api = CachedAnnotationClient(
        REFERENCE_DIR / "api_cache.json",
        refresh=True if args.refresh_cache else None,
    )
    try:
        print(
            f"[Annotate: {args.sample}] Enriching {len(unique_variants)} unique variants "
            f"(P/LP + Conflicting P/LP) across {len(unique_genes)} genes (with local cache)..."
        )

        var_cache: dict[str, dict[str, Any]] = {}
        for i, vid in enumerate(sorted(unique_variants), 1):
            var_cache[vid] = api.query_gnomad_variant(vid)
            if i % 15 == 0 or i == len(unique_variants):
                print(f"  variants: {i}/{len(unique_variants)}")

        gene_cache: dict[str, dict[str, Any]] = {}
        for i, g in enumerate(sorted(unique_genes), 1):
            gene_cache[g] = api.query_gnomad_gene(g)
            if i % 15 == 0 or i == len(unique_genes):
                print(f"  genes:    {i}/{len(unique_genes)}")

        # Merge annotations & apply automated BA1/BS1 artifact flagging
        enriched_rows: list[dict[str, Any]] = []
        seen_ids: set[str] = set()
        filtered_artifacts: list[dict[str, Any]] = []
        filtered_seen: set[str] = set()

        for bname in annotate_bucket_names:
            for row in buckets.get(bname, []):
                row.update(var_cache.get(row["variant_id"], {}))
                row.update(gene_cache.get(row["gene"], {}))
                flag, reason = assess_artifact_or_common(row)
                row["artifact_flag"] = flag
                row["artifact_reason"] = reason

        # Step 4 set potential_comphet before these flags existed (S0308-2); a common or artifact het no longer pairs
        demoted = restratify_comphet(buckets)
        if demoted:
            data["counts"].update({b: len(buckets[b]) for b in primary_bucket_names})
            print(f"[Annotate: {args.sample}] Cleared the compound-het flag on {len(demoted)} het call(s) after filtering.")

        for bname in primary_bucket_names:
            for row in buckets.get(bname, []):
                if row["variant_id"] not in seen_ids:
                    seen_ids.add(row["variant_id"])
                    enriched_rows.append({"primary_bucket": bname, **row})
                if row["artifact_flag"] != "OK" and row["variant_id"] not in filtered_seen:
                    filtered_seen.add(row["variant_id"])
                    filtered_artifacts.append(row)

        # Scan for unreported HIGH-impact LoF variants across all 84 ACMG SF v3.3 genes
        # (conflicting P/LP hits are already reported in their own list)
        known_plp_vids = {r["variant_id"] for r in enriched_rows}
        known_plp_vids |= {r["variant_id"] for r in buckets.get("conflicting_plp", [])}
        scan_stats: dict[str, int] = {}
        novel_acmg_lofs, lof_carriers = split_biallelic_lofs(
            scan_novel_acmg_lof(
                processed_dir / "snp_indel.variants.norm.vcf.gz",
                resolve_gencode_cds(REFERENCE_DIR)[0],
                known_plp_vids,
                api,
                clinvar_vcf=REFERENCE_DIR / "clinvar_GRCh38.norm.vcf.gz",
                scan_stats=scan_stats,
            ),
            enriched_rows,
        )
        # D-11 (F-10): only genes where loss of function is the known mechanism stay in 2b
        novel_acmg_lofs, lof_other = split_lof_mechanism(novel_acmg_lofs)
        # Step 8 counts novel_acmg_lof as medically actionable, so carrier-only candidates and the appendix's
        # other rare high-impact variants go in their own lists
        data["novel_acmg_lof"] = novel_acmg_lofs
        data["novel_acmg_lof_carrier"] = lof_carriers
        data["novel_acmg_lof_other"] = lof_other
        # A VEP outage must not read as "none found": Steps 8 and 13 read these two keys
        lof_status = lof_scan_status(scan_stats)
        lof_vep_unavailable = scan_stats.get("vep_unavailable", 0)
        data["novel_acmg_lof_status"] = lof_status
        data["novel_acmg_lof_vep_unavailable"] = lof_vep_unavailable
        lof_gap = vep_not_assessed_text(lof_vep_unavailable)
    finally:
        api.save()

    pd.DataFrame(enriched_rows).to_csv(
        reports_dir / "carrier_screening_plp_enriched.tsv", sep="\t", index=False
    )

    # Split primary buckets into clean vs. filtered-artifact views for the Markdown report
    clean_incidental = [r for r in buckets["incidental_ad_acmg"] if r["artifact_flag"] == "OK"]
    clean_hom_hemi = [r for r in buckets["hom_hemi_comphet"] if r["artifact_flag"] == "OK"]
    clean_carrier = [r for r in buckets["carrier_ar_xl"] if r["artifact_flag"] == "OK"]
    clean_unknown = [r for r in buckets["plp_unknown_moi"] if r["artifact_flag"] == "OK"]

    # Strong conflicting P/LP (>=2 P/LP submitters, not outnumbered by B/LB) is shown in the report, as Step 8 uses it
    conflicting_all = buckets.get("conflicting_plp", [])
    strong_conflicting = [
        r for r in conflicting_all if is_strong_conflicting(r) and r.get("artifact_flag", "OK") == "OK"
    ]

    cnv_sv_ok = [x for x in data["cnv_sv_overlaps"] if x["artifact_flag"] == "OK"]
    cnv_sv_flagged = [x for x in data["cnv_sv_overlaps"] if x["artifact_flag"] != "OK"]

    stats = data["personal_stats"]
    # Step 4 counts non-reference genotypes only in a full scan, not with the bcftools pre-filter
    non_ref = f" ({stats['non_ref_calls']:,} non-reference genotypes)" if "non_ref_calls" in stats else ""
    counts = data["counts"]
    lof_summary = {"assessed": str(len(novel_acmg_lofs)), "partial": f"{len(novel_acmg_lofs)}; {lof_gap}"}.get(
        lof_status, lof_gap
    )
    md = [
        *report_heading(
            f"Personal 30x WGS Carrier Screening & Clinical Variant Report ({args.sample.title()})",
            args.sample, reports_dir, ref_meta["run_date"],
        ),
        "",
        f"**Run Date:** {ref_meta['run_date']} | **ClinVar:** {ref_meta['clinvar_date']} | "
        f"**GenCC:** {ref_meta['gencc_date']} | **ACMG SF:** {ref_meta['acmg_sf_version']} | **GENCODE:** {ref_meta['gencode_release']}",
        "",
        "> **Disclaimer:** This is a research-grade bioinformatics analysis for informational and educational exploration only. "
        "It is **not** a clinical diagnostic test. Any actionable, incidental, or reproductive carrier finding must be confirmed "
        "by a CLIA-certified clinical laboratory and reviewed with a physician or certified genetic counselor.",
        "",
        *carrier_bottom_line(
            len(clean_incidental) + len(novel_acmg_lofs), len(clean_hom_hemi),
            len(clean_carrier) + len(lof_carriers), lof_status,
        ),
        "## 1. Run Summary",
        f"- **Personal normalized variant records scanned (GRCh38 primary contigs):** {stats.get('total_variant_records', 0):,}{non_ref}",
        f"- **Incidental / Autosomal Dominant / ACMG SF {ACMG_SF_VERSION} P/LP hits (after artifact filter):** {len(clean_incidental)} *(raw: {counts['incidental_ad_acmg']})*",
        f"- **Unreported rare `HIGH`-impact LoF variants in ACMG SF {ACMG_SF_VERSION} genes:** {lof_summary}",
        f"- **Other rare `HIGH`-impact variants in ACMG SF {ACMG_SF_VERSION} genes (not counted as findings; "
        f"Appendix):** {len(lof_other) if lof_status != 'not_assessed' else lof_gap}",
        f"- **Homozygous / Hemizygous / Potential Compound-Het P/LP hits:** {len(clean_hom_hemi)}",
        f"- **Autosomal Recessive / X-linked Carrier (Het `0/1`) P/LP hits (after artifact filter):** {len(clean_carrier)} *(raw: {counts['carrier_ar_xl']})*",
        f"- **Other P/LP hits (Uncertain/Unmapped MOI, after artifact filter):** {len(clean_unknown)} *(raw: {counts['plp_unknown_moi']})*",
        f"- **Filtered likely artifacts / common polymorphisms (BA1/BS1 or 0★ legacy):** {len(filtered_artifacts)} (listed in Section 6)",
        f"- **Conflicting-interpretation hits (with P/LP assertions, gnomAD-annotated):** {counts['conflicting_plp']} "
        f"({len(strong_conflicting)} with P/LP from ≥2 submitters listed in Section 5b; all in `snp_indel_conflicting_plp.tsv`)",
        f"- **Risk factor / Drug response hits:** {counts['risk_or_drug']} (tabled in `deep_dive_report.md` sections 4 and 5; "
        "all in `snp_indel_risk_or_drug.tsv`)",
        f"- **CNV / SV gene-body overlaps with ClinVar P/LP genes:** {len(cnv_sv_ok)} non-artifact ({len(cnv_sv_flagged)} flagged LOH/mega-SV artifacts; see `deep_dive_report.md` for coding-exon filtered view)",
        "",
        f"## 2. Incidental / Autosomal Dominant / ACMG SF {ACMG_SF_VERSION} Findings",
        f"_ClinVar P/LP hits in ACMG SF {ACMG_SF_VERSION} ({len(ACMG_SF_GENES)} genes) or curated AD / AD-AR / MT genes, excluding automated BA1/BS1 artifacts._",
        "",
        render_variant_table(clean_incidental),
        f"### 2b. Unreported Rare `HIGH`-Impact LoF Candidates in ACMG SF {ACMG_SF_VERSION} Genes",
        "_VEP HIGH-impact (e.g. frameshift, stop-gained, or canonical splice) variants (`PASS`, gnomAD AF < 0.1% or absent) not yet cataloged as ClinVar P/LP._",
        "",
        LOF_MECHANISM_NOTE,
        "",
    ]

    if lof_status == "not_assessed":
        md.append(f"_{lof_gap[0].upper()}{lof_gap[1:]}. Re-run Step 5 to retry._\n")
    elif novel_acmg_lofs:
        md.extend(render_lof_table(novel_acmg_lofs))
    elif lof_status == "partial":
        md.append("_None identified among the assessed variants._\n")
    else:
        md.append("_None identified._\n")
    if lof_status == "partial":
        md.append(f"_Some calls were {lof_gap}. Re-run Step 5 to retry._\n")

    md.extend([
        "## 3. Homozygous / Hemizygous / Potential Compound-Het Candidates",
        "_Includes homozygous alternate (`1/1`), hemizygous (`1` on non-PAR X/Y), and genes carrying >=2 heterozygous P/LP variants (unphased: could be in **cis** rather than **trans**)._",
        "",
        render_variant_table(clean_hom_hemi),
        "## 4. Autosomal Recessive / X-Linked Carrier Candidates (Heterozygous `0/1`)",
        "_Single heterozygous P/LP variants in curated Autosomal Recessive (AR) or X-linked (XL) genes, plus single "
        "variants in genes GenCC lists with both dominant and recessive forms (AD/AR)._",
        "",
        render_variant_table(clean_carrier),
        *carrier_note_lines(clean_carrier),
        *[
            f"- Possible carrier: one rare high-impact variant in **{r['gene']}** (ACMG reports this gene only when "
            f"two variants are found): `{r['chrom']}:{r['pos']} {r['ref']}>{r['alt']}` `{r['gt']}`, "
            f"{r.get('consequence') or '-'}, {r.get('hgvsp') or r.get('hgvsc') or '-'}, "
            f"gnomAD v4 AF {format_af(r.get('gnomad_af'), r.get('gnomad_status'))}"
            for r in lof_carriers
        ],
        *([""] if lof_carriers else []),
        "## 5. Other ClinVar P/LP Hits (Uncertain / Uncurated MOI in GenCC)",
        render_variant_table(clean_unknown),
        "### 5b. Conflicting ClinVar Interpretations with P/LP Support (conflicting — not counted as a finding)",
        "_ClinVar records with conflicting interpretations where at least 2 submitters assert P/LP and B/LB submitters "
        "do not outnumber them, excluding automated BA1/BS1 artifacts. "
        f"The other {len(conflicting_all) - len(strong_conflicting)} conflicting-interpretation hit(s) are only in "
        "`snp_indel_conflicting_plp.tsv`._",
        "",
        render_variant_table(strong_conflicting),
        "## 6. Filtered Likely Artifacts & Common Polymorphisms (Audit Trail)",
        "_Automatically demoted from Sections 2–5 based on ACMG BA1/BS1 allele frequency rules (AF ≥ 5% overall or ≥ 1% for AD), benign blood-group traits, or 0★ legacy somatic entries._",
        "",
        render_variant_table(filtered_artifacts, include_filter_reason=True),
        "## 7. CNV & SV Clinical Gene Overlaps (Gene-Body Level)",
        f"_See `deep_dive_report.md` for GENCODE {ref_meta['gencode_release']} coding-exon (CDS) filtered CNV/SV results._",
        "",
        render_cnv_sv_table(cnv_sv_ok, max_rows=30),
        "## 8. Known 30x Short-Read WGS Blind Spots",
        "A negative result above does **not** rule out carrier status in regions poorly resolved by 150 bp short-read WGS: "
        f"{blind_spot_areas_text()}. See `docs/wgs_blind_spots.md` for details.",
        *blind_spot_bam_pointer(bam_results_usable(reports_dir)),
        "",
        *lof_appendix_lines(lof_other, lof_status, lof_gap),
    ])

    report_path = reports_dir / "carrier_screening_report.md"
    report_path.write_text("\n".join(md), encoding="utf-8")
    with open(reports_dir / "carrier_screen_enriched.json", "w", encoding="utf-8") as f:
        json.dump(data, f, indent=2)
    print(f"[Annotate: {args.sample}] Report written to {report_path}")


if __name__ == "__main__":
    main()
