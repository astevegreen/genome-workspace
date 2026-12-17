#!/usr/bin/env python3
"""
Step 8: Joint Couple / Reproductive Carrier Screening & Auto-Generated Plain-Language Summary
Compares two normalized 30x WGS datasets for potential offspring & personal health risk:
  1. Chromosomal sex concordance QC (non-PAR X het rate & Y variant count).
  2. Gene-level Autosomal Recessive (AR) matching across SNV/indels + exonic CNVs/SVs,
     explicitly reporting BOTH SNV/indel matches AND shared exonic SV+SV overlaps.
  3. Partner-gene rare/novel coding & splice variant rescue via cached Ensembl VEP + gnomAD v4.
  4. Reciprocal gVCF coding coverage verification (>=10x PASS using conservative MinDP).
  5. Maternal X-linked & Mitochondrial (MT) screening.
  6. Autosomal Dominant (AD) & ACMG SF v3.3 screening (including unreported rare LoF rescue).
  7. Automated separation of BA1/BS1 false alarms & common polymorphisms into an audit section.
  8. Auto-generation of results/reports/couple/plain_language_summary.md so annual re-runs
     never leave the human-friendly summary out of sync.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import math
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

import pandas as pd
import pysam

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from lib.api_client import CachedAnnotationClient, format_af
from lib.constants import ACMG_SF_GENES, ACMG_SF_VERSION, KNOWN_POLYMORPHIC_SV_GENES
from lib.genomics import (
    ContigNotInFileError,
    compute_gene_gvcf_coverage,
    derive_apoe_diplotype,
    get_reference_metadata,
    is_strong_conflicting,
    load_gencode_cds,
    require_contig,
    resolve_gencode_cds,
)
from lib.identity import GRCH38_X_PARS, identity_line, identity_title_prefix, load_bam_results, load_identity_qc
from lib.report_md import md_cell
from lib.versions import header_block

REPO_ROOT = SCRIPT_DIR.parent
REFERENCE_DIR = REPO_ROOT / "data" / "reference"


def _load_step7():
    # Step 8 judges a partner's gene coverage with Step 7's cutoffs, so the two steps cannot drift apart
    spec = importlib.util.spec_from_file_location("deep_analysis_step07", SCRIPT_DIR / "07_deep_analysis.py")
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


_step7 = _load_step7()


def _load_step10():
    # Step 8 shows Step 10's stored SV verdicts in Step 10's current wording (current_sv_verdict)
    spec = importlib.util.spec_from_file_location("bam_blind_spots_step10", SCRIPT_DIR / "10_bam_blind_spots.py")
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


_step10 = _load_step10()


def _load_step4():
    # Step 8 files a single het in a GenCC AD/AR gene, and writes its carrier note, by Step 4's rule (D-4)
    spec = importlib.util.spec_from_file_location("carrier_screen_step04", SCRIPT_DIR / "04_carrier_screen.py")
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


_step4 = _load_step4()


def title_label(lbl: str) -> str:
    """A partner label as both Step 8 reports show it: a label with capitals keeps its own case (``sampleA``
    stays ``sampleA``, where str.title() gave ``Samplea``); an all-lowercase label is title-cased as before."""
    return lbl if any(c.isupper() for c in lbl) else lbl.title()


def couple_heading(
    title: str, partners: list[tuple[str, Path]], run_date: str | None, versions: dict[str, Any] | None = None
) -> list[str]:
    """A couple report's title and header: one versions block, then one identity line per partner (label, reports
    dir). The title is prefixed when either partner's VCF sex check failed."""
    qcs = [(lbl, load_identity_qc(rep_dir)) for lbl, rep_dir in partners]
    prefix = next((p for p in (identity_title_prefix(qc) for _, qc in qcs) if p), "")
    partner_lines = [f"**Identity check ({title_label(lbl)}):** {identity_line(qc)}" for lbl, qc in qcs]
    header = header_block("", versions=versions, run_date=run_date, extra_lines=partner_lines).rstrip("\n")
    return [f"# {prefix}{title}", "", *header.split("\n")]


def check_sex_qc(norm_vcf: Path, expected_sex: str) -> dict[str, Any]:
    x_het = 0
    x_hom_or_hemi = 0
    y_vars = 0
    with pysam.VariantFile(str(norm_vcf)) as vf:
        try:
            x_recs = vf.fetch("X")
        except ValueError:
            x_recs = iter(())  # no chrX records in the index
        for rec in x_recs:
            if rec.pos < 2_800_000 or rec.pos > 155_700_000:
                continue
            gt = next(iter(rec.samples.values())).get("GT")
            if not gt:
                continue
            if len(gt) == 2 and gt[0] != gt[1]:
                x_het += 1
            elif any(a is not None and a > 0 for a in gt):
                x_hom_or_hemi += 1
        try:
            for rec in vf.fetch("Y"):
                gt = next(iter(rec.samples.values())).get("GT")
                if gt and any(a is not None and a > 0 for a in gt):
                    y_vars += 1
        except ValueError:
            pass
    total_x = x_het + x_hom_or_hemi
    het_ratio = round(x_het / total_x, 4) if total_x else 0.0
    # No non-PAR chrX calls say nothing about sex: a 0.0 ratio would read as male
    inferred = "UNKNOWN" if not total_x else "F" if het_ratio > 0.25 else "M"
    return {
        "expected_sex": expected_sex,
        "inferred_sex": inferred,
        "concordant": None if inferred == "UNKNOWN" else inferred == expected_sex,
        "non_par_x_het": x_het,
        "non_par_x_hom_hemi": x_hom_or_hemi,
        "non_par_x_het_ratio": het_ratio,
        "y_variant_count": y_vars,
    }


def collect_partner_clinical_hits(
    enriched_json: Path,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], list[dict[str, Any]]]:
    """Return (clean_hits, filtered_artifact_hits, novel_acmg_lof_hits)."""
    with open(enriched_json, encoding="utf-8") as f:
        data = json.load(f)
    buckets = data["buckets"]
    seen: set[str] = set()
    clean_hits: list[dict[str, Any]] = []
    artifact_hits: list[dict[str, Any]] = []

    def _add(row: dict[str, Any], tier: str) -> None:
        vid = row["variant_id"]
        if vid in seen:
            return
        seen.add(vid)
        entry = {**row, "evidence_tier": tier}
        if row.get("artifact_flag", "OK") == "OK":
            clean_hits.append(entry)
        else:
            artifact_hits.append(entry)

    for bname in ("incidental_ad_acmg", "hom_hemi_comphet", "carrier_ar_xl", "plp_unknown_moi"):
        for r in buckets.get(bname, []):
            _add(r, "CLINVAR_PLP")

    for r in buckets.get("conflicting_plp", []):
        if is_strong_conflicting(r):
            _add(r, "STRONG_CONFLICTING_PLP")

    novel_lofs = data.get("novel_acmg_lof") or []
    return clean_hits, artifact_hits, novel_lofs


def scan_partner_gene_for_rare_coding_variants(
    partner_norm_vcf: Path,
    gene: str,
    chrom: str,
    exons: list[tuple[int, int]],
    api: CachedAnnotationClient,
    splice_pad: int = 10,
    not_assessed: list[str] | None = None,
) -> list[dict[str, Any]]:
    """Extract all coding/splice variants in partner for `gene` and annotate via cached VEP + gnomAD.
    Raises ContigNotInFileError, before any annotation query, when `chrom` is not in the VCF header.
    Calls Ensembl VEP could not annotate (api_error) are not assessed; their variant IDs are appended to
    `not_assessed` when a list is passed."""
    candidates: list[dict[str, Any]] = []
    vep_inputs: list[tuple[str, str, str, int, str, str]] = []
    seen_vid: set[str] = set()

    with pysam.VariantFile(str(partner_norm_vcf)) as vf:
        if exons:
            require_contig(vf, chrom)
        for ex_s, ex_e in exons:
            fetch_s = max(0, ex_s - splice_pad)
            fetch_e = ex_e + splice_pad
            for rec in vf.fetch(chrom, fetch_s, fetch_e):
                if not rec.alts:
                    continue
                sample = next(iter(rec.samples.values()))
                gt = sample.get("GT")
                if not gt or all(a is None or a == 0 for a in gt):
                    continue
                ad = sample.get("AD")
                present_alt_idxs = {a for a in gt if a is not None and a > 0}
                gt_str = "/".join("." if a is None else str(a) for a in gt)
                for idx in present_alt_idxs:
                    alt = rec.alts[idx - 1]
                    vid = f"{rec.chrom}-{rec.pos}-{rec.ref}-{alt}"
                    if vid in seen_vid:
                        continue
                    seen_vid.add(vid)
                    ab = (
                        round(ad[idx] / (ad[0] + ad[idx]), 3)
                        if ad and len(ad) > idx and ad[0] is not None and ad[idx] is not None
                        and (ad[0] + ad[idx]) > 0
                        else None
                    )
                    candidates.append({
                        "gene": gene,
                        "variant_id": vid,
                        "chrom": rec.chrom,
                        "pos": rec.pos,
                        "ref": rec.ref,
                        "alt": alt,
                        "rsid": rec.id or ".",
                        "gt": gt_str,
                        "dp": sample.get("DP"),
                        "gq": sample.get("GQ"),
                        "ab": ab,
                        "filter": ";".join(rec.filter.keys()) if len(rec.filter) > 0 else "PASS",
                    })
                    vep_inputs.append((vid, gene, rec.chrom, rec.pos, rec.ref, alt))

    if not candidates:
        return []

    vep_map = api.query_ensembl_vep_batch(vep_inputs)
    rare_protein_altering: list[dict[str, Any]] = []
    for c in candidates:
        vinfo = vep_map.get(c["variant_id"], {})
        if vinfo.get("vep_status") == "api_error":
            if not_assessed is not None:
                not_assessed.append(c["variant_id"])
            continue
        if vinfo.get("impact") not in ("HIGH", "MODERATE"):
            continue
        g_info = api.query_gnomad_variant(c["variant_id"])
        af = g_info.get("gnomad_af")
        if af is None or af < 0.01:
            rare_protein_altering.append({**c, **vinfo, **g_info})
    return rare_protein_altering


def _read_exonic_sv_tsv(path: Path) -> pd.DataFrame:
    """Step 7's cnv_sv_exonic_clinical.tsv; it is a bare newline when no call overlapped a coding exon."""
    try:
        return pd.read_csv(path, sep="\t")
    except pd.errors.EmptyDataError:
        return pd.DataFrame()


def _fmt_dp(dp: Any) -> str:
    """Marker depth from targeted_markers.tsv: a blank (not covered) cell reads back as NaN and turns
    the whole column float, so print '-' for missing and whole numbers without '.0', as Step 7 does."""
    if dp is None or pd.isna(dp):
        return "-"
    try:
        f = float(dp)
    except (TypeError, ValueError):
        return str(dp)
    return str(int(f)) if f.is_integer() else str(dp)


# Step 7 marker statuses whose call is not usable; the medication card treats both as no call (lib/pgx.py
# _alt_dosage). REF_LOW_DP is a reference call below 10x or not PASS: depth tells the two apart.
_MARKER_NO_CALL_LOW_QUALITY = "no call (low quality)"
_MARKER_NO_CALL_LOW_DEPTH = "no call (low depth)"


def _marker_cell(status: Any, gt: Any, dp: Any) -> str:
    """Plain-summary text for one partner's targeted-marker call: a low-confidence variant or a low-depth /
    not-PASS reference call reads as no call, never as the genotype; any other status keeps its genotype text."""
    status = "" if status is None or (isinstance(status, float) and pd.isna(status)) else str(status)
    if status == "VARIANT_LOW_CONFIDENCE":
        return _MARKER_NO_CALL_LOW_QUALITY
    if status == "REF_LOW_DP":
        try:
            deep = dp is not None and not pd.isna(dp) and float(dp) >= 10
        except (TypeError, ValueError):
            deep = False
        # At 10x or more the reference block failed a filter rather than lacking depth
        return _MARKER_NO_CALL_LOW_QUALITY if deep else _MARKER_NO_CALL_LOW_DEPTH
    return str(gt)


def _load_bam_summary(rep_dir: Path) -> dict[str, Any] | None:
    """Step 10 results, or None if absent or the Step 3 identity QC failed for this sample."""
    return load_bam_results(rep_dir)


def _sv_bam_verdict_by_gene(bam_data: dict[str, Any] | None) -> dict[str, list[str]]:
    """Map gene -> list of concise BAM SV verification strings (e.g. 'DEL ratio=0.01 (DEPTH_SUPPORTS_HOM_DEL)').

    The verdict is Step 10's current wording (current_sv_verdict): a CONFIRMED_* verdict stored by a Step 10 run
    before D-8d shows as DEPTH_SUPPORTS_*, since the depth comes from the same BAM."""
    out: dict[str, list[str]] = defaultdict(list)
    if not bam_data:
        return out
    for s in bam_data.get("sv_verification") or []:
        ratio = "n/a" if s["depth_ratio"] is None else f"{s['depth_ratio']:.2f}"
        desc = f"{s['svtype']} ratio={ratio} ({_step10.current_sv_verdict(s['bam_verdict'])})"
        for g in str(s.get("cds_genes") or "").split(","):
            g = g.strip()
            if g:
                out[g].append(desc)
    return out


def _only_bam_partner(
    male_lbl: str, fem_lbl: str, male_bam: dict[str, Any] | None, fem_bam: dict[str, Any] | None
) -> tuple[str, str] | None:
    """(partner with BAM results, partner without), or None when both or neither have them."""
    if bool(male_bam) == bool(fem_bam):
        return None
    names = (title_label(male_lbl), title_label(fem_lbl))
    return names if male_bam else names[::-1]


def _failed_run_note(failed_runs: list[str] | None) -> list[str]:
    """Report lines saying whose run failed (run_annual_checkup.sh passes the labels), or nothing."""
    if not failed_runs:
        return []
    names = " and ".join(title_label(lbl) for lbl in failed_runs)
    return ["", f"> **Pipeline run failed:** the latest run for {names} did not finish cleanly, so the results for {names} "
                "may come from an earlier run."]


def _no_bam_note(partner: str, female: bool) -> str:
    """*FMR1* testing is recommended for the female partner only; *SMN1* for either (D-7c)."""
    fmr1 = " and, as the female partner, the *FMR1* test" if female else ""
    return f"**{partner}** has no BAM results, so still needs the *SMN1* test{fmr1}."


# Inheritance modes that keep a gene both partners carry in the 25% (both partners carry, recessive) list;
# any other (AD, XL, MT) moves it to SHARED_NOT_RECESSIVE_HEADING (D-7b)
RECESSIVE_LIST_MOIS = frozenset({"AR", "AD/AR", "UNKNOWN"})
SHARED_NOT_RECESSIVE_HEADING = (
    "Both partners carry a variant in this gene (dominant, X-linked or mitochondrial: not a 25% recessive risk)"
)
MALE_X_LINKED_NOTE = (
    "X-linked variant in the male partner (hemizygous): passed to all daughters, none of the sons. Confirm clinically."
)


def split_shared_by_moi(
    matches: list[dict[str, Any]], male_lbl: str, fem_lbl: str
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """(recessive, not recessive) shared genes. A gene stays in the recessive (25%) list when any partner's
    SNV/indel hit in it has an AR, AD/AR or UNKNOWN inheritance mode (or none is given)."""
    recessive: list[dict[str, Any]] = []
    other: list[dict[str, Any]] = []
    for m in matches:
        mois = {str(h.get("moi") or "UNKNOWN") for lbl in (male_lbl, fem_lbl) for h in m.get(f"{lbl}_snv") or []}
        (recessive if not mois or mois & RECESSIVE_LIST_MOIS else other).append(m)
    return recessive, other


def _shared_moi(m: dict[str, Any], male_lbl: str, fem_lbl: str) -> str:
    return "/".join(sorted({str(h.get("moi") or "UNKNOWN") for lbl in (male_lbl, fem_lbl) for h in m.get(f"{lbl}_snv") or []}))


def in_x_par(h: dict[str, Any]) -> bool:
    """True for a chrX hit inside PAR1 or PAR2, where both sexes are diploid."""
    if str(h.get("chrom")) != "X":
        return False
    pos = int(h["pos"]) if h.get("pos") is not None else int(str(h["variant_id"]).split("-")[1])
    return any(a <= pos <= b for a, b in GRCH38_X_PARS)


def male_x_linked_hits(male_hits: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """The male partner's chrX hits outside the pseudoautosomal regions, where he is hemizygous."""
    return [h for h in male_hits if str(h.get("chrom")) == "X" and not in_x_par(h)]


def partner_check_pairs(
    male_hits: list[dict[str, Any]], fem_hits: list[dict[str, Any]], male_lbl: str, fem_lbl: str
) -> list[tuple[str, str, dict[str, Any]]]:
    """(carrier, partner checked, hit) for every hit whose gene the other partner is checked in: autosomal
    hits, and chrX hits inside a pseudoautosomal region (diploid in both sexes, so checked like an
    autosomal hit). Other chrX, Y and MT hits are not checked in the partner."""
    pairs: list[tuple[str, str, dict[str, Any]]] = []
    for carrier, partner, hits in ((male_lbl, fem_lbl, male_hits), (fem_lbl, male_lbl, fem_hits)):
        for h in hits:
            if h["gene"] and (h["chrom"] not in ("X", "Y", "MT") or in_x_par(h)):
                pairs.append((carrier, partner, h))
    return pairs


def _repeat_no_calls(eh: dict[str, Any]) -> str:
    """'; no call (not assessed): HTT, ...' for loci ExpansionHunter could not genotype, else ''."""
    loci = [r["locus"] for r in eh.get("no_call") or []]
    return f"; no call (not assessed): {', '.join(loci)}" if loci else ""


def _alleles_expanded(row: dict[str, Any]) -> int | None:
    """Step 10's count of alleles in the expanded/pathogenic range; for a payload written before Step 10 stored
    it, counted from the genotype and the stored pathogenic_min (None when neither gives a number)."""
    if row.get("alleles_expanded") is not None:
        return int(row["alleles_expanded"])
    pmin = row.get("pathogenic_min")
    alleles = [int(p) for p in str(row.get("genotype") or "").split("/") if p.strip().isdigit()]
    if pmin is None or not alleles:
        return None
    return sum(1 for a in alleles if a >= int(pmin))


def shared_recessive_repeat_loci(
    male_lbl: str, fem_lbl: str, male_bam: dict[str, Any] | None, fem_bam: dict[str, Any] | None
) -> list[dict[str, Any]]:
    """Autosomal recessive (MOI "AR") repeat loci where both partners have at least one expanded allele: the
    same both-carriers rule as a shared SNV gene. Empty unless both partners have ExpansionHunter results."""
    def _expanded_ar(bam: dict[str, Any] | None) -> dict[str, dict[str, Any]]:
        eh = (bam or {}).get("expansion_hunter") or {}
        if eh.get("status") != "OK":
            return {}
        return {
            r["locus"]: r for r in eh.get("loci") or []
            if r.get("moi") == "AR" and (_alleles_expanded(r) or 0) >= 1
        }

    male_exp, fem_exp = _expanded_ar(male_bam), _expanded_ar(fem_bam)
    return [
        {
            "gene": locus,
            "variant_type": "repeat_expansion",
            "moi": "AR",
            f"{male_lbl}_alleles_expanded": _alleles_expanded(male_exp[locus]),
            f"{fem_lbl}_alleles_expanded": _alleles_expanded(fem_exp[locus]),
        }
        for locus in sorted(set(male_exp) & set(fem_exp))
    ]


def _n_alleles(n: int | None) -> str:
    return f"{n} expanded allele{'' if n == 1 else 's'}"


def _repeat_class(r: dict[str, Any], *, in_parens: bool = False) -> str:
    """A Step 10 repeat row's classification, with " (borderline)" when its confidence interval crosses a class
    cutoff (D-8c). A payload stored before Step 10 wrote "borderline" has no key: read as not borderline.

    in_parens: the caller already wraps the result in parentheses, so the marker reads ", borderline" and the cell
    shows "(INTERMEDIATE, borderline)" rather than nested parentheses (owner's wording pick, 12 Dec)."""
    if not r.get("borderline"):
        return r["classification"]
    return f"{r['classification']}{', borderline' if in_parens else ' (borderline)'}"


def _eh_loci_title(title: str, male_bam: dict[str, Any] | None, fem_bam: dict[str, Any] | None,
                   unit: str = "Loci") -> str:
    """A repeat-expansion row title with the locus count from the partners' ExpansionHunter results: "{title}
    (N {unit})" when every partner with results has the same count, the bare title otherwise (each cell gives
    its own count)."""
    counts = {
        int(eh["n_loci"]) for b in (male_bam, fem_bam)
        for eh in [(b or {}).get("expansion_hunter") or {}]
        if eh.get("status") == "OK" and eh.get("n_loci") is not None
    }
    return f"{title} ({counts.pop()} {unit})" if len(counts) == 1 else title


def _snv_count(m: dict[str, Any], lbl: str) -> str:
    """One partner's SNV count in a shared-gene line; LOW_CONFIDENCE calls are counted apart (S0308-6)."""
    snvs = m.get(f"{lbl}_snv") or []
    n_low = sum(1 for h in snvs if h.get("qc_tier") == "LOW_CONFIDENCE")
    return f"{len(snvs)} SNV" + (f" ({n_low} LOW_CONFIDENCE)" if n_low else "")


def _not_checked_rescue_row(
    carrier_lbl: str, partner_lbl: str, hit: dict[str, Any], reason: str
) -> dict[str, Any]:
    """Partner-check row for a carrier gene that could not be checked in the partner; `reason` is shown
    in brackets after "Not checked", and the set `not_checked` field withholds the summary headline."""
    return {
        "carrier_partner": carrier_lbl,
        "checked_partner": partner_lbl,
        "gene": hit["gene"],
        "moi": hit["moi"],
        "carrier_variant": hit["variant_id"],
        "carrier_rsid": hit["rsid"],
        "carrier_evidence": f"{hit['evidence_tier']} ({hit['clnsig']})",
        "partner_cds_bp": None,
        "partner_pct_ge_10x": None,
        "partner_rare_coding_count": None,
        "partner_rare_coding_variants": [],
        "partner_exonic_sv_count": None,
        "not_checked": reason,
        "carrier_note": _step4.carrier_note(hit),
    }


NOT_ASSESSED_HEADLINE = "Some sections could not be fully assessed (listed below), so no overall statement is made."
# D-5a: shown only when every section was assessed and nothing was found (see all_clear_blockers)
ALL_CLEAR_HEADLINE = (
    "No shared carrier gene, X-linked, mitochondrial or new ACMG finding in what this screen could check. "
    "This lowers the risk but does not rule it out; section 5 lists what the screen cannot see."
)
NO_CONDITION = "condition not listed"


def _partner_check_status(row: dict[str, Any]) -> str:
    """One partner-check row: not_checked, vep_unavailable, review (rare coding variant or exonic SV found in the
    partner), low_coverage (nothing found, but below Step 7's coverage cutoff) or cleared."""
    if row.get("not_checked"):
        return "not_checked"
    if row.get("partner_vep_not_assessed"):
        return "vep_unavailable"
    if (row.get("partner_rare_coding_count") or 0) or (row.get("partner_exonic_sv_count") or 0):
        return "review"
    if float(row["partner_pct_ge_10x"]) < _step7.REDUCED_SENSITIVITY_PCT:
        return "low_coverage"
    return "cleared"


def _condition_names(text: Any) -> list[str]:
    """ClinVar CLNDN-style text ('Name_one|not_provided') as readable condition names, placeholders dropped."""
    if text is None or (isinstance(text, float) and pd.isna(text)):
        return []
    out: list[str] = []
    for part in str(text).split("|"):
        name = part.replace("_", " ").strip()
        if name and name.lower() not in ("not provided", "not specified", "see cases") and name not in out:
            out.append(name)
    return out


def _named(items: list[tuple[str, str, Any]]) -> str:
    """'*GENE*, Partner: condition' once per gene and partner, for a count line (D-5b); `items` are
    (gene, partner text, condition text) tuples, and a gene's conditions are merged."""
    grouped: dict[tuple[str, str], list[str]] = {}
    for gene, who, cond in items:
        names = grouped.setdefault((str(gene), who), [])
        names.extend(n for n in _condition_names(cond) if n not in names)

    def _cond(names: list[str]) -> str:
        txt = " / ".join(names) or NO_CONDITION
        return txt if len(txt) <= 80 else txt[:77].rstrip() + "..."

    return "; ".join(f"*{g}*, {who}: {_cond(names)}" for (g, who), names in grouped.items())


def _counted(items: list[tuple[str, str, Any]]) -> str:
    """' (named items)' after a count, or '' when the count is 0."""
    return f" ({_named(items)})" if items else ""


def all_clear_blockers(
    male_lbl: str,
    fem_lbl: str,
    shared_snv_matches: list[dict[str, Any]],
    shared_sv_only: list[dict[str, Any]],
    partner_rescue_rows: list[dict[str, Any]],
    maternal_x_snv: list[dict[str, Any]],
    maternal_x_sv: list[dict[str, Any]],
    maternal_mt_snv: list[dict[str, Any]],
    ad_acmg_hits: list[dict[str, Any]],
    novel_acmg_lofs: list[dict[str, Any]],
    male_x_snv: list[dict[str, Any]],
    male_bam: dict[str, Any] | None,
    fem_bam: dict[str, Any] | None,
) -> list[str]:
    """What was found that keeps ALL_CLEAR_HEADLINE off, as short names (empty: nothing found). Sections that
    were not fully assessed are unassessed_sections()'s job and are checked before this."""
    out: list[str] = []
    if shared_snv_matches:
        out.append("shared carrier gene")
    if shared_recessive_repeat_loci(male_lbl, fem_lbl, male_bam, fem_bam):
        out.append("shared recessive repeat locus")
    if any(not s.get("is_known_polymorphic") for s in shared_sv_only):
        out.append("shared exonic SV outside known polymorphic loci")
    if any(_partner_check_status(r) == "review" for r in partner_rescue_rows):
        out.append("rare coding variant or exonic SV in a partner-checked gene")
    if maternal_x_snv or maternal_x_sv:
        out.append("maternal X-linked")
    if maternal_mt_snv:
        out.append("maternal mitochondrial")
    if male_x_snv:
        out.append("male X-linked")
    if ad_acmg_hits:
        out.append("ACMG or dominant ClinVar hit")
    if novel_acmg_lofs:
        out.append("unreported ACMG loss-of-function candidate")
    return out


def unassessed_sections(
    male_lbl: str,
    fem_lbl: str,
    partner_rescue_rows: list[dict[str, Any]],
    male_bam: dict[str, Any] | None,
    fem_bam: dict[str, Any] | None,
    extra: list[str] | None = None,
) -> list[str]:
    """Short names of the offspring-risk sections that were not fully assessed; any entry withholds the
    summary headline. `extra` takes entries found elsewhere (e.g. variants the annotation service could
    not score), so later checks only append to it."""
    out: list[str] = []
    for r in partner_rescue_rows:
        if r.get("not_checked"):
            out.append(f"Partner check: {r['gene']} in {title_label(r['checked_partner'])} ({r['not_checked']})")
        elif _partner_check_status(r) == "low_coverage":
            out.append(f"Partner check: {r['gene']} in {title_label(r['checked_partner'])} (not cleared: low coverage)")
    for lbl, bam in ((male_lbl, male_bam), (fem_lbl, fem_bam)):
        name = title_label(lbl)
        if not bam:
            out.append(f"Fragile X, SMA and repeat expansions: {name} (no BAM results)")
            continue
        if (bam.get("smn") or {}).get("status") != "OK":
            out.append(f"SMA (SMN1/SMN2): {name} (not run)")
        eh = bam.get("expansion_hunter") or {}
        if eh.get("status") != "OK":
            out.append(f"Fragile X and repeat expansions: {name} (not run)")
            continue
        if not eh.get("fmr1"):
            out.append(f"Fragile X (FMR1): {name} (not called)")
        loci = [r["locus"] for r in eh.get("no_call") or []]
        if loci:
            out.append(f"Repeat expansions: {name} (no call at {', '.join(loci)})")
    return out + list(extra or [])


def _cleared_or_low_coverage(row: dict[str, Any]) -> str:
    """Status of a checked partner gene with no rare coding variant or exonic SV: "Cleared" only when the
    partner has PASS coverage at the depth cutoff (10x; 5x for a male's hemizygous chrX gene) on at least
    Step 7's reduced-sensitivity share of the gene's coding bases."""
    pct = float(row["partner_pct_ge_10x"])
    if pct >= _step7.REDUCED_SENSITIVITY_PCT:
        return "**Cleared** (0 rare coding, 0 exonic SVs)"
    # Rounded down, so a gene just under the cutoff never reads as 95.0%
    shown = math.floor(round(pct * 10, 6)) / 10
    min_dp = int(row.get("partner_min_pass_dp") or _step7.DIPLOID_MIN_PASS_DP)
    return f"**Not cleared: low coverage** ({shown:.1f}% of coding bases at >= {min_dp}x)"


def _n_variants(n: int) -> str:
    return f"{n} variant{'' if n == 1 else 's'}"


def lof_scan_vep_unavailable(enriched_json: Path) -> int:
    """How many of Step 5's unreported-LoF candidate calls VEP could not annotate (0 when the scan was assessed)."""
    with open(enriched_json, encoding="utf-8") as f:
        data = json.load(f)
    if data.get("novel_acmg_lof_status", "assessed") == "assessed":
        return 0
    return int(data.get("novel_acmg_lof_vep_unavailable") or 0)


def vep_unavailable_sections(
    male_lbl: str,
    fem_lbl: str,
    partner_rescue_rows: list[dict[str, Any]],
    lof_vep_unavailable: dict[str, int],
) -> list[str]:
    """not_assessed_extra entries for scans that VEP could not fully annotate: the partner rare-variant scan
    (Step 8) and each partner's unreported loss-of-function scan (Step 5)."""
    out: list[str] = []
    for lbl in (male_lbl, fem_lbl):
        n = sum(r.get("partner_vep_not_assessed") or 0 for r in partner_rescue_rows if r["checked_partner"] == lbl)
        if n:
            out.append(f"Partner rare-variant scan: {title_label(lbl)} (VEP unavailable for {_n_variants(n)})")
    for lbl in (male_lbl, fem_lbl):
        n = lof_vep_unavailable.get(lbl) or 0
        if n:
            out.append(f"Unreported loss-of-function scan: {title_label(lbl)} (VEP unavailable for {_n_variants(n)})")
    return out


def load_pgx_card(rep_dir: Path) -> list[dict[str, Any]] | None:
    """A partner's medication card rows (pgx_medication_card.tsv, as Steps 7, 10 and 11 last wrote it), or None."""
    path = rep_dir / "pgx_medication_card.tsv"
    if not path.exists():
        return None
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False).to_dict("records")


def _pgx_card_table(male_lbl: str, fem_lbl: str, cards: dict[str, list[dict[str, Any]] | None]) -> list[str]:
    """Section 3B (D-5d): each gene's phenotype from each partner's medication card, not raw marker genotypes."""
    m_name, f_name = title_label(male_lbl), title_label(fem_lbl)
    by_partner: dict[str, dict[str, list[str]]] = {}
    drugs: dict[str, str] = {}
    genes: list[str] = []
    for lbl in (male_lbl, fem_lbl):
        rows = cards.get(lbl) or []
        by_gene: dict[str, list[str]] = {}
        for r in rows:
            gene = str(r.get("gene") or "").strip()
            if not gene:
                continue
            if gene not in genes:
                genes.append(gene)
            pheno = str(r.get("phenotype") or "").strip() or "-"
            if pheno not in by_gene.setdefault(gene, []):
                by_gene[gene].append(pheno)
            drugs.setdefault(gene, str(r.get("drugs") or "").strip())
        by_partner[lbl] = by_gene
    if not genes:
        return ["_No medication card was found for either partner (Step 7 writes `pgx_medication_card.md`)._"]

    def _cell(lbl: str, gene: str) -> str:
        if not cards.get(lbl):
            return "No medication card"
        return md_cell(" / ".join(by_partner[lbl].get(gene) or ["Not on card"]))

    out = [
        "_Phenotypes as each partner's medication card (`pgx_medication_card.md`) gives them._",
        "",
        f"| Gene | {m_name} | {f_name} | Medicines |",
        "|---|---|---|---|",
    ]
    out.extend(
        f"| **{g}** | {_cell(male_lbl, g)} | {_cell(fem_lbl, g)} | {md_cell(drugs.get(g) or '-')} |" for g in genes
    )
    return out


def render_plain_language_summary(
    male_lbl: str,
    fem_lbl: str,
    ref_meta: dict[str, str],
    shared_snv_matches: list[dict[str, Any]],
    shared_sv_only: list[dict[str, Any]],
    partner_rescue_rows: list[dict[str, Any]],
    maternal_x_snv: list[dict[str, Any]],
    maternal_x_sv: list[dict[str, Any]],
    maternal_mt_snv: list[dict[str, Any]],
    ad_acmg_hits: list[dict[str, Any]],
    novel_acmg_lofs: list[dict[str, Any]],
    filtered_artifacts: list[dict[str, Any]],
    tm_merged: pd.DataFrame,
    male_bam: dict[str, Any] | None = None,
    fem_bam: dict[str, Any] | None = None,
    failed_runs: list[str] | None = None,
    not_assessed_extra: list[str] | None = None,
    male_x_snv: list[dict[str, Any]] | None = None,
    heading: list[str] | None = None,
    pgx_cards: dict[str, list[dict[str, Any]] | None] | None = None,
    include_apoe: bool = False,
) -> str:
    """Auto-generate a clear, jargon-light summary synced to the live pipeline outputs.

    `heading` (from couple_heading) replaces the bare title line: title, versions header and identity lines.
    `pgx_cards` maps each partner label to their medication card rows (load_pgx_card), for section 3B.
    `include_apoe` (the owner's opt-in, D-10) prints section 3A, the partners' APOE diplotypes; off by default.
    Sections B and C keep their letters either way."""
    m_name, f_name = title_label(male_lbl), title_label(fem_lbl)
    male_x_snv = male_x_snv or []
    # The 25% list counts only genes with a recessive (or unknown) inheritance mode; the rest are named apart
    recessive_matches, other_shared = split_shared_by_moi(shared_snv_matches, male_lbl, fem_lbl)
    tm_by_rs = {str(r["rsid"]): r for _, r in tm_merged.iterrows()}

    def _cell(r: Any, who: str) -> str:
        return _marker_cell(r.get(f"status_{who}"), r[f"gt_{who}"], r.get(f"dp_{who}"))

    def _gt(rsid: str, who: str) -> str:
        r = tm_by_rs.get(rsid)
        if r is None:
            return "N/A"
        # As in Step 7: a low-confidence variant or a low-depth reference call is no call for APOE
        return _cell(r, who)

    m_apoe = derive_apoe_diplotype(_gt("rs429358", male_lbl), _gt("rs7412", male_lbl))
    f_apoe = derive_apoe_diplotype(_gt("rs429358", fem_lbl), _gt("rs7412", fem_lbl))

    # Count non-polymorphic shared SV-only overlaps
    non_poly_shared_svs = [s for s in shared_sv_only if not s["is_known_polymorphic"]]
    n_actionable_ad = len(ad_acmg_hits) + len(novel_acmg_lofs)
    # Recessive repeat loci where both partners have an expanded allele (Step 10); empty without both BAM results
    shared_repeats = shared_recessive_repeat_loci(male_lbl, fem_lbl, male_bam, fem_bam)
    repeat_names = ", ".join(f"*{m['gene']}*" for m in shared_repeats)

    md = [
        *(heading or [f"# Genetic Carrier Screening & Genome Comparison Summary ({title_label(male_lbl)} & {title_label(fem_lbl)})"]),
        "",
        f"**Analysis Date:** {ref_meta['run_date']}  ",
        f"**Reference Databases:** NCBI ClinVar GRCh38 (`{ref_meta['clinvar_date']}`), GenCC (`{ref_meta['gencc_date']}`), "
        f"ACMG SF `{ref_meta['acmg_sf_version']}`, GENCODE `{ref_meta['gencode_release']}`, gnomAD v4, Ensembl VEP  ",
        "*(Auto-generated by `scripts/08_couple_carrier_screen.py` — always synced with the latest pipeline run.)*",
        "",
        "> **Medical Disclaimer:** This is a research-grade bioinformatics summary prepared for personal education and discussion with a healthcare provider. "
        "It is **not** a clinical diagnostic test. Before making reproductive or medical decisions, any findings—and especially the known blind spots of standard "
        "short-read whole-genome sequencing listed in Section 5—should be confirmed through a CLIA-certified clinical laboratory and reviewed with a physician or board-certified genetic counselor.",
        *_failed_run_note(failed_runs),
        "",
        "---",
        "",
        "## Executive Summary (The Bottom Line)",
        "",
    ]

    not_assessed = unassessed_sections(male_lbl, fem_lbl, partner_rescue_rows, male_bam, fem_bam, not_assessed_extra)
    if not_assessed:
        md.append(NOT_ASSESSED_HEADLINE)
        md.append("")
        md.extend(f"- {s}" for s in not_assessed)
    elif not all_clear_blockers(
        male_lbl, fem_lbl, shared_snv_matches, shared_sv_only, partner_rescue_rows, maternal_x_snv, maternal_x_sv,
        maternal_mt_snv, ad_acmg_hits, novel_acmg_lofs, male_x_snv, male_bam, fem_bam,
    ):
        md.append(f"**{ALL_CLEAR_HEADLINE}**")
    else:
        md.append(f"Summary of the joint comparison between {m_name}'s and {f_name}'s whole-genome sequences:")

    has_bam = bool(male_bam or fem_bam)
    only = _only_bam_partner(male_lbl, fem_lbl, male_bam, fem_bam)
    # The partner without BAM results is the female one when the male partner has them
    no_bam_note = _no_bam_note(only[1], female=bool(male_bam)) if only else ""
    run_on = f"{only[0]}'s 30x WGS alignment only (no BAM results for {only[1]})" if only else "both 30x WGS alignments"
    audited = f"only {only[0]}'s calls have been audited" if only else "all have now been audited"
    bam_exec_note = (
        "5. **BAM-Resolved Blind Spots & Remaining Clinical Follow-Up:** Specialized BAM callers (**ExpansionHunter**, **SMNCopyNumberCaller**, **Cyrius**) have now been run on " + run_on + " for **Fragile X (*FMR1*)**, **SMA (*SMN1*/*SMN2*)**, **repeat expansions**, and **full *CYP2D6* star alleles/CNVs/hybrids** (see Section 3 & Section 5). Three high-homology blind spots still require a clinical carrier panel (**Alpha-Thalassemia**, **CAH**, and **Gaucher**), and any BAM-based reproductive/PGx finding should still be confirmed clinically." + (f" {no_bam_note}" if only else "")
        if has_bam
        else "5. **Recommended Clinical Follow-Up:** Even 30x whole-genome sequencing has five well-known short-read blind spots (**Fragile X**, **SMA**, **Alpha-Thalassemia**, **CAH**, and **Gaucher**). Standard clinical carrier screening covers these gaps; uploading BAM/CRAM alignment files in the future will also unlock local callers for several of them."
    )
    sv_exec_note = (
        f"*(Additionally, {len(shared_sv_only)} gene(s) had shared short-read structural variant calls—{len(shared_sv_only) - len(non_poly_shared_svs)} in known common/HLA regions and {len(non_poly_shared_svs)} in other loci; {audited} for read-level depth/breakpoint support in the technical couple report.)*"
        if has_bam
        else f"*(Additionally, {len(shared_sv_only)} gene(s) had shared short-read structural variant calls—{len(shared_sv_only) - len(non_poly_shared_svs)} in known common/HLA regions and {len(non_poly_shared_svs)} in other loci, documented transparently in the technical couple report for future BAM/IGV verification.)*"
    )

    n_vep_na = sum(r.get("partner_vep_not_assessed") or 0 for r in partner_rescue_rows)
    scan_claim = (
        f"and scanned every coding exon and splice junction for rare unreported mutations; {_n_variants(n_vep_na)} "
        "in those genes could not be assessed because the annotation service (Ensembl VEP) was unavailable."
        if n_vep_na
        else "AND scanned every coding exon and splice junction for any rare unreported mutation."
    )
    # D-5b: every count line names the gene, the partner and the condition
    both = f"{m_name} and {f_name}"

    def _shared_items(matches: list[dict[str, Any]]) -> list[tuple[str, str, Any]]:
        return [
            (m["gene"], both, h.get("clndn"))
            for m in matches
            for h in [*(m.get(f"{male_lbl}_snv") or []), *(m.get(f"{fem_lbl}_snv") or [])] or [{}]
        ]

    def _hit_items(hits: list[dict[str, Any]], who: str | None = None) -> list[tuple[str, str, Any]]:
        return [(h["gene"], who or title_label(str(h.get("partner", ""))), h.get("clndn")) for h in hits]

    repeat_conditions = {
        r["locus"]: r.get("condition")
        for b in (male_bam, fem_bam) for r in ((b or {}).get("expansion_hunter") or {}).get("loci") or []
    }
    x_sv_items = [
        (", ".join(g.strip() for g in str(s.get("cds_genes") or "").split(",") if g.strip()) or "no gene", f_name, None)
        for s in maternal_x_sv
    ]
    repeat_exec_note = (
        f" **{len(shared_repeats)}** shared recessive repeat-expansion locus/loci found "
        f"({_named([(m['gene'], both, repeat_conditions.get(m['gene'])) for m in shared_repeats])}): "
        "both partners have at least one expanded allele."
        if shared_repeats else ""
    )
    repeat_snapshot_row = (
        [f"| **Shared Autosomal Recessive Repeat Expansions** | **{len(shared_repeats)} shared locus/loci** "
         f"({repeat_names}) | A child has a 25% risk only if *both* parents carry an expanded allele at the same "
         "recessive repeat locus. |"]
        if shared_repeats else []
    )
    other_shared_note = (
        f" {SHARED_NOT_RECESSIVE_HEADING}: " + _named(_shared_items(other_shared)) + "."
        if other_shared else ""
    )
    male_x_snapshot_row = (
        [f"| **Male Partner X-Linked Variants ({m_name})** | **{len(male_x_snv)} SNV**{_counted(_hit_items(male_x_snv, m_name))} | "
         f"{MALE_X_LINKED_NOTE} |"]
        if male_x_snv else []
    )
    md.extend([
        "",
        f"1. **Shared Recessive Disease Genes (25% Offspring Risk):** **{len(recessive_matches)}** shared SNV/indel or SNV+SV carrier gene(s) found{_counted(_shared_items(recessive_matches))}.{repeat_exec_note}{other_shared_note} {sv_exec_note}",
        f"2. **Maternal X-Linked & Mitochondrial Screening ({f_name}):** **{len(maternal_x_snv)}** X-linked SNV/indel(s){_counted(_hit_items(maternal_x_snv, f_name))}, "
        f"**{len(maternal_x_sv)}** X-linked exonic SV(s){_counted(x_sv_items)}, and **{len(maternal_mt_snv)}** mitochondrial disease variant(s){_counted(_hit_items(maternal_mt_snv, f_name))} found.",
        f"3. **Medically Actionable ACMG SF {ACMG_SF_VERSION} ({len(ACMG_SF_GENES)} Genes) & Dominant Conditions:** **{len(ad_acmg_hits)}** ClinVar/conflicting hit(s){_counted(_hit_items(ad_acmg_hits))} "
        f"and **{len(novel_acmg_lofs)}** unreported rare loss-of-function candidate(s){_counted(_hit_items(novel_acmg_lofs))} found across both partners.",
        f"4. **Automatic False-Alarm Filtering:** **{len(filtered_artifacts)}** common sequencing artifact(s) / benign blood-group / legacy 0-star entries were automatically flagged and moved to Section 4 so they don't cause false alarm.",
        bam_exec_note,
        "",
        "---",
        "",
        "## 1. Joint Offspring Risk Snapshot",
        "",
        "| Risk Category | Result | Plain-Language Meaning |",
        "|---|---|---|",
        f"| **Shared Autosomal Recessive Genes (SNV/Indel)** | **{len(recessive_matches)} shared gene(s)** | A child has a 25% risk only if *both* parents carry a disease-causing variant in the same recessive gene. |",
        *repeat_snapshot_row,
        f"| **Maternal X-Linked Conditions ({f_name})** | **{len(maternal_x_snv)} SNV / {len(maternal_x_sv)} exonic SV** | Conditions passed from mother to son (50% risk to boys). |",
        *male_x_snapshot_row,
        f"| **Maternal Mitochondrial (`MT`) Conditions ({f_name})** | **{len(maternal_mt_snv)} variant(s)** | Mitochondrial DNA is inherited exclusively from the mother. |",
        f"| **ACMG SF {ACMG_SF_VERSION} ({len(ACMG_SF_GENES)} Actionable Genes) & AD** | **{n_actionable_ad} flagged item(s)** | Includes both ClinVar P/LP and unreported rare gene-breaking (LoF) variants. |",
        "",
        "---",
        "",
        "## 2. Individual Carrier Variants & Partner Verification",
        "",
        "Almost everyone is a healthy silent carrier of 2–7 recessive conditions. For **every** non-X/MT gene where one partner carried a variant, we verified that the other partner's DNA was read cleanly (`>=10x PASS`) " + scan_claim,
        "",
    ])

    for who_lbl, who_name, partner_name in ((male_lbl, m_name, f_name), (fem_lbl, f_name, m_name)):
        rows = [r for r in partner_rescue_rows if r["carrier_partner"] == who_lbl]
        md.append(f"### {who_name}'s Carrier / Strong Conflicting Variants (Checked in {partner_name})")
        if not rows:
            md.append("_None identified._\n")
            continue
        md.extend([
            f"| Gene | MOI | Variant (rsID) | Evidence | {partner_name}'s Coverage (`>=10x PASS`) | {partner_name}'s Rare Coding Variants / Exonic SVs |",
            "|---|---|---|---|---:|---|",
        ])
        for r in rows:
            if r.get("not_checked"):
                md.append(
                    f"| **{r['gene']}** | {r['moi']} | `{r['carrier_variant']}` ({r['carrier_rsid']}) | "
                    f"{md_cell(r['carrier_evidence'])} | - | **Not checked** ({r['not_checked']}) |"
                )
                continue
            n_rv = r["partner_rare_coding_count"]
            n_sv = r["partner_exonic_sv_count"]
            n_na = r.get("partner_vep_not_assessed") or 0
            if n_na:
                status_txt = (f"**Not fully checked:** {n_rv} rare coding, {n_sv} exonic SV(s); "
                              f"{_n_variants(n_na)} not assessed (VEP unavailable)")
            elif n_rv == 0 and n_sv == 0:
                status_txt = _cleared_or_low_coverage(r)
            else:
                status_txt = f"**Review:** {n_rv} rare coding, {n_sv} exonic SV(s)"
            md.append(
                f"| **{r['gene']}** | {r['moi']} | `{r['carrier_variant']}` ({r['carrier_rsid']}) | "
                f"{md_cell(r['carrier_evidence'])} | **{r['partner_pct_ge_10x']:.1f}%** | {status_txt} |"
            )
        md.append("")

    md.extend([
        "---",
        "",
        "## 3. Personal Health, Medication (PGx) & Common Traits",
        "",
    ])
    if include_apoe:
        md.extend([
            "### A. *APOE* (Cholesterol & Brain Aging Modifier)",
            f"- **{m_name}:** `{m_apoe}`",
            f"- **{f_name}:** `{f_apoe}`",
            f"- _{_step7.APOE_CONTEXT}_",
            "",
        ])
    md.extend([
        "### B. Pharmacogenomics (Medication Processing — CPIC Tier-1 Markers)",
    ])
    md.extend(_pgx_card_table(male_lbl, fem_lbl, pgx_cards or {}))

    md.extend([
        "",
        "### C. Other Canonical Clinical & Common Traits",
        f"| Category | Gene | Marker (rsID) | {m_name} | {f_name} | Note |",
        "|---|---|---|---|---|---|",
    ])
    for _, r in tm_merged[tm_merged["category"].isin(["clinical", "common_trait"])].iterrows():
        if r["gene"] == "APOE":
            continue
        cat_lbl = "Clinical" if r["category"] == "clinical" else "Common Trait"
        md.append(
            f"| {cat_lbl} | **{r['gene']}** | {r['rsid']} | `{_cell(r, male_lbl)}` | `{_cell(r, fem_lbl)}` | {r['description']} |"
        )

    md.extend([
        "",
        "---",
        "",
        "## 4. Technical false alarms filtered out automatically",
        "",
    ])
    if filtered_artifacts:
        md.append("| Partner | Gene | Variant (rsID) | gnomAD v4 AF | Why Filtered Out |")
        md.append("|---|---|---|---|---|")
        for a in filtered_artifacts:
            md.append(
                f"| **{title_label(a['partner'])}** | **{a['gene'] or '.'}** | `{a['variant_id']}` ({a['rsid']}) | "
                f"{format_af(a.get('gnomad_af'), a.get('gnomad_status'))} | {a.get('artifact_reason', '')} |"
            )
    else:
        md.append("_None._")

    md.extend([
        "",
        "---",
        "",
        "## 5. BAM-Resolved Blind Spots & Remaining Next Steps",
        "",
    ])
    if has_bam:
        def _fmt_smn(b: dict[str, Any] | None) -> str:
            if not b or b.get("smn", {}).get("status") != "OK":
                return "Not run"
            s = b["smn"]
            return f"SMN1 CN={s['smn1_cn']}, SMN2 CN={s['smn2_cn']}, isCarrier={s['is_carrier']} ({s['interpretation']})"

        def _fmt_fmr1(b: dict[str, Any] | None) -> str:
            if not b or b.get("expansion_hunter", {}).get("status") != "OK":
                return "Not run"
            fmr1 = b["expansion_hunter"].get("fmr1")
            if not fmr1:
                return "Not called"
            return f"`{fmr1['genotype']}` CGG repeats (CI `{fmr1['ci']}` — **{_repeat_class(fmr1)}**)"

        def _fmt_repeats(b: dict[str, Any] | None) -> str:
            if not b or b.get("expansion_hunter", {}).get("status") != "OK":
                return "Not run"
            eh = b["expansion_hunter"]
            nc = _repeat_no_calls(eh)
            if eh["n_flagged"] == 0 and nc:
                return f"{eh['n_loci'] - eh['n_no_call']}/{eh['n_loci']} loci normal{nc}"
            if eh["n_flagged"] == 0:
                return f"All {eh['n_loci']} loci normal (*HTT*, *C9ORF72*, *DMPK*, *FXN*, *ATXN*)"
            fl = ", ".join(f"{r['locus']} `{r['genotype']}` ({_repeat_class(r, in_parens=True)})" for r in eh["flagged"])
            return f"{eh['n_flagged']}/{eh['n_loci']} flagged: {fl}{nc}"

        def _fmt_cyp2d6(b: dict[str, Any] | None) -> str:
            if not b or b.get("cyrius_cyp2d6", {}).get("status") != "OK":
                return "Not run"
            c = b["cyrius_cyp2d6"]
            gt = str(c.get("genotype") or "").strip()
            if not gt or gt.lower() == "none":
                raw_cn = c.get("total_cn_raw")
                cn_txt = f"Total_CN_raw={raw_cn}" if raw_cn is not None else "borderline CN"
                return f"Cyrius no-call ({cn_txt}; confirm exact CN/hybrids clinically)"
            return f"`{gt}` ({c['filter']}) — **{c['cpic_phenotype']}**"

        def _fmt_hla_trait(b: dict[str, Any] | None, trait_prefix: str) -> str:
            for a in (b or {}).get("hla_associations") or []:
                if str(a.get("trait", "")).startswith(trait_prefix):
                    return f"**{a['result']}** ({a['tier']})"
            return "Not run"

        md.extend([
            "The following former VCF blind spots have now been directly screened using "
            + (f"{only[0]}'s raw 30x WGS BAM alignment only" if only else "the raw 30x WGS BAM alignments")
            + " (research-grade; confirm clinically before reproductive or prescribing decisions):",
            "",
            f"| Blind-Spot Assay | {m_name} | {f_name} |",
            "|---|---|---|",
            f"| **Fragile X (*FMR1* CGG Repeats)** | {_fmt_fmr1(male_bam)} | {_fmt_fmr1(fem_bam)} |",
            f"| **{_eh_loci_title('Other Repeat Expansions', male_bam, fem_bam)}** | {_fmt_repeats(male_bam)} | {_fmt_repeats(fem_bam)} |",
            f"| **SMA (*SMN1*/*SMN2* Exon 7 & 2+0)** | {_fmt_smn(male_bam)} | {_fmt_smn(fem_bam)} |",
            f"| ***CYP2D6* Full Star Alleles / CNVs** | {_fmt_cyp2d6(male_bam)} | {_fmt_cyp2d6(fem_bam)} |",
            f"| **Celiac HLA (*HLA-DQ2/DQ8*)** | {_fmt_hla_trait(male_bam, 'Celiac')} | {_fmt_hla_trait(fem_bam, 'Celiac')} |",
            f"| ***HLA-B27*** | {_fmt_hla_trait(male_bam, 'HLA-B27')} | {_fmt_hla_trait(fem_bam, 'HLA-B27')} |",
            "",
            "_Celiac HLA and HLA-B27 are risk associations, not diagnoses; both matter most when absent "
            "(absent DQ2/DQ8 makes celiac disease very unlikely). Details: each `bam_blind_spots_report.md`, section 7._",
            "",
            "### Still Unscreened by Short-Read 30x WGS (Recommend Clinical Carrier Panel)",
            *([f"- {no_bam_note}"] if only else []),
            "- **Alpha-Thalassemia (*HBA1/HBA2*):** Common 3.7 kb / 4.2 kb deletions — clinical test recommended for **both partners**.",
            "- **Congenital Adrenal Hyperplasia (*CYP21A2*) & Gaucher Disease (*GBA1*):** Pseudogene homology interferes with short-read calling — clinical panel recommended for **both partners**.",
            "- **Clinical Confirmation:** Even with BAM-based *FMR1*, *SMN1*, and *CYP2D6* callers, standard CLIA-certified carrier screening / PGx testing is recommended prior to reproductive or medication changes.",
        ])
    else:
        md.extend([
            "Short-read 30x WGS cannot reliably clear these five high-priority reproductive genes without clinical testing (or specialized BAM/CRAM callers once raw alignments are uploaded):",
            f"- **Fragile X (*FMR1*):** CGG repeat expansion — clinical test recommended for **{f_name}** (or ExpansionHunter once BAM/CRAM is available, with clinical confirmation).",
            "- **Spinal Muscular Atrophy (*SMN1*):** Exon 7 copy number & `2+0` silent carriers — clinical test recommended for **both partners** (or SMNCopyNumberCaller on BAM/CRAM).",
            "- **Alpha-Thalassemia (*HBA1/HBA2*):** Common 3.7 kb / 4.2 kb deletions — clinical test recommended for **both partners**.",
            "- **Congenital Adrenal Hyperplasia (*CYP21A2*) & Gaucher Disease (*GBA1*):** Pseudogene homology interferes with short-read calling — clinical panel recommended for **both partners**.",
            "- **Pharmacogenomics (*CYP2D6*):** Standard VCFs detect `*4` (`rs3892097`) but cannot detect whole-gene deletions/duplications or *CYP2D7* hybrids; once BAM/CRAM files are added, Cyrius can resolve full *CYP2D6* star alleles.",
        ])

    return "\n".join(md) + "\n"


def main() -> None:
    parser = argparse.ArgumentParser(description="Joint couple reproductive carrier screening.")
    parser.add_argument("--male", required=True, help="Male partner label from config/samples.tsv (e.g. partner_a)")
    parser.add_argument("--female", required=True, help="Female partner label from config/samples.tsv (e.g. partner_b)")
    parser.add_argument(
        "--from-existing-json",
        action="store_true",
        help="Re-render couple reports from existing couple_carrier_screen.json + fresh BAM blind-spot JSONs (when data/processed VCFs are not present).",
    )
    parser.add_argument("--run-failed", action="append", default=[], metavar="LABEL",
                        help="This partner's run_sample.sh failed: the reports say their results may be from an earlier run (repeatable)")
    parser.add_argument("--include-apoe", action="store_true",
                        help="Show both partners' APOE diplotypes in the plain-language summary (off by default)")
    args = parser.parse_args()

    male_lbl, fem_lbl = args.male, args.female
    failed_runs = [lbl for lbl in (male_lbl, fem_lbl) if lbl in args.run_failed]
    out_dir = REPO_ROOT / "results" / "reports" / "couple"
    out_dir.mkdir(parents=True, exist_ok=True)

    male_proc = REPO_ROOT / "data" / "processed" / male_lbl
    fem_proc = REPO_ROOT / "data" / "processed" / fem_lbl
    male_rep = REPO_ROOT / "results" / "reports" / male_lbl
    fem_rep = REPO_ROOT / "results" / "reports" / fem_lbl

    male_bam = _load_bam_summary(male_rep)
    fem_bam = _load_bam_summary(fem_rep)
    # Sections not fully assessed beyond what unassessed_sections() reads from the rows and BAM results;
    # a check that finds one appends a short name, and the plain summary then withholds its headline
    not_assessed_extra: list[str] = []

    existing_json = out_dir / "couple_carrier_screen.json"
    if args.from_existing_json and not existing_json.exists():
        # Without this, the re-render silently became a full fresh run (which fails on the missing VCFs
        # this option exists for)
        parser.error(f"--from-existing-json: {existing_json} does not exist; run without the option first")
    if args.from_existing_json:
        print(f"[Couple] Loading existing couple JSON ({existing_json}) and merging BAM blind-spot findings...")
        prev = json.loads(existing_json.read_text(encoding="utf-8"))
        ref_meta = prev["reference_metadata"]
        failed_runs = failed_runs or prev.get("failed_runs", [])  # a re-render keeps the note: the data is the same
        # The analysis date stays the original run's: a re-render does not re-run the analysis (REP-25)
        sex_qc = prev["sex_qc"]
        shared_clinical_matches = prev["shared_clinical_matches"]
        shared_sv_only_matches = prev["shared_sv_only_matches"]
        partner_rescue_rows = prev["partner_rescue"]
        maternal_x_snv = prev["maternal_x_snv"]
        maternal_x_sv = prev["maternal_x_sv"]
        maternal_mt_snv = prev["maternal_mt_snv"]
        male_x_snv = prev.get("male_x_snv") or []  # absent from a JSON written before F-06
        ad_acmg_hits = prev["ad_acmg_hits"]
        novel_acmg_lofs = prev["novel_acmg_lofs"]
        lof_vep_unavailable = prev.get("lof_scan_vep_unavailable") or {}
        filtered_artifacts = prev["filtered_artifacts"]
        tm_merged = pd.read_csv(out_dir / "couple_targeted_markers.tsv", sep="\t")
    else:
        ref_meta = get_reference_metadata(REFERENCE_DIR)
        api = CachedAnnotationClient(REFERENCE_DIR / "api_cache.json")

        print(f"[Couple] Running sex concordance QC ({male_lbl}=M, {fem_lbl}=F)...")
        sex_qc = {
            male_lbl: check_sex_qc(male_proc / "snp_indel.variants.norm.vcf.gz", "M"),
            fem_lbl: check_sex_qc(fem_proc / "snp_indel.variants.norm.vcf.gz", "F"),
        }

        print("[Couple] Loading per-partner clinical hits & exonic CNV/SV overlaps...")
        male_hits, male_artifacts, male_novel_lofs = collect_partner_clinical_hits(
            male_rep / "carrier_screen_enriched.json"
        )
        fem_hits, fem_artifacts, fem_novel_lofs = collect_partner_clinical_hits(
            fem_rep / "carrier_screen_enriched.json"
        )
        # Step 5's unreported-LoF scan may have run without VEP; an empty list then means "not assessed"
        lof_vep_unavailable = {
            lbl: lof_scan_vep_unavailable(rep / "carrier_screen_enriched.json")
            for lbl, rep in ((male_lbl, male_rep), (fem_lbl, fem_rep))
        }
        male_sv = _read_exonic_sv_tsv(male_rep / "cnv_sv_exonic_clinical.tsv")
        fem_sv = _read_exonic_sv_tsv(fem_rep / "cnv_sv_exonic_clinical.tsv")

        _, cds_by_gene = load_gencode_cds(resolve_gencode_cds(REFERENCE_DIR)[0])

        # 1. Gene-level matching (explicitly separating SNV/indel matches from SV+SV-only overlaps!)
        male_by_gene: dict[str, list[dict[str, Any]]] = defaultdict(list)
        fem_by_gene: dict[str, list[dict[str, Any]]] = defaultdict(list)
        for h in male_hits:
            if h["gene"]:
                male_by_gene[h["gene"]].append(h)
        for h in fem_hits:
            if h["gene"]:
                fem_by_gene[h["gene"]].append(h)

        def sv_gene_map(df: pd.DataFrame) -> dict[str, list[dict[str, Any]]]:
            m: dict[str, list[dict[str, Any]]] = defaultdict(list)
            if df.empty:
                return m
            for _, r in df.iterrows():
                for g in str(r.get("cds_genes", "")).replace("...", "").split(","):
                    g = g.strip()
                    if g:
                        m[g].append(r.to_dict())
            return m

        male_sv_genes = sv_gene_map(male_sv)
        fem_sv_genes = sv_gene_map(fem_sv)

        all_shared_genes = sorted(
            (set(male_by_gene) | set(male_sv_genes)) & (set(fem_by_gene) | set(fem_sv_genes))
        )
        shared_clinical_matches: list[dict[str, Any]] = []
        shared_sv_only_matches: list[dict[str, Any]] = []
        for g in all_shared_genes:
            entry = {
                "gene": g,
                f"{male_lbl}_snv": male_by_gene.get(g, []),
                f"{fem_lbl}_snv": fem_by_gene.get(g, []),
                f"{male_lbl}_sv": male_sv_genes.get(g, []),
                f"{fem_lbl}_sv": fem_sv_genes.get(g, []),
            }
            if g in male_by_gene or g in fem_by_gene:
                shared_clinical_matches.append(entry)
            else:
                entry["is_known_polymorphic"] = g in KNOWN_POLYMORPHIC_SV_GENES
                entry["note"] = KNOWN_POLYMORPHIC_SV_GENES.get(
                    g, "Shared short-read exonic SV call; verify in BAM/IGV or population SV database (gnomAD-SV)"
                )
                shared_sv_only_matches.append(entry)

        # 2. Partner-Gene Rare/Novel Coding Rescue & Strict PASS+MinDP Reciprocal gVCF Coverage Audit
        print("[Couple] Scanning partner genomes for rare/novel coding variants & PASS gVCF coverage...")
        partner_rescue_rows: list[dict[str, Any]] = []
        carrier_gene_pairs = partner_check_pairs(male_hits, fem_hits, male_lbl, fem_lbl)

        checked_gene_partner: set[tuple[str, str]] = set()
        # Save the annotation cache even if a later gene fails, so a re-run does not re-query
        # every VEP/gnomAD answer already fetched
        try:
            with pysam.VariantFile(str(male_proc / "snp_indel.genome.vcf.gz")) as male_gvf, \
                 pysam.VariantFile(str(fem_proc / "snp_indel.genome.vcf.gz")) as fem_gvf:
                for carrier_lbl, partner_lbl, hit in carrier_gene_pairs:
                    gene = hit["gene"]
                    if (gene, partner_lbl) in checked_gene_partner:
                        continue
                    checked_gene_partner.add((gene, partner_lbl))
                    cds_entry = cds_by_gene.get(gene)
                    if not cds_entry:
                        partner_rescue_rows.append(
                            _not_checked_rescue_row(carrier_lbl, partner_lbl, hit, "no GENCODE CDS entry")
                        )
                        continue
                    chrom, exons = cds_entry
                    partner_proc = male_proc if partner_lbl == male_lbl else fem_proc
                    partner_gvf = male_gvf if partner_lbl == male_lbl else fem_gvf
                    # A contig missing from the partner's gVCF or VCF header used to stop the whole step
                    # with a pysam ValueError; the gene now gets a "Not checked" row instead
                    vep_not_assessed: list[str] = []
                    min_dp = _step7.coverage_min_pass_dp(chrom, exons, "M" if partner_lbl == male_lbl else "F")
                    try:
                        cov = compute_gene_gvcf_coverage(partner_gvf, chrom, exons, min_pass_dp=min_dp)
                        rare_vars = scan_partner_gene_for_rare_coding_variants(
                            partner_proc / "snp_indel.variants.norm.vcf.gz", gene, chrom, exons, api,
                            not_assessed=vep_not_assessed,
                        )
                    except ContigNotInFileError:
                        partner_rescue_rows.append(_not_checked_rescue_row(
                            carrier_lbl, partner_lbl, hit, f"contig not in {title_label(partner_lbl)}'s file"
                        ))
                        continue
                    partner_svs = (male_sv_genes if partner_lbl == male_lbl else fem_sv_genes).get(gene, [])
                    partner_rescue_rows.append({
                        "carrier_partner": carrier_lbl,
                        "checked_partner": partner_lbl,
                        "gene": gene,
                        "moi": hit["moi"],
                        "carrier_variant": hit["variant_id"],
                        "carrier_rsid": hit["rsid"],
                        "carrier_evidence": f"{hit['evidence_tier']} ({hit['clnsig']})",
                        "partner_cds_bp": cov["cds_bp"],
                        "partner_pct_ge_10x": cov["pct_ge_10x"],
                        "partner_min_pass_dp": min_dp,
                        "partner_rare_coding_count": len(rare_vars),
                        "partner_rare_coding_variants": rare_vars,
                        # Calls VEP could not annotate: not assessed, so the gene is not "cleared"
                        "partner_vep_not_assessed": len(vep_not_assessed),
                        "partner_exonic_sv_count": len(partner_svs),
                        "carrier_note": _step4.carrier_note(hit),
                    })
        finally:
            api.save()

        # 3. Maternal X-linked & Mitochondrial screening
        maternal_x_snv = [h for h in fem_hits if h["chrom"] == "X"]
        maternal_mt_snv = [h for h in fem_hits if h["chrom"] == "MT"]
        maternal_x_sv = fem_sv[fem_sv["chrom"].astype(str) == "X"].to_dict("records") if not fem_sv.empty else []
        # The male partner's hemizygous chrX hits: excluded from the partner check above, so listed here
        # (his pseudoautosomal hits were checked in the partner above instead)
        male_x_snv = male_x_linked_hits(male_hits)

        # 4. Autosomal Dominant (AD / AD-AR) & ACMG SF v3.3 in either partner
        ad_acmg_hits = []
        for lbl, lst in ((male_lbl, male_hits), (fem_lbl, fem_hits)):
            for h in lst:
                # A single het in an ACMG SF recessive gene (W-01) or a GenCC AD/AR gene (D-4) is carrier status
                if (
                    (h.get("acmg_sf") or h["moi"] in ("AD", "AD/AR"))
                    and not h.get("acmg_sf_biallelic_unmet")
                    and not _step4.gencc_ad_ar_single_het(h)
                ):
                    ad_acmg_hits.append({"partner": lbl, **h})

        novel_acmg_lofs = [
            {"partner": male_lbl, **r} for r in male_novel_lofs
        ] + [
            {"partner": fem_lbl, **r} for r in fem_novel_lofs
        ]

        filtered_artifacts = [
            {"partner": male_lbl, **r} for r in male_artifacts
        ] + [
            {"partner": fem_lbl, **r} for r in fem_artifacts
        ]

        # 5. Side-by-side canonical markers
        male_tm = pd.read_csv(male_rep / "targeted_markers.tsv", sep="\t")
        fem_tm = pd.read_csv(fem_rep / "targeted_markers.tsv", sep="\t")
        tm_merged = male_tm[["category", "gene", "rsid", "locus", "description", "gt", "dp", "status"]].merge(
            fem_tm[["rsid", "gt", "dp", "status"]], on="rsid", suffixes=(f"_{male_lbl}", f"_{fem_lbl}")
        )

        pd.DataFrame(partner_rescue_rows).drop(columns=["partner_rare_coding_variants"], errors="ignore").to_csv(
            out_dir / "partner_gene_reciprocal_audit.tsv", sep="\t", index=False
        )
        tm_merged.to_csv(out_dir / "couple_targeted_markers.tsv", sep="\t", index=False)

    not_assessed_extra += vep_unavailable_sections(male_lbl, fem_lbl, partner_rescue_rows, lof_vep_unavailable)
    n_partner_vep_na = sum(r.get("partner_vep_not_assessed") or 0 for r in partner_rescue_rows)
    # Read from this run's Step 10 results, so a --from-existing-json re-render picks up a newer BAM run too
    shared_repeat_matches = shared_recessive_repeat_loci(male_lbl, fem_lbl, male_bam, fem_bam)

    payload = {
        "reference_metadata": ref_meta,
        "failed_runs": failed_runs,
        "sex_qc": sex_qc,
        "shared_clinical_matches": shared_clinical_matches,
        "shared_sv_only_matches": shared_sv_only_matches,
        "shared_repeat_matches": shared_repeat_matches,
        "partner_rescue": partner_rescue_rows,
        "maternal_x_snv": maternal_x_snv,
        "maternal_x_sv": maternal_x_sv,
        "maternal_mt_snv": maternal_mt_snv,
        "male_x_snv": male_x_snv,
        "ad_acmg_hits": ad_acmg_hits,
        "novel_acmg_lofs": novel_acmg_lofs,
        "lof_scan_vep_unavailable": lof_vep_unavailable,
        "filtered_artifacts": filtered_artifacts,
        "bam_blind_spots": {male_lbl: male_bam, fem_lbl: fem_bam},
    }
    with open(out_dir / "couple_carrier_screen.json", "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)

    # Render technical Markdown Couple Report
    partners = [(male_lbl, male_rep), (fem_lbl, fem_rep)]
    md = [
        *couple_heading(
            f"Couple Reproductive Carrier Screening Report ({title_label(male_lbl)} + {title_label(fem_lbl)})",
            partners, ref_meta["run_date"],
        ),
        "",
        f"**Run Date:** {ref_meta['run_date']} | **ClinVar:** {ref_meta['clinvar_date']} | "
        f"**GenCC:** {ref_meta['gencc_date']} | **ACMG SF:** {ref_meta['acmg_sf_version']} | **GENCODE:** {ref_meta['gencode_release']}",
        "",
        "> **Clinical Disclaimer:** This is a research-grade bioinformatics analysis for informational and educational exploration only. "
        "It is **not** a clinical reproductive carrier screening test. Before making reproductive decisions, any findings—and especially "
        "short-read WGS blind spots (*FMR1*, *SMN1*, *HBA1/HBA2*, *CYP21A2*, *GBA1*)—must be evaluated via a CLIA-certified clinical carrier "
        "screening panel and a board-certified genetic counselor.",
        *_failed_run_note(failed_runs),
        "",
        "## 1. Sample & Sex-Chromosome Concordance QC",
        "| Partner | Expected Sex | Inferred Sex | Concordant | Non-PAR X Het | Non-PAR X Hom/Hemi | X Het Ratio | Y Variants |",
        "|---|---|---|---|---:|---:|---:|---:|",
    ]
    for lbl in (male_lbl, fem_lbl):
        q = sex_qc[lbl]
        md.append(
            f"| **{title_label(lbl)}** | {q['expected_sex']} | {q['inferred_sex']} | "
            f"{'UNKNOWN' if q['concordant'] is None else 'PASS' if q['concordant'] else 'FAIL'} | {q['non_par_x_het']:,} | "
            f"{q['non_par_x_hom_hemi']:,} | {q['non_par_x_het_ratio']:.3f} | {q['y_variant_count']:,} |"
        )

    md.extend([
        "",
        "## 2. Shared Gene-Level Autosomal Recessive Matches (Potential 25% Offspring Risk)",
        "### 2a. Shared SNV/Indel or SNV/Indel + Exonic SV Matches",
        "_Genes where both partners carry a non-artifact ClinVar P/LP, strong Conflicting P/LP, or SNV + exonic SV call._",
        *(["_Also autosomal recessive repeat loci where both partners have at least one expanded allele "
           "(ExpansionHunter, Step 10)._"] if shared_repeat_matches else []),
        "",
    ])
    recessive_matches, other_shared = split_shared_by_moi(shared_clinical_matches, male_lbl, fem_lbl)

    def _shared_counts(m: dict[str, Any]) -> str:
        return (f"{male_lbl}={_snv_count(m, male_lbl)} / {len(m[f'{male_lbl}_sv'])} SV; "
                f"{fem_lbl}={_snv_count(m, fem_lbl)} / {len(m[f'{fem_lbl}_sv'])} SV")

    if recessive_matches or shared_repeat_matches:
        for m in recessive_matches:
            md.append(f"- **`{m['gene']}`**: {_shared_counts(m)}")
        for m in shared_repeat_matches:
            md.append(
                f"- **`{m['gene']}`** (repeat expansion): {male_lbl}={_n_alleles(m[f'{male_lbl}_alleles_expanded'])}; "
                f"{fem_lbl}={_n_alleles(m[f'{fem_lbl}_alleles_expanded'])}"
            )
    else:
        md.append("**None identified (0 shared AR carrier genes across non-artifact ClinVar P/LP, strong Conflicting P/LP, and SNV+SV pairs).**")
    if other_shared:
        md.extend(["", f"### {SHARED_NOT_RECESSIVE_HEADING}"])
        md.extend(
            f"- **`{m['gene']}`** ({_shared_moi(m, male_lbl, fem_lbl)}): {_shared_counts(m)}" for m in other_shared
        )

    md.extend([
        "",
        "### 2b. Shared Exonic CNV/SV-Only Overlaps (Transparency & BAM/IGV Audit)",
        "_Genes where both partners carry a short-read coding-exon CNV/SV call without an SNV/indel hit. Many represent common polymorphic SVs, HLA diversity, or segmental-duplication artifacts, but are listed transparently rather than silently dropped._",
        "",
    ])
    male_sv_bam = _sv_bam_verdict_by_gene(male_bam)
    fem_sv_bam = _sv_bam_verdict_by_gene(fem_bam)
    only = _only_bam_partner(male_lbl, fem_lbl, male_bam, fem_bam)
    audited_tag = f"BAM audited ({only[0]} only)" if only else "BAM audited"
    if shared_sv_only_matches:
        if male_bam or fem_bam:
            md.append(f"| Gene | {title_label(male_lbl)} Call(s) | {title_label(fem_lbl)} Call(s) | BAM Read-Depth Audit ({title_label(male_lbl)} / {title_label(fem_lbl)}) | Classification / Note |")
            md.append("|---|---|---|---|---|")
            for m in shared_sv_only_matches:
                m_sv_str = "; ".join(f"{s['svtype']} {s['length_bp']:,}bp ({s['gt_or_cn']})" for s in m[f"{male_lbl}_sv"])
                f_sv_str = "; ".join(f"{s['svtype']} {s['length_bp']:,}bp ({s['gt_or_cn']})" for s in m[f"{fem_lbl}_sv"])
                m_b = "; ".join(male_sv_bam.get(m["gene"], ["-"]))
                f_b = "; ".join(fem_sv_bam.get(m["gene"], ["-"]))
                tag = "Known polymorphic/complex locus" if m["is_known_polymorphic"] else audited_tag
                md.append(f"| **{m['gene']}** | {m_sv_str} | {f_sv_str} | {title_label(male_lbl)}: `{m_b}` / {title_label(fem_lbl)}: `{f_b}` | {tag}: {m['note']} |")
        else:
            md.append(f"| Gene | {title_label(male_lbl)} Call(s) | {title_label(fem_lbl)} Call(s) | Classification / Note |")
            md.append("|---|---|---|---|")
            for m in shared_sv_only_matches:
                m_sv_str = "; ".join(f"{s['svtype']} {s['length_bp']:,}bp ({s['gt_or_cn']})" for s in m[f"{male_lbl}_sv"])
                f_sv_str = "; ".join(f"{s['svtype']} {s['length_bp']:,}bp ({s['gt_or_cn']})" for s in m[f"{fem_lbl}_sv"])
                tag = "Known polymorphic/complex locus" if m["is_known_polymorphic"] else "Verify in BAM/gnomAD-SV"
                md.append(f"| **{m['gene']}** | {m_sv_str} | {f_sv_str} | {tag}: {m['note']} |")
    else:
        md.append("_None identified._")

    md.extend([
        "",
        "## 3. Reciprocal Partner-Gene Audit & Rare/Novel Coding Variant Rescue",
        f"_For every non-X/MT gene where one partner carries a non-artifact ClinVar P/LP or strong Conflicting P/LP variant, we verified the other partner's strict gVCF coding coverage (`>=10x PASS`, conservative `MinDP`) AND sent every variant call in all GENCODE {ref_meta['gencode_release']} CDS exons (±10 bp splice junctions) to Ensembl VEP + gnomAD v4 to find rare (`AF < 1%` or absent) `HIGH`/`MODERATE` impact variants. A call VEP could not annotate is not assessed and is counted in the table._",
        "",
        "| Carrier | Gene | MOI | Carrier Variant (rsID) | Evidence | Partner Checked | Partner CDS ≥10x (`PASS`) | Partner Rare Coding/Splice Variants (`AF<1%`) | Partner Exonic SVs |",
        "|---|---|---|---|---|---|---:|---|---:|",
    ])
    for r in partner_rescue_rows:
        if r.get("not_checked"):
            md.append(
                f"| **{title_label(r['carrier_partner'])}** | **{r['gene']}** | {r['moi']} | "
                f"`{r['carrier_variant']}` ({r['carrier_rsid']}) | {md_cell(r['carrier_evidence'])} | "
                f"{title_label(r['checked_partner'])} | - | Not checked ({r['not_checked']}) | - |"
            )
            continue
        rv_str = "None"
        if r["partner_rare_coding_variants"]:
            parts = [
                f"`{rv['variant_id']}` ({rv['gt']}, {rv['impact']} {md_cell(rv['consequence'])}, "
                f"{md_cell(rv.get('hgvsp') or rv.get('hgvsc') or '')}, gnomAD={format_af(rv.get('gnomad_af'), rv.get('gnomad_status'))})"
                for rv in r["partner_rare_coding_variants"]
            ]
            rv_str = "; ".join(parts)
        if n_na := r.get("partner_vep_not_assessed") or 0:
            found = "None among the assessed calls" if rv_str == "None" else rv_str
            rv_str = f"{found}; {_n_variants(n_na)} not assessed (VEP unavailable)"
        md.append(
            f"| **{title_label(r['carrier_partner'])}** | **{r['gene']}** | {r['moi']} | "
            f"`{r['carrier_variant']}` ({r['carrier_rsid']}) | {md_cell(r['carrier_evidence'])} | "
            f"{title_label(r['checked_partner'])} | **{r['partner_pct_ge_10x']:.2f}%** | {rv_str} | {r['partner_exonic_sv_count']} |"
        )
    if noted := [r for r in partner_rescue_rows if r.get("carrier_note")]:
        md.append("")
        md.extend(f"- **{r['gene']}** ({title_label(r['carrier_partner'])}): {r['carrier_note']}" for r in noted)
    if n_partner_vep_na:
        md.extend(["", f"_Partner rare-variant scan: {_n_variants(n_partner_vep_na)} not assessed (VEP unavailable). "
                       "Re-run Step 8 to retry._"])

    md.extend([
        "",
        f"## 4. Maternal X-Linked & Mitochondrial Screening ({title_label(fem_lbl)})",
        "_Maternal X-linked pathogenic variants carry a **50% risk to male offspring** independent of paternal genotype; maternal `MT` variants are transmitted to **100% of offspring**._",
        "",
        "### 4a. Maternal X-Linked SNV/Indels (Non-Artifact ClinVar P/LP or Strong Conflicting)",
    ])
    if maternal_x_snv:
        md.append("| Gene | Variant | rsID | GT | QC (DP/GQ/AB) | ClinVar (Stars) | gnomAD AF | Condition |")
        md.append("|---|---|---|---|---|---|---|---|")
        for h in maternal_x_snv:
            md.append(
                f"| **{h['gene']}** | `{h['variant_id']}` | {h['rsid']} | `{h['gt']}` | "
                f"{h['qc_tier']} ({h['dp']}/{h['gq']}/{h['ab']}) | {md_cell(h['clnsig'])} ({h['clinvar_stars']}★) | "
                f"{format_af(h.get('gnomad_af'), h.get('gnomad_status'))} | {md_cell(str(h.get('clndn','')).replace('|','; ').replace('_',' ')[:75])} |"
            )
        # D-4: a single het in an AD/AR gene on chrX carries its note here, as section 3 does for autosomal genes
        if noted_x := [(h, n) for h in maternal_x_snv if (n := _step4.carrier_note(h))]:
            md.append("")
            md.extend(f"- **{h['gene']}** ({title_label(fem_lbl)}): {n}" for h, n in noted_x)
    else:
        md.append("_None identified._")

    md.extend(["", "### 4b. Maternal X-Linked Coding-Exon CNVs/SVs"])
    if maternal_x_sv:
        for s in maternal_x_sv:
            md.append(
                f"- `{s['source']}` {s['svtype']} `{s['chrom']}:{s['start']:,}-{s['end']:,}` ({s['length_bp']:,} bp, GT=`{s['gt_or_cn']}`, {s['support']}) — CDS genes: **{s['cds_genes']}**"
            )
    else:
        md.append("_None identified._")

    md.extend(["", "### 4c. Maternal Mitochondrial (`MT`) ClinVar P/LP or Strong Conflicting Hits"])
    if maternal_mt_snv:
        for h in maternal_mt_snv:
            md.append(f"- **{h['gene']}** `{h['variant_id']}` ({h['rsid']}, GT=`{h['gt']}`, DP={h['dp']}, AB={h['ab']}, {h['clnsig']})")
    else:
        md.append("_None identified._")

    md.extend(["", f"### 4d. Male Partner X-Linked SNV/Indels ({title_label(male_lbl)}) (Non-Artifact ClinVar P/LP or Strong Conflicting)"])
    if male_x_snv:
        md.append(f"_{MALE_X_LINKED_NOTE}_")
        md.append("")
        md.append("| Gene | Variant | rsID | GT | QC (DP/GQ/AB) | ClinVar (Stars) | gnomAD AF | Condition |")
        md.append("|---|---|---|---|---|---|---|---|")
        for h in male_x_snv:
            md.append(
                f"| **{h['gene']}** | `{h['variant_id']}` | {h['rsid']} | `{h['gt']}` | "
                f"{h['qc_tier']} ({h['dp']}/{h['gq']}/{h['ab']}) | {md_cell(h['clnsig'])} ({h['clinvar_stars']}★) | "
                f"{format_af(h.get('gnomad_af'), h.get('gnomad_status'))} | {md_cell(str(h.get('clndn','')).replace('|','; ').replace('_',' ')[:75])} |"
            )
    else:
        md.append("_None identified._")

    md.extend([
        "",
        f"## 5. Autosomal Dominant (AD) & ACMG SF {ACMG_SF_VERSION} Findings in Either Partner (50% Transmission Risk)",
    ])
    if ad_acmg_hits:
        md.append("| Partner | Gene | Variant | rsID | GT | QC (DP/GQ/AB/MQ) | ClinVar (Stars) | gnomAD v4 AF | Condition |")
        md.append("|---|---|---|---|---|---|---|---|---|")
        for h in ad_acmg_hits:
            md.append(
                f"| **{title_label(h['partner'])}** | **{h['gene']}** | `{h['variant_id']}` | {h['rsid']} | `{h['gt']}` | "
                f"{h['qc_tier']} ({h['dp']}/{h['gq']}/{h['ab']}/{h['mq']}) | {md_cell(h['clnsig'])} ({h['clinvar_stars']}★) | "
                f"{format_af(h.get('gnomad_af'), h.get('gnomad_status'))} | {md_cell(str(h.get('clndn','')).replace('|','; ').replace('_',' ')[:75])} |"
            )
    else:
        md.append("_None identified._")

    md.extend(["", f"### 5b. Unreported Rare `HIGH`-Impact LoF Candidates in ACMG SF {ACMG_SF_VERSION} Genes"])
    if novel_acmg_lofs:
        md.append("| Partner | Gene | Variant | GT | DP/GQ/AB | Consequence | HGVS | gnomAD v4 AF |")
        md.append("|---|---|---|---|---|---|---|---|")
        for r in novel_acmg_lofs:
            md.append(
                f"| **{title_label(r['partner'])}** | **{r['gene']}** | `{r['variant_id']}` | `{r['gt']}` | "
                f"{r['dp']}/{r['gq']}/{r['ab']} | {md_cell(r.get('consequence',''))} | {md_cell(r.get('hgvsp') or r.get('hgvsc') or '-')} | "
                f"{format_af(r.get('gnomad_af'), r.get('gnomad_status'))} |"
            )
    elif any(lof_vep_unavailable.values()):
        md.append("_None identified among the assessed calls._")
    else:
        md.append("_None identified._")
    for lbl in (male_lbl, fem_lbl):
        if n := lof_vep_unavailable.get(lbl) or 0:
            md.append(f"- {title_label(lbl)}: not assessed (VEP unavailable: {_n_variants(n)}); see Step 5's carrier report.")

    md.extend([
        "",
        "## 6. Filtered False Alarms & Common Polymorphisms (Audit Trail)",
        "_Automatically excluded from Sections 2–5 based on ACMG BA1/BS1 allele frequency rules, benign blood-group traits, or 0★ legacy entries._",
        "",
    ])
    if filtered_artifacts:
        md.append("| Partner | Gene | Variant | rsID | ClinVar (Stars) | gnomAD v4 AF | Filter Reason |")
        md.append("|---|---|---|---|---|---|---|")
        for a in filtered_artifacts:
            md.append(
                f"| **{title_label(a['partner'])}** | **{a['gene'] or '.'}** | `{a['variant_id']}` | {a['rsid']} | "
                f"{md_cell(a['clnsig'])} ({a['clinvar_stars']}★) | {format_af(a.get('gnomad_af'), a.get('gnomad_status'))} | {a.get('artifact_reason', '')} |"
            )
    else:
        md.append("_None._")

    md.extend([
        "",
        "## 7. Side-by-Side Canonical Clinical, PGx & Trait Markers",
        f"| Category | Gene | rsID | {title_label(male_lbl)} GT (DP) | {title_label(fem_lbl)} GT (DP) | Description |",
        "|---|---|---|---|---|---|",
    ])
    for _, r in tm_merged.iterrows():
        md.append(
            f"| {r['category']} | **{r['gene']}** | {r['rsid']} | `{r[f'gt_{male_lbl}']}` ({_fmt_dp(r[f'dp_{male_lbl}'])}) | "
            f"`{r[f'gt_{fem_lbl}']}` ({_fmt_dp(r[f'dp_{fem_lbl}'])}) | {r['description']} |"
        )

    if male_bam or fem_bam:
        def _smn_cell(b: dict[str, Any] | None) -> str:
            if not b or b.get("smn", {}).get("status") != "OK":
                return "Not run"
            s = b["smn"]
            return f"SMN1={s['smn1_cn']}, SMN2={s['smn2_cn']}, isCarrier={s['is_carrier']}, g.27134T>G={s['g27134tg']}"

        def _fmr1_cell(b: dict[str, Any] | None) -> str:
            if not b or b.get("expansion_hunter", {}).get("status") != "OK":
                return "Not run"
            fmr1 = b["expansion_hunter"].get("fmr1")
            return f"`{fmr1['genotype']}` (CI `{fmr1['ci']}`, {_repeat_class(fmr1, in_parens=True)})" if fmr1 else "Not called"

        def _eh_cell(b: dict[str, Any] | None) -> str:
            if not b or b.get("expansion_hunter", {}).get("status") != "OK":
                return "Not run"
            eh = b["expansion_hunter"]
            nc = _repeat_no_calls(eh)
            if eh["n_flagged"] == 0:
                return f"0/{eh['n_loci']} expanded{nc}" if nc else f"0/{eh['n_loci']} expanded (all normal)"
            return "; ".join(f"{r['locus']} `{r['genotype']}` ({_repeat_class(r, in_parens=True)})" for r in eh["flagged"]) + nc

        def _cyp_cell(b: dict[str, Any] | None) -> str:
            if not b or b.get("cyrius_cyp2d6", {}).get("status") != "OK":
                return "Not run"
            c = b["cyrius_cyp2d6"]
            gt = str(c.get("genotype") or "").strip()
            if not gt or gt.lower() == "none":
                raw_cn = c.get("total_cn_raw")
                cn_txt = f"Total_CN_raw={raw_cn}" if raw_cn is not None else "borderline CN"
                return f"No call ({cn_txt}; confirm CN clinically)"
            return f"`{gt}` ({c['filter']}; {c['cpic_phenotype']})"

        md.extend([
            "",
            "## 8. BAM-Based Blind-Spot Callers (ExpansionHunter, SMNCopyNumberCaller, Cyrius)",
            f"| Assay | {title_label(male_lbl)} | {title_label(fem_lbl)} |",
            "|---|---|---|",
            f"| **Fragile X (*FMR1* CGG Repeats)** | {_fmr1_cell(male_bam)} | {_fmr1_cell(fem_bam)} |",
            f"| **{_eh_loci_title('Other Repeat Expansions', male_bam, fem_bam, 'GRCh38 Loci')}** | {_eh_cell(male_bam)} | {_eh_cell(fem_bam)} |",
            f"| **SMA (*SMN1*/*SMN2* Exon 7 & 2+0)** | {_smn_cell(male_bam)} | {_smn_cell(fem_bam)} |",
            f"| ***CYP2D6* Star Alleles / CNVs / Hybrids** | {_cyp_cell(male_bam)} | {_cyp_cell(fem_bam)} |",
            "",
            "## 9. Remaining Reproductive Blind-Spot Checklist (Not Cleared by Short-Read 30x WGS)",
            *([f"- {_no_bam_note(only[1], female=bool(male_bam))}"] if only else []),
            "- **Both Partners *HBA1 / HBA2* (Alpha-Thalassemia):** 3.7 kb / 4.2 kb deletions.",
            "- **Both Partners *CYP21A2* (Congenital Adrenal Hyperplasia)** and ***GBA1* (Gaucher Disease):** Pseudogene homology interferes with short-read calling.",
            "- **Clinical Confirmation Note:** *FMR1*, *SMN1*, and *CYP2D6* were screened via research-grade BAM callers (`ExpansionHunter`, `SMNCopyNumberCaller`, `Cyrius`); confirm via a CLIA-certified clinical panel before reproductive or prescribing decisions.",
        ])
    else:
        md.extend([
            "",
            "## 8. Essential Reproductive Blind-Spot Checklist (Not Cleared by Short-Read 30x WGS)",
            "- **Maternal *FMR1* (Fragile X Syndrome):** CGG repeat expansion (invisible in short-read VCFs).",
            "- **Both Partners *SMN1* (Spinal Muscular Atrophy):** Exon 7 copy number & `2+0` silent carrier testing.",
            "- **Both Partners *HBA1 / HBA2* (Alpha-Thalassemia):** 3.7 kb / 4.2 kb deletions.",
            "- **Both Partners *CYP21A2* (Congenital Adrenal Hyperplasia)** and ***GBA1* (Gaucher Disease):** Pseudogene homology interferes with short-read calling.",
        ])

    report_path = out_dir / "couple_carrier_screening_report.md"
    report_path.write_text("\n".join(md) + "\n", encoding="utf-8")
    print(f"[Couple] Technical report written to {report_path}")

    plain_md = render_plain_language_summary(
        male_lbl=male_lbl,
        fem_lbl=fem_lbl,
        ref_meta=ref_meta,
        shared_snv_matches=shared_clinical_matches,
        shared_sv_only=shared_sv_only_matches,
        partner_rescue_rows=partner_rescue_rows,
        maternal_x_snv=maternal_x_snv,
        maternal_x_sv=maternal_x_sv,
        maternal_mt_snv=maternal_mt_snv,
        ad_acmg_hits=ad_acmg_hits,
        novel_acmg_lofs=novel_acmg_lofs,
        filtered_artifacts=filtered_artifacts,
        tm_merged=tm_merged,
        male_bam=male_bam,
        fem_bam=fem_bam,
        failed_runs=failed_runs,
        not_assessed_extra=not_assessed_extra,
        male_x_snv=male_x_snv,
        heading=couple_heading(
            f"Genetic Carrier Screening & Genome Comparison Summary ({title_label(male_lbl)} & {title_label(fem_lbl)})",
            partners, ref_meta["run_date"],
        ),
        # Read fresh, so a --from-existing-json re-render shows the card as Steps 10 and 11 last left it
        pgx_cards={lbl: load_pgx_card(rep) for lbl, rep in partners},
        include_apoe=args.include_apoe,
    )
    plain_path = out_dir / "plain_language_summary.md"
    plain_path.write_text(plain_md, encoding="utf-8")
    print(f"[Couple] Auto-generated plain-language summary written to {plain_path}")


if __name__ == "__main__":
    main()
