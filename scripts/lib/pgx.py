"""CPIC guideline pharmacogenomics (PGx) star-allele interpretation & medication card renderer."""

from __future__ import annotations

import datetime
import re
from typing import Any

from .cyp2d6_cpic import CYP2D6_ALLELE_AV, CYP2D6_AV_LABEL
from .genomics import normalize_gt_unphased
from .hla_traits import SECONDARY_ONLY, HLA_LOW_QUALITY, gene_display, hla_dropped, hla_secondary, hla_slots, low_quality_alleles
from .hla_traits import normalize_hla_allele as normalize_hla_allele  # re-exported for callers of lib.pgx
from .identity import IDENTITY_FAILED_PREFIX as IDENTITY_FAILED_PREFIX  # re-exported
from .identity import identity_line
from .identity import identity_title_prefix as identity_title_prefix  # re-exported for lib.pharmcat
from .ugt1a1 import counts_label, interpret_ugt1a1
from .versions import header_block

# CYP2D6 allele activity values: CPIC allele functionality table, vendored with its retrieval date
_CYP2D6_ALLELE_AV = CYP2D6_ALLELE_AV

# Card lines the owner approved (D-3, 12 Dec 2026); keep them verbatim
TPMT_NUDT15_COMBINED_NOTE = "Reduced TPMT and NUDT15: start at 20-50% of the normal thiopurine dose (CPIC 2025 update)."
CYP2D6_PM_METOPROLOL_NOTE = (
    "Metoprolol: use the lowest recommended starting dose and increase slowly; watch for a slow heart rate (CPIC 2024)."
)
CYP2D6_UM_5HT3_NOTE = (
    "Ondansetron, tropisetron: choose an alternative not broken down mainly by CYP2D6, such as granisetron (CPIC)."
)
CYP2B6_DRUGS = "Efavirenz, methadone, sertraline"
CYP2B6_SERTRALINE_NOTE = "Sertraline: see the CPIC SSRI guideline (CYP2C19 together with CYP2B6)."
CYP2B6_METHADONE_NOTE = "Methadone: No dose change from CYP2B6 (CPIC 2024)."

# Card header, legend and section 1b as the owner approved them (D-9, 12 Dec 2026); keep them verbatim
CARD_GENES_HEADING = "CPIC guideline genes (plus BCHE, which has no CPIC guideline)"
CARD_STATUS_LEGEND = (
    "ACTIONABLE: CPIC advises changing the drug or dose. MODERATE: caution or monitoring. "
    "PARTIAL: only some of the gene's variants could be checked. INCOMPLETE: not called. NORMAL: standard prescribing."
)
PHARMCAT_ONLY_HEADING = "Genes only PharmCAT calls"
# Genes PharmCAT calls that the card's own marker checks do not cover; section 1b shows PharmCAT's phenotype
PHARMCAT_ONLY_GENES = ("ABCG2", "CACNA1S", "CFTR", "CYP3A4", "IFNL3", "NAT2", "RYR1")
MALIGNANT_HYPERTHERMIA_NOTE = (
    "Linked to malignant hyperthermia under some anaesthetics: if PharmCAT reports a variant, tell your anaesthetist."
)
PHARMCAT_ONLY_NOTES = {
    "CACNA1S": MALIGNANT_HYPERTHERMIA_NOTE,
    "RYR1": MALIGNANT_HYPERTHERMIA_NOTE,
    "NAT2": "Hydralazine, isoniazid: see PharmCAT's report in the `pharmcat/` folder next to this card.",
}
# Section 1b's phenotype cell before Step 11 has run PharmCAT (Steps 7 and 10, or a failed or skipped Step 11),
# and for a gene PharmCAT ran on but left without a phenotype
PHARMCAT_ONLY_NOT_RUN = "PharmCAT not run"
PHARMCAT_ONLY_NOT_CALLED = "not called"


def _cyp2d6_haplotype_av(hap: str) -> float | None:
    """Compute CPIC activity value for a single CYP2D6 haplotype (handles tandems '+' and copies 'xN').

    Returns None when the haplotype cannot be parsed, including an empty haplotype or tandem part
    (e.g. the halves of a malformed '*1/' or '*1+'), so a missing allele never scores as no function.
    """
    total = 0.0
    for part in hap.strip().split("+"):
        part = part.strip()
        if not part:
            return None
        m = re.match(r"^(\*\d+)(?:x(\d+))?$", part)
        if not m:
            return None
        star, mult_s = m.group(1), m.group(2)
        if star not in _CYP2D6_ALLELE_AV:
            return None
        mult = int(mult_s) if mult_s else 1
        total += _CYP2D6_ALLELE_AV[star] * mult
    return total


def interpret_cyp2d6_cyrius(
    genotype: str | None,
    filter_status: str | None = None,
) -> dict[str, Any]:
    """Map a Cyrius BAM-based CYP2D6 call to CPIC Activity Score, phenotype, tier, and guidance."""
    drugs = "Codeine, tramadol, tamoxifen, TCAs (amitriptyline/nortriptyline), SSRIs (paroxetine/fluoxetine), ondansetron"
    gt = (genotype or "").strip()
    flt = (filter_status or "").strip()
    if not gt or gt.lower() in ("none", "no_call", ".") or (flt and flt.upper() != "PASS"):
        return {
            "gene": "CYP2D6",
            "diplotype": f"{gt or 'No call'} (Cyrius {flt or 'uncalled'})",
            "phenotype": "Indeterminate (BAM Cyrius)",
            "tier": "INCOMPLETE",
            "drugs": drugs,
            "guidance": "Cyrius could not unambiguously resolve CYP2D6 from BAM; confirm via clinical PGx assay before prescribing CYP2D6 substrates.",
            "activity_score": None,
            "source": "BAM_CYRIUS",
        }

    # Handle multi-option calls separated by ';' by evaluating the first if identical AS, else flagging
    options = [opt.strip() for opt in gt.split(";") if opt.strip()]
    scores: list[float | None] = []
    for opt in options:
        # A diplotype is exactly two haplotypes; anything else is unparseable, not a single-copy score
        haps = opt.split("/")
        avs = [_cyp2d6_haplotype_av(h) for h in haps] if len(haps) == 2 else [None]
        scores.append(sum(avs) if all(v is not None for v in avs) else None)

    valid_scores = [s for s in scores if s is not None]
    # An alternative that cannot be scored could have any activity, so it makes the whole call ambiguous
    if not valid_scores or len(valid_scores) < len(scores) or len(set(valid_scores)) > 1:
        return {
            "gene": "CYP2D6",
            "diplotype": f"{gt} (BAM Cyrius)",
            "phenotype": "Indeterminate / Uncertain Function",
            "tier": "MODERATE",
            "drugs": drugs,
            "guidance": "Cyrius resolved star alleles from BAM, but activity score is ambiguous or includes an uncurated allele; confirm clinically.",
            "activity_score": None,
            "source": "BAM_CYRIUS",
        }

    as_val = valid_scores[0]
    if as_val == 0.0:
        pheno = f"Poor Metabolizer (PM, AS={as_val:g})"
        tier = "ACTIONABLE"
        guidance = "Avoid codeine and tramadol (lack of analgesic efficacy); avoid or use alternative to tamoxifen; reduce TCA starting dose by 50% or use alternative per CPIC."
        guidance += f" {CYP2D6_PM_METOPROLOL_NOTE}"
    elif as_val <= 1.0:
        pheno = f"Intermediate Metabolizer (IM, AS={as_val:g})"
        tier = "ACTIONABLE"
        guidance = f"Reduced CYP2D6 metabolism ({CYP2D6_AV_LABEL}): use codeine/tramadol with caution (monitor efficacy) and consider 25% dose reduction for TCAs / alternative to tamoxifen if clinically indicated."
    elif as_val <= 2.25:
        pheno = f"Normal Metabolizer (NM, AS={as_val:g})"
        tier = "NORMAL"
        guidance = "Standard CPIC dosing for codeine, tramadol, tamoxifen, TCAs, SSRIs, and ondansetron (CNVs and CYP2D7 hybrids screened via BAM Cyrius)."
    else:
        pheno = f"Ultrarapid Metabolizer (UM, AS={as_val:g})"
        tier = "ACTIONABLE"
        guidance = "CRITICAL SAFETY ALERT: Avoid codeine and tramadol (life-threatening opioid toxicity risk from rapid morphine/O-desmethyltramadol formation); avoid TCAs or use alternative per CPIC."
        guidance += f" {CYP2D6_UM_5HT3_NOTE}"

    return {
        "gene": "CYP2D6",
        "diplotype": f"{gt} (BAM Cyrius)",
        "phenotype": pheno,
        "tier": tier,
        "drugs": drugs,
        "guidance": guidance,
        "activity_score": as_val,
        "source": "BAM_CYRIUS",
    }


def _alt_dosage(row: dict[str, Any] | None) -> int | None:
    """Return ALT allele count (0, 1, 2) for a targeted marker row, or None if not callable.

    A reference call below 10x or not PASS (REF_LOW_DP) is no call; only G6PD looks past it (_interpret_g6pd).
    """
    if not row:
        return None
    status = str(row.get("status") or "")
    if status in ("NOT_COVERED", "DIFFERENT_ALT", "VARIANT_LOW_CONFIDENCE", "REF_LOW_DP"):
        return None
    gt = normalize_gt_unphased(str(row.get("gt") or ""))
    if gt.startswith("0/0") or gt == "0":
        return 0
    if gt in ("0/1", "1/0", "1"):
        # "1" = haploid ALT call (hemizygous male X or homoplasmic MT)
        return 1
    if gt == "1/1":
        return 2
    return None


def _no_call_entry(
    gene: str, drugs: str, by_rs: dict[str, dict[str, Any]], rsids: tuple[str, ...], diplotype: str = "Indeterminate", note: str = ""
) -> dict[str, Any]:
    """Card row for a gene whose marker(s) gave no usable call, naming each marker and its Step 7 status."""
    missing = [f"{rs} ({(by_rs.get(rs) or {}).get('status') or 'not genotyped'})" for rs in rsids if _alt_dosage(by_rs.get(rs)) is None]
    return {
        "gene": gene,
        "diplotype": diplotype,
        "phenotype": "Indeterminate",
        "tier": "INCOMPLETE",
        "drugs": drugs,
        "guidance": f"No usable call at {', '.join(missing)}; confirm clinically if prescribing.{note}",
    }


def _ab_value(row: dict[str, Any] | None) -> float | None:
    """Return the ALT allele balance (heteroplasmy fraction for MT) or None when missing/NaN."""
    if not row:
        return None
    try:
        val = float(row.get("ab"))
    except (TypeError, ValueError):
        return None
    return None if val != val else val  # NaN check


# CPIC HLA risk alleles (two-field) with affected drugs and summary guidance.
CPIC_HLA_RISK_ALLELES: dict[str, tuple[str, str]] = {
    "HLA-B*57:01": (
        "Abacavir",
        "Do not use abacavir (CPIC: high risk of abacavir hypersensitivity). Also linked to flucloxacillin liver injury.",
    ),
    "HLA-B*58:01": (
        "Allopurinol",
        "Avoid allopurinol (CPIC: high risk of SJS/TEN and DRESS); use an alternative urate-lowering drug.",
    ),
    "HLA-B*15:02": (
        "Carbamazepine, oxcarbazepine, phenytoin/fosphenytoin",
        "Avoid carbamazepine and oxcarbazepine unless already taken long-term without reaction; avoid phenytoin/fosphenytoin (CPIC: SJS/TEN risk).",
    ),
    "HLA-A*31:01": (
        "Carbamazepine",
        "Avoid carbamazepine unless already taken long-term without reaction; if no alternative, use with close monitoring (CPIC: SJS/TEN, DRESS and rash risk).",
    ),
}

HLA_PGX_GENES: tuple[str, ...] = ("HLA-A", "HLA-B")


def _hla_gene_drugs(gene: str) -> str:
    return ", ".join(sorted({d for k, (d, _) in CPIC_HLA_RISK_ALLELES.items() if k.startswith(gene + "*")}))


def interpret_hla_typing(hla: dict[str, Any] | None) -> list[dict[str, Any]]:
    """Map BAM-based HLA-A / HLA-B typing (T1K) to CPIC hypersensitivity risk entries."""
    if not hla or hla.get("status") != "OK":
        return []
    entries: list[dict[str, Any]] = []
    for gene in HLA_PGX_GENES:
        slots = hla_slots(hla, gene)
        dropped = hla_dropped(hla, gene)
        gene_drugs = _hla_gene_drugs(gene)
        if not slots:
            entries.append({
                "gene": gene,
                "diplotype": "No confident call",
                "phenotype": "Indeterminate (BAM T1K)",
                "tier": "INCOMPLETE",
                "drugs": gene_drugs,
                "guidance": "T1K could not type this gene confidently from the BAM; use clinical HLA typing before prescribing the listed drugs.",
                "source": "BAM_T1K",
            })
            continue
        dip = gene_display(slots, dropped)
        low_q = low_quality_alleles(slots)
        low_note = (
            f" Low-confidence call for {', '.join(low_q)} (T1K quality < {HLA_LOW_QUALITY:g}): confirm with clinical HLA typing before prescribing the listed drugs."
            if low_q
            else ""
        )
        certain = sorted({c[0] for c, _ in slots if len(c) == 1 and c[0] in CPIC_HLA_RISK_ALLELES})
        possible = sorted({a for c, _ in slots if len(c) > 1 for a in c if a in CPIC_HLA_RISK_ALLELES} - set(certain))
        hits = certain + possible
        # A risk allele T1K lists only among its secondary alleles (genotype.tsv column 9), not in its calls (D-13)
        secondary = sorted(a for a in hla_secondary(hla, gene) if a in CPIC_HLA_RISK_ALLELES)
        if dropped and not hits:
            # The unknown second allele could be a risk allele
            entries.append({
                "gene": gene,
                "diplotype": f"{dip} (BAM T1K)",
                "phenotype": "Indeterminate (BAM T1K)",
                "tier": "INCOMPLETE",
                "drugs": gene_drugs,
                "guidance": "T1K could not type the second allele of this gene confidently from the BAM; use clinical HLA typing before prescribing the listed drugs.",
                "source": "BAM_T1K",
            })
        elif hits:
            labels = [h.removeprefix("HLA-") for h in certain] + [f"possible {h.removeprefix('HLA-')} (tied call)" for h in possible]
            entries.append({
                "gene": gene,
                "diplotype": f"{dip} (BAM T1K)",
                "phenotype": "Positive for " + ", ".join(labels),
                "tier": "ACTIONABLE",
                "drugs": "; ".join(CPIC_HLA_RISK_ALLELES[h][0] for h in hits),
                "guidance": " ".join(CPIC_HLA_RISK_ALLELES[h][1] for h in hits)
                + " Research-grade call: confirm with clinical HLA typing."
                + low_note,
                "source": "BAM_T1K",
            })
        elif secondary:
            entries.append({
                "gene": gene,
                "diplotype": f"{dip} (BAM T1K)",
                "phenotype": "; ".join(f"{h.removeprefix('HLA-')}: {SECONDARY_ONLY}" for h in secondary),
                "tier": "INCOMPLETE",
                "drugs": "; ".join(CPIC_HLA_RISK_ALLELES[h][0] for h in secondary),
                "guidance": " ".join(CPIC_HLA_RISK_ALLELES[h][1] for h in secondary)
                + " Research-grade call: confirm with clinical HLA typing."
                + low_note,
                "source": "BAM_T1K",
            })
        else:
            tested = ", ".join(k.removeprefix("HLA-") for k in CPIC_HLA_RISK_ALLELES if k.startswith(gene + "*"))
            entries.append({
                "gene": gene,
                "diplotype": f"{dip} (BAM T1K)",
                "phenotype": f"Negative for {tested}",
                "tier": "NORMAL",
                "drugs": gene_drugs,
                "guidance": (
                    f"No CPIC HLA risk allele called, but {', '.join(low_q)} is a low-confidence call (T1K quality < {HLA_LOW_QUALITY:g}); confirm with clinical HLA typing before prescribing the listed drugs."
                    if low_q
                    else "No CPIC HLA risk allele found; standard prescribing for the listed drugs."
                ),
                "source": "BAM_T1K",
            })
    return entries


_G6PD_DEFICIENT: dict[str, tuple[str, bool]] = {
    # rsid: (allele label, is an A- allele carried on the c.376A>G backbone)
    "rs1050828": ("A- (c.202A)", True),
    "rs137852328": ("A- (c.680T)", True),
    "rs76723693": ("A- (c.968C)", True),
    "rs5030868": ("Mediterranean", False),
    "rs72554665": ("Canton", False),
    "rs72554664": ("Kaiping", False),
}
_G6PD_A_RS = "rs1050829"
_G6PD_DRUGS = "Rasburicase, pegloticase, tafenoquine, primaquine, dapsone, methylene blue, nitrofurantoin, sulfonamides"
_MT_RNR1_RS: dict[str, str] = {
    "rs267606617": "m.1555A>G",
    "rs267606619": "m.1494C>T",
    "rs267606618": "m.1095T>C",
}
_AMINOGLYCOSIDES = "Aminoglycosides (gentamicin, tobramycin, amikacin, streptomycin, neomycin)"


def _interpret_g6pd(by_rs: dict[str, dict[str, Any]], sex: str) -> dict[str, Any] | None:
    """CPIC 2022 G6PD genotype-to-phenotype for the common deficiency alleles (X-linked, sex-aware)."""
    rsids = list(_G6PD_DEFICIENT) + [_G6PD_A_RS]
    if not any(rs in by_rs for rs in rsids):
        return None  # markers not genotyped in this run (older targeted_markers.tsv)

    def _dose(row: dict[str, Any] | None) -> int | None:
        # A low-depth reference row counts as 0 here; _too_shallow below decides whether it is deep enough
        return 0 if row and str(row.get("status") or "") == "REF_LOW_DP" else _alt_dosage(row)

    doses = {rs: _dose(by_rs.get(rs)) for rs in rsids}
    base = {"gene": "G6PD", "drugs": _G6PD_DRUGS}
    if any(v is None for v in doses.values()):
        return {
            **base,
            "diplotype": "Indeterminate",
            "phenotype": "Indeterminate",
            "tier": "INCOMPLETE",
            "guidance": "One or more G6PD loci lacked PASS >=10x coverage; use a G6PD enzyme activity test before high-risk drugs.",
        }

    male = sex == "M"

    def _too_shallow(row: dict[str, Any] | None) -> bool:
        # REF calls below 10x are indeterminate, except hemizygous male X at >= 6x (Step 4 HEMI threshold);
        # the exception is for depth only, so a non-PASS call stays indeterminate
        if not row or str(row.get("status") or "") != "REF_LOW_DP":
            return False
        if str(row.get("filter") or "PASS") != "PASS":
            return True
        try:
            dp = float(row.get("dp"))
        except (TypeError, ValueError):
            return True
        return not (male and dp >= 6)

    if any(_too_shallow(by_rs.get(rs)) for rs in rsids):
        return {
            **base,
            "diplotype": "Indeterminate (low depth)",
            "phenotype": "Indeterminate",
            "tier": "INCOMPLETE",
            "guidance": "One or more G6PD loci had a reference call below the depth threshold; use a G6PD enzyme activity test before high-risk drugs.",
        }

    def_alleles: list[str] = []
    n_a_minus = 0
    for rs, (label, is_a_minus) in _G6PD_DEFICIENT.items():
        n = min(doses[rs], 1) if male else doses[rs]
        def_alleles += [label] * n
        n_a_minus += n if is_a_minus else 0
    n_376 = min(doses[_G6PD_A_RS], 1) if male else doses[_G6PD_A_RS]
    other = ["A (c.376G)"] * max(0, n_376 - n_a_minus)
    ploidy = 1 if male else 2
    alleles = (def_alleles + other)[:ploidy]
    while len(alleles) < ploidy:
        alleles.append("B (reference)")
    dip = "/".join(alleles) + (" (hemizygous)" if male else "")
    n_def = min(len(def_alleles), ploidy)

    deficient_note = (
        "Avoid rasburicase, pegloticase and tafenoquine; check the CPIC G6PD guideline (2022) before primaquine, dapsone, "
        "methylene blue, nitrofurantoin or sulfonamides; avoid fava beans. Confirm with a quantitative G6PD enzyme activity test."
    )
    if (male and n_def >= 1) or (not male and n_def >= 2):
        phase_note = "" if male or len(set(def_alleles)) == 1 else " (assumes the two deficient alleles are on different X chromosomes; phase unverified)"
        return {**base, "diplotype": dip, "phenotype": "Deficient" + phase_note, "tier": "ACTIONABLE", "guidance": deficient_note}
    if n_def == 1:
        if sex == "F":
            return {
                **base,
                "diplotype": dip,
                "phenotype": "Variable (heterozygous female)",
                "tier": "ACTIONABLE",
                "guidance": "Activity can range from normal to deficient (X-inactivation). Get a quantitative G6PD enzyme activity test before "
                "rasburicase, pegloticase, tafenoquine or primaquine, and treat as deficient until then.",
            }
        return {
            **base,
            "diplotype": dip,
            "phenotype": "Indeterminate (sample sex unknown)",
            "tier": "MODERATE",
            "guidance": "One deficient allele found but sample sex is missing from config/samples.tsv; get a G6PD enzyme activity test.",
        }
    return {
        **base,
        "diplotype": dip,
        "phenotype": "Normal",
        "tier": "NORMAL",
        "guidance": "Common deficiency alleles absent. Over 200 rare G6PD variants exist: check the carrier report for ClinVar G6PD hits.",
    }


def _interpret_mt_rnr1(by_rs: dict[str, dict[str, Any]]) -> dict[str, Any] | None:
    """CPIC 2021 MT-RNR1 aminoglycoside guideline (m.1555A>G, m.1494C>T, m.1095T>C)."""
    if not any(rs in by_rs for rs in _MT_RNR1_RS):
        return None
    base = {"gene": "MT-RNR1", "drugs": _AMINOGLYCOSIDES}
    doses = {rs: _alt_dosage(by_rs.get(rs)) for rs in _MT_RNR1_RS}
    present: list[str] = []
    for rs, label in _MT_RNR1_RS.items():
        if doses[rs]:
            gt = normalize_gt_unphased(str(by_rs[rs].get("gt") or ""))
            ab = _ab_value(by_rs[rs])
            if gt in ("1", "1/1"):
                state = "homoplasmic" if ab is None else f"homoplasmic, AF={ab:.2f}"
            else:
                state = "heteroplasmic" if ab is None else f"heteroplasmic, AF={ab:.2f}"
            present.append(f"{label} ({state})")
    if present:
        return {
            **base,
            "diplotype": "; ".join(present),
            "phenotype": "Increased Risk of Aminoglycoside-Induced Hearing Loss",
            "tier": "ACTIONABLE",
            "guidance": "Avoid aminoglycosides unless the infection risk outweighs permanent hearing loss and no alternative exists (CPIC 2021); "
            "even single doses can cause deafness. Maternal relatives share this mitochondrial variant.",
        }
    if any(v is None for v in doses.values()):
        return {
            **base,
            "diplotype": "Indeterminate",
            "phenotype": "Indeterminate",
            "tier": "INCOMPLETE",
            "guidance": "One or more MT-RNR1 loci lacked PASS >=10x coverage; use clinical MT-RNR1 testing before elective aminoglycoside use.",
        }
    return {
        **base,
        "diplotype": "Reference (m.1555A, m.1494C, m.1095T)",
        "phenotype": "Normal Risk",
        "tier": "NORMAL",
        "guidance": "No CPIC MT-RNR1 risk variant found; standard aminoglycoside use with usual monitoring.",
    }


def interpret_pgx_profile(
    marker_rows: list[dict[str, Any]],
    cyrius_cyp2d6: dict[str, Any] | None = None,
    sex: str = "",
    hla: dict[str, Any] | None = None,
    ugt1a1_ta: dict[str, Any] | None = None,
    bam_run_date: str | None = None,
    bam_medium_confidence: bool = False,
) -> list[dict[str, Any]]:
    """
    Map targeted PGx marker rows (from 07_deep_analysis.py) into structured CPIC
    diplotype, phenotype, actionability tier, affected drug classes, and clinical notes.

    `sex` ('M'/'F') drives X-linked G6PD calls; `hla` is the Step 10 T1K payload;
    `ugt1a1_ta` is the Step 10 UGT1A1 promoter TA-repeat count (*28 / *36 / *37).
    `bam_run_date` (ISO date; see bam_run_date_of) is the date of the BAM run those Step 10 results come from, and
    `bam_medium_confidence` marks them as coming from a BAM run on an alignment file other than the current one.
    Rows from those results carry both as "bam_run_date" / "bam_confidence"; the card prints them next to the row's
    source. The diplotype text itself is left as it was, so the annual snapshot does not see a change.
    """
    by_rs = {str(r["rsid"]): r for r in marker_rows}
    results: list[dict[str, Any]] = []
    bam_date = _clean_date(bam_run_date)
    bam_when = _bam_provenance(bam_date, bam_medium_confidence)
    bam_when_txt = f", {bam_when}" if bam_when else ""

    def _d(rsid: str) -> int | None:
        return _alt_dosage(by_rs.get(rsid))

    # 1. CYP2C19 (*2, *3, *4 = No Function; *17 = Increased Function)
    d2, d3, d4, d17 = _d("rs4244285"), _d("rs4986893"), _d("rs28399504"), _d("rs12248560")
    if None in (d2, d3, d4, d17):
        results.append({
            "gene": "CYP2C19",
            "diplotype": "Indeterminate (low coverage / QC)",
            "phenotype": "Indeterminate",
            "tier": "INCOMPLETE",
            "drugs": "Clopidogrel, PPIs (omeprazole/pantoprazole), SSRIs (citalopram/escitalopram/sertraline), voriconazole",
            "guidance": "One or more defining CYP2C19 loci lacked PASS >=10x coverage; confirm clinically if prescribing.",
        })
    else:
        lof_alleles: list[str] = ["*2"] * d2 + ["*3"] * d3 + ["*4"] * d4
        inc_alleles: list[str] = ["*17"] * d17
        alleles = (lof_alleles + inc_alleles)[:2]
        while len(alleles) < 2:
            alleles.insert(0, "*1")
        dip = "/".join(sorted(alleles, key=lambda a: int(a[1:])))  # star-number order: *2/*17, not *17/*2
        n_lof = len(lof_alleles)
        n_inc = len(inc_alleles)
        if n_lof >= 2:
            pheno, tier = "Poor Metabolizer (PM)", "ACTIONABLE"
            note = "Avoid clopidogrel (use prasugrel/ticagrelor); consider 50% dose reduction for citalopram/escitalopram/sertraline; monitor voriconazole."
        elif n_lof == 1 and n_inc >= 1:
            pheno, tier = "Intermediate Metabolizer (IM) (*17 + LoF)", "ACTIONABLE"
            note = "Avoid clopidogrel for ACS/PCI (alternative antiplatelet recommended); standard/cautious dosing for PPIs & SSRIs."
        elif n_lof == 1:
            pheno, tier = "Intermediate Metabolizer (IM)", "ACTIONABLE"
            note = "Avoid clopidogrel for ACS/PCI (reduced activation; consider prasugrel/ticagrelor); lower PPI maintenance dose may suffice."
        elif n_inc >= 2:
            pheno, tier = "Ultrarapid Metabolizer (UM)", "ACTIONABLE"
            note = "Increased PPI clearance (consider higher initial dose for H. pylori/ulcer); consider alternative to citalopram/escitalopram or voriconazole."
        elif n_inc == 1:
            pheno, tier = "Rapid Metabolizer (RM)", "MODERATE"
            note = "Faster clearance of PPIs and voriconazole; standard clopidogrel activation; monitor response to escitalopram/citalopram."
        else:
            pheno, tier = "Normal Metabolizer (NM)", "NORMAL"
            note = "Standard CPIC dosing for clopidogrel, PPIs, SSRIs, and voriconazole."
        results.append({
            "gene": "CYP2C19",
            "diplotype": dip,
            "phenotype": pheno,
            "tier": tier,
            "drugs": "Clopidogrel, PPIs (omeprazole/pantoprazole), SSRIs (citalopram/escitalopram/sertraline), voriconazole",
            "guidance": note,
        })

    # 2. SLCO1B1 (c.521T>C, rs4149056 -> *5/*15 Decreased Function)
    d_slco = _d("rs4149056")
    if d_slco is None:
        results.append({
            "gene": "SLCO1B1",
            "diplotype": "Indeterminate",
            "phenotype": "Indeterminate",
            "tier": "INCOMPLETE",
            "drugs": "Statins (simvastatin, atorvastatin, rosuvastatin, pravastatin)",
            "guidance": "Locus lacked PASS >=10x coverage.",
        })
    elif d_slco == 2:
        results.append({
            "gene": "SLCO1B1",
            "diplotype": "*5/*5 (or *15/*15; c.521C/C)",
            "phenotype": "Poor Function",
            "tier": "ACTIONABLE",
            "drugs": "Statins (simvastatin, atorvastatin, lovastatin, rosuvastatin)",
            "guidance": "High myopathy risk with simvastatin (avoid; use rosuvastatin/pravastatin/fluvastatin at lower dose per CPIC 2022).",
        })
    elif d_slco == 1:
        results.append({
            "gene": "SLCO1B1",
            "diplotype": "*1/*5 (or *1/*15; c.521T/C)",
            "phenotype": "Decreased Function",
            "tier": "ACTIONABLE",
            "drugs": "Statins (simvastatin, atorvastatin, lovastatin)",
            "guidance": "Increased myopathy risk on simvastatin >20 mg (prefer lower dose or alternative statin such as rosuvastatin/pravastatin).",
        })
    else:
        results.append({
            "gene": "SLCO1B1",
            "diplotype": "*1/*1 (c.521T/T)",
            "phenotype": "Normal Function",
            "tier": "NORMAL",
            "drugs": "Statins (simvastatin, atorvastatin, rosuvastatin)",
            "guidance": "Standard statin starting doses per clinical lipid guidelines.",
        })

    # 3. Warfarin triad: CYP2C9 (*2, *3) + VKORC1 (-1639G>A) + CYP4F2 (*3)
    c2, c3 = _d("rs1799853"), _d("rs1057910")
    if None in (c2, c3):
        results.append({
            "gene": "CYP2C9",
            "diplotype": "Indeterminate",
            "phenotype": "Indeterminate",
            "tier": "INCOMPLETE",
            "drugs": "Warfarin, NSAIDs (celecoxib, ibuprofen, meloxicam, piroxicam), phenytoin",
            "guidance": "Locus lacked PASS >=10x coverage.",
        })
    else:
        c_alleles = (["*2"] * c2 + ["*3"] * c3)[:2]
        while len(c_alleles) < 2:
            c_alleles.insert(0, "*1")
        dip = "/".join(sorted(c_alleles))
        score = sum(1.0 if a == "*1" else (0.5 if a == "*2" else 0.0) for a in c_alleles)
        if score <= 0.5:
            pheno, tier = f"Poor Metabolizer (AS={score:.1f})", "ACTIONABLE"
            note = "Markedly reduced clearance: major warfarin dose reduction; avoid piroxicam/meloxicam/tenoxicam and use lowest effective NSAID dose; 50% phenytoin maintenance reduction."
        elif score <= 1.5:
            pheno, tier = f"Intermediate Metabolizer (AS={score:.1f})", "MODERATE" if score == 1.5 else "ACTIONABLE"
            note = "Reduced warfarin clearance (lower starting dose); for AS=1.0 consider 25-50% lower NSAID/phenytoin starting dose."
        else:
            pheno, tier = "Normal Metabolizer (AS=2.0)", "NORMAL"
            note = "Standard CPIC dosing for warfarin (combine with VKORC1), NSAIDs, and phenytoin."
        results.append({
            "gene": "CYP2C9",
            "diplotype": dip,
            "phenotype": pheno,
            "tier": tier,
            "drugs": "Warfarin, NSAIDs (celecoxib, ibuprofen, meloxicam, piroxicam), phenytoin",
            "guidance": note,
        })

    d_vk = _d("rs9923231")
    if d_vk is None:
        results.append(_no_call_entry("VKORC1", "Warfarin", by_rs, ("rs9923231",)))
    else:
        if d_vk == 2:
            vk_dip, vk_ph, vk_t, vk_n = "A/A (-1639 T/T fwd)", "High Warfarin Sensitivity", "ACTIONABLE", "Requires substantially lower warfarin dose (~40-50% reduction; use CPIC/IWPC warfarin dosing algorithm with CYP2C9)."
        elif d_vk == 1:
            vk_dip, vk_ph, vk_t, vk_n = "G/A (-1639 C/T fwd)", "Intermediate Warfarin Sensitivity", "MODERATE", "Moderately lower warfarin dose requirement (~20-25% reduction; combine with CYP2C9 and clinical factors)."
        else:
            vk_dip, vk_ph, vk_t, vk_n = "G/G (-1639 C/C fwd)", "Normal Warfarin Sensitivity", "NORMAL", "Standard warfarin sensitivity (combine with CYP2C9)."
        results.append({
            "gene": "VKORC1",
            "diplotype": vk_dip,
            "phenotype": vk_ph,
            "tier": vk_t,
            "drugs": "Warfarin",
            "guidance": vk_n,
        })

    d_4f2 = _d("rs2108622")
    if d_4f2 is None:
        results.append(_no_call_entry("CYP4F2", "Warfarin", by_rs, ("rs2108622",)))
    else:
        if d_4f2 >= 1:
            f_dip = "*3/*3" if d_4f2 == 2 else "*1/*3"
            results.append({
                "gene": "CYP4F2",
                "diplotype": f_dip,
                "phenotype": "Reduced Vitamin K Metabolism",
                "tier": "MODERATE",
                "drugs": "Warfarin",
                "guidance": "Associated with ~5-10% higher warfarin dose requirement (CPIC optional modifier alongside CYP2C9/VKORC1).",
            })
        else:
            results.append({
                "gene": "CYP4F2",
                "diplotype": "*1/*1",
                "phenotype": "Normal Function",
                "tier": "NORMAL",
                "drugs": "Warfarin",
                "guidance": "No CYP4F2 warfarin dose adjustment indicated.",
            })

    # 4. DPYD (Fluoropyrimidines: 5-FU, capecitabine — CPIC Activity Score)
    d_2a, d_13, d_2846, d_hapb3 = _d("rs3918290"), _d("rs55886062"), _d("rs67376798"), _d("rs75017182")
    if None in (d_2a, d_13, d_2846, d_hapb3):
        results.append({
            "gene": "DPYD",
            "diplotype": "Indeterminate",
            "phenotype": "Indeterminate",
            "tier": "INCOMPLETE",
            "drugs": "Fluoropyrimidines (5-fluorouracil / 5-FU, capecitabine)",
            "guidance": "One or more DPYD loci lacked PASS >=10x coverage; clinical DPYD testing required before 5-FU/capecitabine.",
        })
    else:
        # Each no-function allele (*2A, *13) subtracts 1.0; each decreased-function (c.2846A>T, HapB3) subtracts 0.5
        reduction = min(2.0, 1.0 * (d_2a + d_13) + 0.5 * (d_2846 + d_hapb3))
        as_score = max(0.0, 2.0 - reduction)
        found_vars = (
            (["*2A"] * d_2a) + (["*13"] * d_13) + (["c.2846A>T"] * d_2846) + (["HapB3"] * d_hapb3)
        )
        dip = "/".join(found_vars[:2]) if len(found_vars) >= 2 else (f"Normal/{found_vars[0]}" if found_vars else "Normal/Normal")
        if as_score <= 0.5:
            pheno, tier = f"Poor Metabolizer (AS={as_score:.1f})", "ACTIONABLE"
            note = "CRITICAL SAFETY ALERT: Avoid 5-FU and capecitabine (life-threatening toxicity risk)."
        elif as_score < 2.0:
            pheno, tier = f"Intermediate Metabolizer (AS={as_score:.1f})", "ACTIONABLE"
            note = "Reduce 5-FU / capecitabine starting dose by 50% and titrate based on toxicity/TDM per CPIC."
        else:
            pheno, tier = "Normal Metabolizer (AS=2.0)", "NORMAL"
            note = "Standard fluoropyrimidine dosing (note: does not exclude ultra-rare non-panel DPYD variants)."
        results.append({
            "gene": "DPYD",
            "diplotype": dip,
            "phenotype": pheno,
            "tier": tier,
            "drugs": "Fluoropyrimidines (5-FU, capecitabine)",
            "guidance": note,
        })

    # 5. TPMT (*2, *3B, *3C -> *3A when *3B + *3C in cis)
    t2, t3b, t3c = _d("rs1800462"), _d("rs1800460"), _d("rs1142345")
    tpmt_im = False
    if None in (t2, t3b, t3c):
        results.append({
            "gene": "TPMT",
            "diplotype": "Indeterminate",
            "phenotype": "Indeterminate",
            "tier": "INCOMPLETE",
            "drugs": "Thiopurines (azathioprine, 6-mercaptopurine, thioguanine)",
            "guidance": "One or more TPMT loci lacked PASS >=10x coverage.",
        })
    else:
        # Standard CPIC phasing convention: *3B + *3C het is overwhelmingly *1/*3A (cis)
        if t3b == 1 and t3c == 1 and t2 == 0:
            dip, n_def = "*1/*3A (assumed cis; phase unverified)", 1
        elif t3b == 2 and t3c == 2:
            dip, n_def = "*3A/*3A", 2
        else:
            t_alleles = (["*2"] * t2 + ["*3B"] * t3b + ["*3C"] * t3c)[:2]
            n_def = len(t_alleles)
            while len(t_alleles) < 2:
                t_alleles.insert(0, "*1")
            dip = "/".join(sorted(t_alleles))
        if n_def >= 2:
            pheno, tier, note = "Poor Metabolizer (PM)", "ACTIONABLE", "CRITICAL SAFETY ALERT: Avoid thiopurines for non-malignant conditions or reduce dose 10-fold (3x/week) for malignancy."
        elif n_def == 1:
            tpmt_im = True
            pheno, tier, note = "Intermediate Metabolizer (IM)", "ACTIONABLE", "Start thiopurines at 30-80% of standard dose per CPIC to prevent myelosuppression."
        else:
            pheno, tier, note = "Normal Metabolizer (NM)", "NORMAL", "Standard thiopurine dosing (also check NUDT15)."
        results.append({
            "gene": "TPMT",
            "diplotype": dip,
            "phenotype": pheno,
            "tier": tier,
            "drugs": "Thiopurines (azathioprine, 6-MP, thioguanine)",
            "guidance": note,
        })

    # 6. NUDT15 (*3)
    d_nudt = _d("rs116855232")
    if d_nudt is None:
        results.append(_no_call_entry("NUDT15", "Thiopurines (azathioprine, 6-MP, thioguanine)", by_rs, ("rs116855232",)))
    else:
        if d_nudt == 2:
            results.append({
                "gene": "NUDT15", "diplotype": "*3/*3", "phenotype": "Poor Metabolizer (PM)",
                "tier": "ACTIONABLE", "drugs": "Thiopurines (azathioprine, 6-MP, thioguanine)",
                "guidance": "CRITICAL SAFETY ALERT: Avoid thiopurines or drastically reduce dose (severe leukopenia risk).",
            })
        elif d_nudt == 1:
            results.append({
                "gene": "NUDT15", "diplotype": "*1/*3", "phenotype": "Intermediate Metabolizer (IM)",
                "tier": "ACTIONABLE", "drugs": "Thiopurines (azathioprine, 6-MP, thioguanine)",
                "guidance": "Start at 30-80% of standard thiopurine dose per CPIC.",
            })
        else:
            results.append({
                "gene": "NUDT15", "diplotype": "*1/*1", "phenotype": "Normal Metabolizer (NM)",
                "tier": "NORMAL", "drugs": "Thiopurines (azathioprine, 6-MP, thioguanine)",
                "guidance": "Standard thiopurine dosing (combine with TPMT).",
            })

    # Both TPMT and NUDT15 intermediate: CPIC's combined starting dose goes on both rows
    if tpmt_im and d_nudt == 1:
        for r in results:
            if r["gene"] in ("TPMT", "NUDT15"):
                r["guidance"] = f"{r['guidance']} {TPMT_NUDT15_COMBINED_NOTE}"

    # 7. CYP3A5 (*3)
    d_3a5 = _d("rs776746")
    if d_3a5 is None:
        results.append(_no_call_entry("CYP3A5", "Tacrolimus", by_rs, ("rs776746",)))
    else:
        if d_3a5 == 2:
            results.append({
                "gene": "CYP3A5", "diplotype": "*3/*3", "phenotype": "Poor Metabolizer (Non-Expressor)",
                "tier": "NORMAL", "drugs": "Tacrolimus",
                "guidance": "Standard tacrolimus starting dose (most common genotype in European ancestry; use therapeutic drug monitoring).",
            })
        elif d_3a5 == 1:
            results.append({
                "gene": "CYP3A5", "diplotype": "*1/*3", "phenotype": "Intermediate Metabolizer (Expressor)",
                "tier": "ACTIONABLE", "drugs": "Tacrolimus",
                "guidance": "Faster tacrolimus clearance: CPIC recommends 1.5-2x higher starting dose (not exceeding 0.3 mg/kg/day) with TDM.",
            })
        else:
            results.append({
                "gene": "CYP3A5", "diplotype": "*1/*1", "phenotype": "Normal Metabolizer (Expressor)",
                "tier": "ACTIONABLE", "drugs": "Tacrolimus",
                "guidance": "Faster tacrolimus clearance: CPIC recommends 1.5-2x higher starting dose (not exceeding 0.3 mg/kg/day) with TDM.",
            })

    # 8. CYP2B6 (*9/*6 c.516G>T)
    d_2b6 = _d("rs3745274")
    if d_2b6 is None:
        results.append(_no_call_entry("CYP2B6", CYP2B6_DRUGS, by_rs, ("rs3745274",)))
    else:
        if d_2b6 == 2:
            results.append({
                "gene": "CYP2B6", "diplotype": "*6/*6 (or *9/*9; c.516T/T)", "phenotype": "Poor Metabolizer (PM)",
                "tier": "ACTIONABLE", "drugs": CYP2B6_DRUGS,
                "guidance": "Increased CNS toxicity risk on standard efavirenz 600 mg (CPIC: consider 400 mg or alternative)."
                            f" {CYP2B6_METHADONE_NOTE} {CYP2B6_SERTRALINE_NOTE}",
            })
        elif d_2b6 == 1:
            results.append({
                "gene": "CYP2B6", "diplotype": "*1/*6 (or *1/*9; c.516G/T)", "phenotype": "Intermediate Metabolizer (IM)",
                "tier": "MODERATE", "drugs": CYP2B6_DRUGS,
                "guidance": "Moderately reduced clearance; standard efavirenz or 400 mg if CNS side effects occur."
                            f" {CYP2B6_METHADONE_NOTE} {CYP2B6_SERTRALINE_NOTE}",
            })
        else:
            results.append({
                "gene": "CYP2B6", "diplotype": "*1/*1 (c.516G/G)", "phenotype": "Normal Metabolizer (NM)",
                "tier": "NORMAL", "drugs": CYP2B6_DRUGS,
                "guidance": f"Standard dosing. {CYP2B6_METHADONE_NOTE} {CYP2B6_SERTRALINE_NOTE}",
            })

    # 9. UGT1A1: *6 from the VCF; *28 / *36 / *37 from the Step 10 BAM TA-repeat count when it made a call
    d_ugt = _d("rs4148323")
    ta = ugt1a1_ta or {}
    ta_note = ""
    if "counts" in ta and ta.get("status") != "OK":
        why = "too few spanning read pairs" if ta.get("status") == "LOW_DEPTH" else "not decisive"
        ta_note = (f" BAM TA-repeat count {why}: {counts_label(ta['counts']) or 'no spanning reads'} "
                   f"over {ta.get('spanning_fragments', 0)} read pairs{bam_when_txt}.")
    if ta.get("status") == "OK" and ta.get("alleles"):
        results.append(interpret_ugt1a1(d_ugt, ta))
    elif d_ugt is not None:
        if d_ugt >= 1:
            u_dip = "*6/*6" if d_ugt == 2 else "*1/*6"
            results.append({
                "gene": "UGT1A1", "diplotype": f"{u_dip} (*28 unassessed)",
                "phenotype": "Poor Metabolizer" if d_ugt == 2 else "Intermediate Metabolizer",
                "tier": "ACTIONABLE" if d_ugt == 2 else "MODERATE",
                "drugs": "Irinotecan, atazanavir",
                "guidance": "Increased neutropenia/hyperbilirubinemia risk (note: *28 promoter TA-repeat is not resolved by standard VCFs)." + ta_note,
            })
        else:
            results.append({
                "gene": "UGT1A1", "diplotype": "No *6 (*28 unassessed)",
                "phenotype": "Partial — *6 Negative",
                "tier": "PARTIAL",
                "drugs": "Irinotecan, atazanavir",
                "guidance": "Negative for *6; clinical test needed to rule out *28 TA-repeat before irinotecan/atazanavir." + ta_note,
            })

    else:
        results.append(_no_call_entry("UGT1A1", "Irinotecan, atazanavir", by_rs, ("rs4148323",), note=ta_note))

    # 10. BCHE (Succinylcholine / mivacurium)
    bk, ba = _d("rs1803274"), _d("rs1799807")
    if ba is not None and ba >= 2 and bk is None:
        # Two A-variant copies are deficient whatever the K-variant is, so the alert does not wait on it
        results.append({
            "gene": "BCHE", "diplotype": "A-var(2) / K-var(no call)",
            "phenotype": "Deficient / Prolonged Apnea Risk", "tier": "ACTIONABLE",
            "drugs": "Succinylcholine, mivacurium (anesthesia neuromuscular blockers)",
            "guidance": "Inform anesthesiologist prior to surgery: increased risk of prolonged neuromuscular blockade/apnea. "
                        f"The K-variant marker had no usable call ({(by_rs.get('rs1803274') or {}).get('status') or 'not genotyped'}).",
        })
    elif None in (bk, ba):
        # The copies that were called stay visible: an A-variant matters whatever the K-variant turns out to be
        shown = " / ".join(f"{name}({'no call' if n is None else n})" for name, n in (("A-var", ba), ("K-var", bk)))
        results.append(_no_call_entry("BCHE", "Succinylcholine, mivacurium", by_rs, ("rs1803274", "rs1799807"),
                                      diplotype=f"Indeterminate: {shown}"))
    else:
        if ba >= 2 or (ba >= 1 and bk >= 1):
            results.append({
                "gene": "BCHE", "diplotype": f"A-var({ba}) / K-var({bk})",
                "phenotype": "Deficient / Prolonged Apnea Risk", "tier": "ACTIONABLE",
                "drugs": "Succinylcholine, mivacurium (anesthesia neuromuscular blockers)",
                "guidance": "Inform anesthesiologist prior to surgery: increased risk of prolonged neuromuscular blockade/apnea.",
            })
        elif ba == 1 or bk == 2:
            results.append({
                "gene": "BCHE", "diplotype": f"A-var({ba}) / K-var({bk})",
                "phenotype": "Mildly Reduced Activity", "tier": "MODERATE",
                "drugs": "Succinylcholine, mivacurium",
                "guidance": "Mildly prolonged recovery possible with succinylcholine/mivacurium; mention to anesthesia if relevant.",
            })
        else:
            results.append({
                "gene": "BCHE", "diplotype": f"Normal (K-var={bk}, A-var=0)",
                "phenotype": "Normal Activity", "tier": "NORMAL",
                "drugs": "Succinylcholine, mivacurium",
                "guidance": "Standard anesthesia risk for tested variants.",
            })

    # 11. CYP2D6 — use BAM-based Cyrius call if resolved (PASS), else preserve VCF *4 call + note Cyrius no-call
    cyrius_resolved = (
        cyrius_cyp2d6
        and cyrius_cyp2d6.get("status") == "OK"
        and str(cyrius_cyp2d6.get("genotype") or "").strip().lower() not in ("", "none", "no_call", ".")
        and str(cyrius_cyp2d6.get("filter") or "").strip().upper() == "PASS"
    )
    if cyrius_resolved:
        results.append(
            interpret_cyp2d6_cyrius(
                cyrius_cyp2d6.get("genotype"),
                cyrius_cyp2d6.get("filter"),
            )
        )
    else:
        cyrius_note = ""
        if cyrius_cyp2d6 and cyrius_cyp2d6.get("status") == "OK":
            raw_cn = cyrius_cyp2d6.get("total_cn_raw")
            cn_txt = f", Total_CN_raw={raw_cn}" if raw_cn is not None else ""
            cy_gt = str(cyrius_cyp2d6.get("genotype") or "").strip().lower()
            if cy_gt in ("", "none", "no_call", "."):
                cy_what = "returned no-call"
            else:
                cy_what = f"returned a genotype that failed its filter ({cyrius_cyp2d6.get('filter') or 'no filter value'})"
            cyrius_note = f" (BAM Cyrius {cy_what}{cn_txt}{bam_when_txt}; confirm CNVs/hybrids clinically)"
        d_2d6 = _d("rs3892097")
        if d_2d6 is not None:
            if d_2d6 >= 1:
                dip_2d6 = "*4/*4 (partial)" if d_2d6 == 2 else "*1/*4 (partial)"
                pheno_2d6 = "Poor Metabolizer (at least)" if d_2d6 == 2 else "At least Intermediate Metabolizer"
                results.append({
                    "gene": "CYP2D6", "diplotype": dip_2d6, "phenotype": pheno_2d6,
                    "tier": "ACTIONABLE",
                    "drugs": "Codeine, tramadol, tamoxifen, TCAs (amitriptyline/nortriptyline), SSRIs (paroxetine/fluoxetine), ondansetron",
                    "guidance": f"Carries non-functional *4 allele{cyrius_note or ' (avoid codeine/tramadol if PM; confirm full star-allele/CNV/hybrid status via BAM Cyrius or clinical PGx)'}."
                                + (f" {CYP2D6_PM_METOPROLOL_NOTE}" if d_2d6 == 2 else ""),
                })
            else:
                results.append({
                    "gene": "CYP2D6", "diplotype": "*4 Negative (CNVs/hybrids unassessed)",
                    "phenotype": "Partial — Needs Clinical PGx", "tier": "PARTIAL",
                    "drugs": "Codeine, tramadol, tamoxifen, TCAs, SSRIs, ondansetron",
                    "guidance": f"Negative for *4{cyrius_note or ', but standard VCFs cannot detect *5 whole-gene deletion, duplications (UM), or CYP2D7 hybrids'}.",
                })

        else:
            results.append(_no_call_entry("CYP2D6", "Codeine, tramadol, tamoxifen, TCAs, SSRIs, ondansetron", by_rs,
                                          ("rs3892097",), note=cyrius_note))

    # 12. G6PD (X-linked) and 13. MT-RNR1 (mitochondrial)
    for entry in (_interpret_g6pd(by_rs, (sex or "").strip().upper()), _interpret_mt_rnr1(by_rs)):
        if entry:
            results.append(entry)

    # 14. HLA-A / HLA-B drug hypersensitivity (BAM T1K typing)
    results.extend(interpret_hla_typing(hla))

    # Rows made from the Step 10 BAM results carry that run's date (and the medium-confidence label)
    for r in results:
        if r.get("source") in _BAM_SOURCE_LABELS:
            if bam_date:
                r["bam_run_date"] = bam_date
            if bam_medium_confidence:
                r["bam_confidence"] = "medium"

    results.sort(key=_tier_key)
    return results


_TIER_ORDER = {"ACTIONABLE": 0, "MODERATE": 1, "PARTIAL": 2, "INCOMPLETE": 3, "NORMAL": 4}


def _tier_key(r: dict[str, Any]) -> tuple[int, str]:
    return (_TIER_ORDER.get(r["tier"], 9), str(r["gene"]))


# Card rows made from Step 10 BAM results, by their "source", with the name the card gives that source
_BAM_SOURCE_LABELS: dict[str, str] = {
    "BAM_CYRIUS": "BAM Cyrius",
    "BAM_T1K": "BAM T1K",
    "BAM_TA_REPEAT": "BAM TA-repeat count",
}

# The reason the card gives when the identity QC kept the BAM results out (the wording Steps 11 and 13 use)
BAM_WITHHELD_IDENTITY_QC = "sample identity QC failed"


def _text(value: Any) -> str:
    """A cell as text; a blank, NaN or non-string value (a row read back from the card TSV) is ""."""
    return value.strip() if isinstance(value, str) else ""


def _clean_date(value: Any) -> str | None:
    """The ISO date in value, or None when it is missing or not a date."""
    text = _text(value)[:10]
    try:
        return datetime.date.fromisoformat(text).isoformat()
    except ValueError:
        return None


def bam_run_date_of(bam_payload: dict[str, Any] | None) -> str | None:
    """Date of the BAM run whose results a Step 10 payload (bam_blind_spots.json) holds: bam_run_date, else run_date.

    A payload from before bam_run_date existed was always written by a run that read the BAM, so its run_date is it.
    """
    p = bam_payload or {}
    return _clean_date(p.get("bam_run_date")) or _clean_date(p.get("run_date"))


def _bam_provenance(date: str | None, medium: bool) -> str:
    """'from the <date> BAM run' and/or 'medium confidence', comma-joined; "" when neither applies."""
    parts = ([f"from the {date} BAM run"] if date else []) + (["medium confidence"] if medium else [])
    return ", ".join(parts)


def _diplotype_cell(e: dict[str, Any]) -> str:
    """The row's diplotype, with the BAM run date and confidence where the row names its BAM source."""
    dip = str(e["diplotype"])
    label = _BAM_SOURCE_LABELS.get(_text(e.get("source")))
    extra = _bam_provenance(_clean_date(e.get("bam_run_date")), _text(e.get("bam_confidence")) == "medium")
    if not label or not extra:
        return dip
    tag = f"({label})"
    return f"{dip[:-1]}, {extra})" if dip.endswith(tag) else f"{dip} ({label}, {extra})"


def _with_withheld(entries: list[dict[str, Any]], reason: str | None) -> list[dict[str, Any]]:
    """Name the BAM results the identity QC kept out, so the card tells a withheld call from a missing one.

    Done at render time only: the card TSV, the PharmCAT cross-check and the annual snapshot keep their rows as before.
    """
    why = _text(reason)
    if not why:
        return list(entries)
    notes = {"CYP2D6": ("BAM_CYRIUS", "BAM Cyrius call"), "UGT1A1": ("BAM_TA_REPEAT", "BAM TA-repeat count")}
    out: list[dict[str, Any]] = []
    for e in entries:
        src, what = notes.get(str(e.get("gene")), ("", ""))
        if what and _text(e.get("source")) != src:
            e = {**e, "guidance": f"{e['guidance']} {what} withheld: {why}."}
        out.append(e)
    have = {str(e.get("gene")) for e in out}
    for gene in HLA_PGX_GENES:
        if gene not in have:
            out.append({
                "gene": gene,
                "diplotype": f"withheld: {why}",
                "phenotype": "Indeterminate",
                "tier": "INCOMPLETE",
                "drugs": _hla_gene_drugs(gene),
                "guidance": f"BAM T1K typing withheld: {why}; use clinical HLA typing before prescribing the listed drugs.",
                "source": "BAM_WITHHELD",
            })
    out.sort(key=_tier_key)  # stable: rows already in card order keep it
    return out


def report_header(
    label: str, identity_qc: dict[str, Any] | None, run_date: str | None, versions: dict[str, Any] | None
) -> str:
    """header_block for the card and Step 11: the identity line only when the caller passed identity_qc
    (an empty dict reads "not run"; None, from a caller that did not load it, leaves the line out)."""
    line = identity_line(identity_qc) if identity_qc is not None else None
    return header_block(label, identity_line=line, versions=versions, run_date=run_date or None)


def render_pgx_medication_card(
    sample_label: str,
    ref_meta: dict[str, str],
    pgx_entries: list[dict[str, Any]],
    pharmcat: dict[str, str] | None = None,
    bam_withheld: str | None = None,
    identity_qc: dict[str, Any] | None = None,
    versions: dict[str, Any] | None = None,
    pharmcat_only: dict[str, str] | None = None,
) -> str:
    """Render a concise, clinician-friendly CPIC guideline Pharmacogenomics Medication Card.

    `pharmcat` maps each card gene to its Step 11 cross-check label (lib.pharmcat.card_pharmcat_labels). When given,
    the section 2 table gains a last "PharmCAT" column; a card gene missing from it shows "not called". Without it
    (Steps 7 and 10, or Step 11 with no cross-check) the card is rendered as before.

    Section 1b lists PHARMCAT_ONLY_GENES with `pharmcat_only`, {gene: PharmCAT phenotype} from Step 11
    (lib.pharmcat.pharmcat_only_phenotypes); a gene missing from it, or with an empty phenotype, shows "not called".
    Without it every gene there reads "PharmCAT not run", so Step 7's card and Step 11's re-render with no
    cross-check stay identical.

    `bam_withheld` is the reason the Step 10 BAM results were kept off this card (e.g. BAM_WITHHELD_IDENTITY_QC);
    the card then says "withheld: <reason>" for the CYP2D6 Cyrius call, the UGT1A1 TA-repeat count and HLA-A / HLA-B.
    Rows carrying "bam_run_date" (see interpret_pgx_profile) say "from the <date> BAM run" next to their BAM source.

    Under the title the card carries lib.versions.header_block (run date = the "Generated" date, versions, and the
    identity line from `identity_qc`, Step 3's sample_identity_qc.json as lib.identity.load_identity_qc reads it; pass {}
    when that file is missing). A VCF sex-check MISMATCH puts "IDENTITY CHECK FAILED - " in front of the title.
    `versions` defaults to collect_versions().
    """
    pgx_entries = _with_withheld(pgx_entries, bam_withheld)
    actionable = [e for e in pgx_entries if e["tier"] == "ACTIONABLE"]
    moderate = [e for e in pgx_entries if e["tier"] == "MODERATE"]

    md = [
        f"# {identity_title_prefix(identity_qc)}Personal Pharmacogenomics (PGx) Medication Card — {sample_label.title()}",
        "",
        report_header(sample_label, identity_qc, ref_meta.get("run_date"), versions),
        f"**Generated:** {ref_meta.get('run_date', '')} | **Reference Basis:** CPIC guidelines (GRCh38 30x WGS)",
        "",
        "> **Clinical Notice:** Derived from research-grade 30x WGS VCF/gVCF data. Before changing any prescription or dose, "
        "confirm actionable findings via a CLIA-certified pharmacogenomics test and discuss with your prescribing physician or pharmacist.",
        "",
        "## 1. Key Actionable & Moderate Medication Alerts",
        "",
    ]

    if actionable or moderate:
        for e in actionable + moderate:
            badge = "ACTIONABLE" if e["tier"] == "ACTIONABLE" else "MODERATE"
            md.append(
                f"- **[{badge}] `{e['gene']}` — {e['phenotype']} (`{_diplotype_cell(e)}`):** "
                f"*{e['drugs']}* — {e['guidance']}"
            )
    else:
        # PARTIAL and INCOMPLETE genes are not cleared: name them here, in the section 2 table's order.
        not_fully_called = [e["gene"] for e in pgx_entries if e["tier"] in ("PARTIAL", "INCOMPLETE")]
        summary = "No actionable or moderate CPIC variants were found in the genes that could be fully called."
        if not_fully_called:
            genes = ", ".join(f"`{g}`" for g in not_fully_called)
            summary += f" Not fully called: {genes} (see section 2)."
        md.append(f"_{summary}_")

    md.extend(["", f"## 1b. {PHARMCAT_ONLY_HEADING}", "", "| Gene | PharmCAT phenotype | Note |", "|---|---|---|"])
    for gene in PHARMCAT_ONLY_GENES:
        if pharmcat_only is None:
            pheno = PHARMCAT_ONLY_NOT_RUN
        else:
            pheno = _text(pharmcat_only.get(gene)).replace("|", "/") or PHARMCAT_ONLY_NOT_CALLED
        md.append(f"| **{gene}** | {pheno} | {PHARMCAT_ONLY_NOTES.get(gene, '')} |")

    md.extend([
        "",
        f"## 2. {CARD_GENES_HEADING}",
        "",
        f"_Status: {CARD_STATUS_LEGEND}_",
        "",
        "| Status | Gene | Diplotype / Genotype | Predicted Phenotype | Key Affected Medications | CPIC Guidance Summary |"
        + (" PharmCAT |" if pharmcat is not None else ""),
        "|---|---|---|---|---|---|" + ("---|" if pharmcat is not None else ""),
    ])
    for e in pgx_entries:
        md.append(
            f"| **{e['tier']}** | **{e['gene']}** | `{_diplotype_cell(e)}` | {e['phenotype']} | "
            f"{e['drugs']} | {e['guidance']} |"
            + (f" {pharmcat.get(str(e['gene']), 'not called')} |" if pharmcat is not None else "")
        )

    cyp2d6_bam_resolved = any(
        e.get("gene") == "CYP2D6" and e.get("source") == "BAM_CYRIUS"
        for e in pgx_entries
    )
    cyp2d6_limitation = (
        "- ***CYP2D6* structural alleles (BAM-resolved via Cyrius):** Full star-allele diplotype, whole-gene deletions (`*5`), duplications, and *CYP2D7* hybrids were called directly from the 30x WGS BAM via Illumina `Cyrius` (research-grade; confirm clinically before changing prescriptions)."
        if cyp2d6_bam_resolved
        else "- ***CYP2D6* structural alleles:** Standard VCFs detect `*4` (`rs3892097`) but cannot reliably call whole-gene deletions (`*5`), gene duplications (ultrarapid metabolizers), or *CYP2D7* hybrids. Uploading BAM/CRAM files unlocks `Cyrius`."
    )

    hla_typed = any(e.get("source") == "BAM_T1K" for e in pgx_entries)
    # with the BAM results withheld (e.g. identity QC failed), installing T1K would not help
    hla_next_step = (
        f"BAM results withheld: {bam_withheld}; use clinical HLA testing."
        if bam_withheld
        else "run `scripts/setup_bam_tools.sh` (installs T1K) and Step 10, or use clinical HLA testing."
    )
    hla_limitation = (
        "- ***HLA-A* / *HLA-B* drug hypersensitivity (BAM-typed via T1K):** Two-field HLA alleles were typed from the 30x WGS BAM "
        "(`HLA-B*57:01` abacavir, `HLA-B*58:01` allopurinol, `HLA-B*15:02` and `HLA-A*31:01` carbamazepine). HLA is the most polymorphic "
        "region of the genome; treat these as research-grade and confirm with clinical HLA typing before acting."
        if hla_typed
        else "- ***HLA-A* / *HLA-B* drug hypersensitivity:** Severe hypersensitivity alleles (`HLA-B*57:01` abacavir, `HLA-B*15:02` carbamazepine, "
        f"`HLA-B*58:01` allopurinol, `HLA-A*31:01` carbamazepine) need HLA typing: {hla_next_step}"
    )

    ugt_bam = any(e.get("gene") == "UGT1A1" and e.get("source") == "BAM_TA_REPEAT" for e in pgx_entries)
    ugt_limitation = (
        "- ***UGT1A1\\*28* TA-repeat (BAM read count):** The promoter `(TA)n` repeat was counted from 30x WGS reads that span it "
        "(Step 10, section 8). Only 10-25 read pairs usually span it, so treat the call as research-grade and confirm before "
        "irinotecan. \\*80 (rs887829) and other rare alleles are not assessed."
        if ugt_bam
        else "- ***UGT1A1\\*28* TA-repeat:** Promoter `(TA)7` repeat expansion is not reliably called in standard short-read SNV VCFs; "
        "Step 10 counts it from the BAM when enough reads span it."
    )

    md.extend([
        "",
        "## 3. Known Short-Read Pharmacogenomics Limitations",
        cyp2d6_limitation,
        ugt_limitation,
        hla_limitation,
        "- ***G6PD*:** Only six common deficiency alleles (A- c.202A/c.680T/c.968C, Mediterranean, Canton, Kaiping) are tested; "
        "over 200 rare variants exist. Heterozygous females have variable activity, so a quantitative enzyme activity test is the deciding test.",
        "- ***MT-RNR1*:** Low-level heteroplasmy below the caller's detection limit is not excluded.",
        "- **Rare non-panel alleles:** A `Normal` call confirms reference (`0/0`) at the major CPIC defining loci, not absence of ultra-rare private variants.",
    ])
    return "\n".join(md) + "\n"
