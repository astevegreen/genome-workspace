"""HLA disease associations from BAM-based T1K typing: celiac (HLA-DQ2/DQ8) and HLA-B27.

Also home of the shared T1K allele helpers (normalizing, slots, labels) that the medication card reuses.

These are not diagnoses. Both are most useful as a negative: absent celiac HLA makes celiac
disease very unlikely, and absent HLA-B27 lowers the odds of ankylosing spondylitis. Carrying
either is common and usually means nothing on its own.
"""

from __future__ import annotations

import re
from typing import Any

Slots = list[tuple[list[str], float | None]]

# T1K allele quality below this is flagged as low-confidence (T1K itself only drops quality <= 0).
HLA_LOW_QUALITY = 5.0
DROPPED_NOTE = "second allele below T1K's quality floor"
NULL_NOTE = "null allele called, not counted"

# Celiac heterodimers: (name, DQA1 allele prefix, DQB1 allele prefix). DQA1 and DQB1 sit next to each
# other but short reads cannot phase them; a heterodimer formed in trans confers the same risk, so
# presence of both chains counts either way. DQ2.5 here is the classic DQA1*05 with DQB1*02:01 pairing
# (the DR3 haplotype) and keeps its plain name.
CELIAC_HETERODIMERS: tuple[tuple[str, str, str], ...] = (
    ("DQ2.5", "HLA-DQA1*05:", "HLA-DQB1*02:01"),
    ("DQ2.2", "HLA-DQA1*02:01", "HLA-DQB1*02:02"),
    ("DQ8", "HLA-DQA1*03:", "HLA-DQB1*03:02"),
)
# DQA1*05 with any other DQB1*02 (e.g. DQA1*05 from DR5 and DQB1*02:02 from DR7) also forms DQ2.5, but the
# two chains are then likely on different chromosomes, so the call says so (D-12).
DQ25_TRANS = "DQ2.5 (possibly in trans: the two chains on different chromosomes form the same molecule)"
# Half-DQ2: one chain alone still occurs in a small share of people with celiac disease.
CELIAC_HALF_CHAINS: tuple[tuple[str, str], ...] = (
    ("DQB1*02 (DQ2 beta chain)", "HLA-DQB1*02:"),
    ("DQA1*05 (DQ2.5 alpha chain)", "HLA-DQA1*05:"),
)
# A risk allele that T1K lists only among its secondary alleles (genotype.tsv column 9), not in its two calls (D-13).
SECONDARY_ONLY = "possible (T1K secondary call; confirm clinically)"
# B*27 subtypes with little or no ankylosing spondylitis association.
B27_LOW_ASSOCIATION = ("HLA-B*27:06", "HLA-B*27:09")
_TIER_RANK = {"ABSENT": 0, "PARTIAL": 1, "PRESENT": 2}


def normalize_hla_allele(allele: str | None) -> str | None:
    """Normalize a typed HLA allele (e.g. 'B*57:01:01', 'HLA-B*57:01') to two-field 'HLA-B*57:01'.

    A null (non-expressed) allele keeps its N suffix ('HLA-A*24:09N') so it never matches a risk
    allele; the other expression suffixes (L, S, Q...) mark expressed proteins and are stripped.
    """
    a = (allele or "").strip()
    if not a or a == "." or "*" not in a:
        return None
    gene, _, fields = a.partition("*")
    gene = gene if gene.startswith("HLA-") else f"HLA-{gene}"
    parts = [p for p in re.split(r"[:]", fields) if p]
    if len(parts) < 2:
        return None
    # The expression suffix ends the full allele name, whatever its field count
    second = re.sub(r"[A-Z]+$", "", parts[1])
    if not second:
        return None  # e.g. 'A*02:N': no protein field left to match on
    return f"{gene}*{parts[0]}:{second}" + ("N" if a.endswith("N") else "")


def is_null_allele(allele: str) -> bool:
    """True for a normalized null allele (N suffix): T1K called it, but no protein is made."""
    return allele.endswith("N")


def hla_slots(hla: dict[str, Any], gene: str) -> Slots:
    """Return one (candidates, quality) pair per called T1K allele of a gene.

    A slot holds one normalized two-field allele, or several when T1K could not separate
    tied candidates. Quality is None for results saved before qualities were recorded.
    """
    genotypes: dict[str, list[str]] = hla.get("genotypes") or {}
    gene_q = (hla.get("qualities") or {}).get(gene) or []
    slots: Slots = []
    for i, raw in enumerate(genotypes.get(gene) or []):  # a gene saved as null has no calls
        cands: list[str] = []
        for c in str(raw).split(","):
            n = normalize_hla_allele(c)
            if n and n not in cands:
                cands.append(n)
        if cands:
            slots.append((cands, gene_q[i] if i < len(gene_q) else None))
    return slots


def hla_secondary(hla: dict[str, Any], gene: str) -> set[str]:
    """Expressed two-field alleles that T1K lists only as secondary alleles of a gene (genotype.tsv column 9).

    Alleles also in the gene's called slots, and null alleles, are left out. Results saved before Step 10
    recorded secondary alleles have none.
    """
    called = {a for cands, _ in hla_slots(hla, gene) for a in cands}
    found: set[str] = set()
    for raw in (hla.get("secondary") or {}).get(gene) or []:
        for c in str(raw).split(","):
            n = normalize_hla_allele(c)
            if n and n not in called and not is_null_allele(n):
                found.add(n)
    return found


def hla_dropped(hla: dict[str, Any], gene: str) -> bool:
    """True when T1K kept one allele of a gene and dropped its partner (quality <= 0).

    The kept allele then says nothing about the second copy: it must not read as homozygous.
    Results saved before Step 10 recorded dropped alleles read as before.
    """
    return bool((hla.get("dropped") or {}).get(gene)) and len(hla_slots(hla, gene)) == 1


def diploid_slots(slots: Slots, dropped: bool = False) -> Slots:
    """Both copies of a gene: one distinct T1K allele is homozygous, unless its partner was dropped."""
    return slots * 2 if len(slots) == 1 and not dropped else slots


def slot_label(cands: list[str], q: float | None) -> str:
    """One allele as shown in reports: ties listed, low quality marked '?', a null allele marked not counted."""
    text = cands[0].removeprefix("HLA-")
    if len(cands) > 1:
        text += " (tie: " + ", ".join(c.removeprefix("HLA-") for c in cands[1:]) + ")"
    if q is not None and q < HLA_LOW_QUALITY:
        text += "?"
    if all(is_null_allele(c) for c in cands):
        text += f" ({NULL_NOTE})"
    return text


def gene_display(slots: Slots, dropped: bool = False) -> str:
    """A gene's two alleles, e.g. 'B*57:01/B*44:02', or 'B*57:01/? (...)' when the second was dropped."""
    if dropped:
        return slot_label(*slots[0]) + f"/? ({DROPPED_NOTE})"
    return "/".join(slot_label(c, q) for c, q in diploid_slots(slots))


def low_quality_alleles(slots: Slots) -> list[str]:
    """Sorted labels of the alleles called below HLA_LOW_QUALITY."""
    return sorted({c[0].removeprefix("HLA-") for c, q in slots if q is not None and q < HLA_LOW_QUALITY})


def _alleles(slots: Slots, include_ties: bool) -> set[str]:
    """Expressed alleles in the slots; tied candidates count only when include_ties is set. Null alleles never count."""
    return {a for cands, _ in slots if include_ties or len(cands) == 1 for a in cands if not is_null_allele(a)}


def _has(alleles: set[str], prefix: str, wild: frozenset[str] = frozenset()) -> bool:
    """True when an allele starts with prefix, or the prefix's gene has an unknown (dropped) allele in wild."""
    return prefix.partition("*")[0] in wild or any(a.startswith(prefix) for a in alleles)


def _display(gene_slots: dict[str, Slots], dropped: frozenset[str] = frozenset()) -> str:
    return "; ".join(gene_display(slots, g in dropped) for g, slots in gene_slots.items())


def _low_quality(gene_slots: dict[str, Slots]) -> list[str]:
    return sorted({a for slots in gene_slots.values() for a in low_quality_alleles(slots)})


def _low_note(low_q: list[str], test: str) -> str:
    if not low_q:
        return ""
    return f" Low-confidence call for {', '.join(low_q)} (T1K quality < {HLA_LOW_QUALITY:g}): confirm with clinical {test} before relying on this."


def _celiac_molecules(alleles: set[str], wild: frozenset[str] = frozenset()) -> tuple[list[str], list[str]]:
    full = [name for name, a, b in CELIAC_HETERODIMERS if _has(alleles, a, wild) and _has(alleles, b, wild)]
    if "DQ2.5" not in full and _has(alleles, "HLA-DQA1*05:", wild) and _has(alleles, "HLA-DQB1*02:", wild):
        full.insert(0, DQ25_TRANS)
    half = [] if full else [name for name, prefix in CELIAC_HALF_CHAINS if _has(alleles, prefix, wild)]
    return full, half


def _celiac_tier(full: list[str], half: list[str]) -> str:
    return "PRESENT" if full else "PARTIAL" if half else "ABSENT"


def interpret_celiac_hla(hla: dict[str, Any]) -> dict[str, Any]:
    gene_slots = {g: hla_slots(hla, g) for g in ("HLA-DQA1", "HLA-DQB1")}
    dropped = frozenset(g for g in gene_slots if hla_dropped(hla, g))
    entry: dict[str, Any] = {"trait": "Celiac disease (HLA-DQ2 / DQ8)", "genes": "HLA-DQA1, HLA-DQB1", "source": "BAM_T1K"}
    if not all(gene_slots.values()):
        missing = ", ".join(g for g, s in gene_slots.items() if not s)
        return {
            **entry,
            "genotype": _display({g: s for g, s in gene_slots.items() if s}, dropped) or "No confident call",
            "tier": "INCOMPLETE",
            "result": "Indeterminate",
            "meaning": f"T1K could not type {missing} confidently, so celiac HLA risk cannot be judged from this genome.",
            "next_step": "If celiac disease is ever in question, ask for clinical HLA-DQ2/DQ8 typing.",
        }
    low_note = _low_note(_low_quality(gene_slots), "HLA-DQ typing")
    full_c, half_c = _celiac_molecules(_alleles([s for v in gene_slots.values() for s in v], include_ties=False))
    full_a, half_a = _celiac_molecules(_alleles([s for v in gene_slots.values() for s in v], include_ties=True))
    entry["genotype"] = _display(gene_slots, dropped)
    every = _alleles([s for v in gene_slots.values() for s in v], include_ties=True)
    if dropped and _TIER_RANK[_celiac_tier(*_celiac_molecules(every, dropped))] > _TIER_RANK[_celiac_tier(*_celiac_molecules(every))]:
        # The unknown second allele could still raise the result, so the call cannot stand
        return {
            **entry,
            "tier": "INCOMPLETE",
            "result": "Indeterminate",
            "meaning": f"T1K could not type the second {' and '.join(sorted(dropped))} allele confidently, so celiac HLA risk cannot be judged from this genome.",
            "next_step": "If celiac disease is ever in question, ask for clinical HLA-DQ2/DQ8 typing.",
        }
    if full_c or full_a:
        # A risk molecule that is only possible because of a tie must not read as absent.
        # One DQ2.5 label at most: a confirmed DQ2.5 (classic or in trans) is not repeated as a tied one
        dq25 = ("DQ2.5", DQ25_TRANS)
        labels = full_c + [
            f"possible {m} (tied call)"
            for m in full_a
            if m not in full_c and not (m in dq25 and any(c in dq25 for c in full_c))
        ]
        dqb1 = diploid_slots(gene_slots["HLA-DQB1"], "HLA-DQB1" in dropped)
        dqb1_02_copies = sum(
            1 for cands, _ in dqb1 if len(cands) == 1 and cands[0].startswith("HLA-DQB1*02:") and not is_null_allele(cands[0])
        )
        dose_note = (
            " Two copies of DQB1*02 (the DQ2 beta chain) is the highest-risk HLA pattern, several times the risk of one copy,"
            " though most people with it still never develop celiac disease."
            if dqb1_02_copies == 2
            else ""
        )
        return {
            **entry,
            "tier": "PRESENT",
            "result": "Carries " + ", ".join(labels) + (" (two DQB1*02 copies)" if dqb1_02_copies == 2 else ""),
            "meaning": (
                "About 95% of people with celiac disease carry DQ2 or DQ8, but so do roughly a third of people in "
                "European-ancestry populations, and only a few percent of carriers ever develop it. On its own this is not a diagnosis."
                + dose_note
                + low_note
            ),
            "next_step": "Only relevant alongside symptoms: celiac blood tests (tTG-IgA with total IgA) must be done while still eating gluten.",
        }
    if half_c or half_a:
        labels = half_c + [f"possible {m} (tied call)" for m in half_a if m not in half_c]
        return {
            **entry,
            "tier": "PARTIAL",
            "result": "Half of DQ2 only: " + ", ".join(labels),
            "meaning": (
                "No full DQ2 or DQ8 molecule. A small share of people with celiac disease carry only half of DQ2, "
                "so celiac disease is unlikely but not ruled out." + low_note
            ),
            "next_step": "If symptoms suggest celiac disease, the usual blood tests still apply.",
        }
    return {
        **entry,
        "tier": "ABSENT",
        "result": "No DQ2, DQ8 or half-DQ2",
        "meaning": (
            "Celiac disease is very unlikely: almost everyone with it (over 99%) carries DQ2, DQ8 or half of DQ2. "
            "This can rule celiac out without a gluten challenge." + low_note
        ),
        "next_step": "Mention this result if celiac testing is ever suggested.",
    }


def interpret_hla_b27(hla: dict[str, Any]) -> dict[str, Any]:
    gene_slots = {"HLA-B": hla_slots(hla, "HLA-B")}
    dropped = hla_dropped(hla, "HLA-B")
    entry: dict[str, Any] = {"trait": "HLA-B27 (ankylosing spondylitis, uveitis)", "genes": "HLA-B", "source": "BAM_T1K"}
    if not gene_slots["HLA-B"]:
        return {
            **entry,
            "genotype": "No confident call",
            "tier": "INCOMPLETE",
            "result": "Indeterminate",
            "meaning": "T1K could not type HLA-B confidently, so HLA-B27 status is unknown.",
            "next_step": "An HLA-B27 blood test answers this if it is ever needed.",
        }
    low_note = _low_note(_low_quality(gene_slots), "HLA-B27 testing")
    certain = {a for a in _alleles(gene_slots["HLA-B"], include_ties=False) if a.startswith("HLA-B*27:")}
    every = {a for a in _alleles(gene_slots["HLA-B"], include_ties=True) if a.startswith("HLA-B*27:")}
    entry["genotype"] = gene_display(gene_slots["HLA-B"], dropped)
    associated_c = sorted(a for a in certain if a not in B27_LOW_ASSOCIATION)
    associated_a = sorted(a for a in every if a not in B27_LOW_ASSOCIATION)
    if dropped and not (associated_c or associated_a):
        # The unknown second allele could be an associated B27 subtype
        return {
            **entry,
            "tier": "INCOMPLETE",
            "result": "Indeterminate",
            "meaning": "T1K could not type the second HLA-B allele confidently, so HLA-B27 status is unknown.",
            "next_step": "An HLA-B27 blood test answers this if it is ever needed.",
        }
    if associated_c or associated_a:
        labels = [a.removeprefix("HLA-") for a in associated_c] + [
            f"possible {a.removeprefix('HLA-')} (tied call)" for a in associated_a if a not in associated_c
        ]
        return {
            **entry,
            "tier": "PRESENT",
            "result": "HLA-B27 positive: " + ", ".join(labels),
            "meaning": (
                "About 90% of people of European ancestry with ankylosing spondylitis carry HLA-B27, but only around 5% of "
                "carriers develop it (more with an affected relative). B27 is also linked to acute anterior uveitis and reactive arthritis."
                + low_note
            ),
            "next_step": "Worth mentioning if long-lasting inflammatory back pain (worse with rest, better with movement) or a painful red eye ever comes up.",
        }
    if every:
        labels = [a.removeprefix("HLA-") for a in sorted(certain)] + [
            f"possible {a.removeprefix('HLA-')} (tied call)" for a in sorted(every - certain)
        ]
        return {
            **entry,
            "tier": "PARTIAL",
            "result": "HLA-B27 low-association subtype: " + ", ".join(labels),
            "meaning": "B*27:06 and B*27:09 show little or no link to ankylosing spondylitis, unlike other B27 subtypes." + low_note,
            "next_step": "A standard HLA-B27 blood test reads these as positive; mention the subtype if that happens.",
        }
    secondary = sorted(
        a for a in hla_secondary(hla, "HLA-B") if a.startswith("HLA-B*27:") and a not in B27_LOW_ASSOCIATION
    )
    if secondary:
        # No B27 in T1K's two calls, but an associated B27 subtype among its secondary alleles (D-13)
        return {
            **entry,
            "tier": "INCOMPLETE",
            "result": SECONDARY_ONLY,
            "meaning": "T1K's two HLA-B calls carry no HLA-B27 allele; its secondary alleles include "
            + ", ".join(a.removeprefix("HLA-") for a in secondary) + "." + low_note,
            "next_step": "An HLA-B27 blood test answers this if it is ever needed.",
        }
    return {
        **entry,
        "tier": "ABSENT",
        "result": "HLA-B27 negative",
        "meaning": "No HLA-B27 allele. Ankylosing spondylitis is less likely, though it still occurs without B27." + low_note,
        "next_step": "None.",
    }


def interpret_hla_associations(hla: dict[str, Any] | None) -> list[dict[str, Any]]:
    """Celiac (DQ2/DQ8) and HLA-B27 entries from T1K typing; empty when T1K did not run."""
    if not hla or hla.get("status") != "OK":
        return []
    return [interpret_celiac_hla(hla), interpret_hla_b27(hla)]
