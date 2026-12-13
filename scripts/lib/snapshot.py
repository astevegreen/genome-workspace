"""Annual run snapshots and the "what changed since last run" diff (Step 13).

A snapshot is one JSON file per sample per annual run, in data/snapshots/<label>/<run_date>.json. It records:
  - meta: run date, ClinVar / GenCC release dates, PharmCAT version, git commit, tool and data versions (meta.versions, lib/versions.py), sample identity QC status
  - variants: every carried variant that ClinVar classed P, LP, P/LP, conflicting or VUS at the time, with its
    ClinVar VariationID, class, review status and stars, gene, condition, genotype and call QC
  - lof_rescues: Step 5's unreported ACMG loss-of-function candidates, or null when Step 5 could not assess them
    (Ensembl VEP unavailable); null is "not assessed", never "none"
  - medication_card, hla_associations, pharmcat: the per-gene / per-trait calls of Steps 7, 10 and 11
  - repeats, smn, sv_verification: Step 10's BAM results (repeat sizes, SMN1/SMN2 copy number, coding-exon SV
    checks), read from bam_blind_spots.json; null when Step 10 gave no result or the identity QC failed, and
    absent from snapshots written before they were recorded (both read as "nothing to compare")

The snapshot holds each variant's class as ClinVar gave it that year, so ClinVar can be refreshed in place between
runs. Benign / likely benign variants are not tracked; one that turns P/LP appears as a new finding.
"""

from __future__ import annotations

import datetime
import json
import os
import re
import sys
import tempfile
from pathlib import Path
from typing import Any, Callable

from lib.genomics import parse_revstat_stars

SCHEMA_VERSION = 1
# Schema versions load_snapshot accepts. Version 2 files are read with defaults filled in for missing fields.
READABLE_SCHEMAS = frozenset({1, 2})

# Ordering of ClinVar germline classes, used to tell an upgrade (toward pathogenic) from a downgrade
CLASS_RANK: dict[str, float] = {
    "Benign": 0,
    "Benign/Likely benign": 0.5,
    "Likely benign": 1,
    "VUS": 2,
    "Conflicting": 2,
    "Likely pathogenic": 3,
    "Pathogenic/Likely pathogenic": 3.5,
    "Pathogenic": 4,
}
TRACKED_CLASSES = frozenset({"VUS", "Conflicting", "Likely pathogenic", "Pathogenic/Likely pathogenic", "Pathogenic"})

SECTION_ORDER = (
    "reclassification",
    "new_finding",
    "dropped_finding",
    "review_status",
    "lof_rescue",
    "medication_card",
    "hla",
    "pharmcat",
    "repeats",
    "smn",
    "sv_verification",
)
# Step 10 (BAM) sections: null on either side means "not assessed / not recorded", so nothing is compared
STEP10_SECTIONS = ("repeats", "smn", "sv_verification")
SECTION_TITLES = {
    "reclassification": "ClinVar reclassifications of carried variants",
    "new_finding": "New findings",
    "dropped_finding": "Dropped findings",
    "review_status": "Review-status changes (same class)",
    "lof_rescue": "Unreported loss-of-function candidates (Step 5)",
    "medication_card": "Medication card",
    "hla": "HLA disease associations",
    "pharmcat": "PharmCAT calls",
    "repeats": "Repeat expansions (Step 10, BAM)",
    "smn": "SMN1/SMN2 copy number (Step 10, BAM)",
    "sv_verification": "Coding-exon SV checks (Step 10, BAM)",
}


def clinvar_class(clnsig: str) -> str:
    """Normalise a ClinVar CLNSIG value to one germline class.

    The part before the first '|' is the germline classification; '|risk_factor' style modifiers are ignored.
    Returns one of CLASS_RANK's keys, or 'Other: <value>' (risk factor, drug response, not provided, ...), or ''.
    """
    raw = (clnsig or "").strip()
    if not raw or raw == ".":
        return ""
    primary = raw.split("|")[0].strip().lower()
    if re.fullmatch(r"vus[-_ ](low|mid|high)", primary):
        return "VUS"  # ClinVar-style VUS sub-tiers compare as VUS; variant_entry keeps the raw sub-tier
    if primary.startswith("conflicting"):
        return "Conflicting"
    tokens = [t.strip(" _") for t in primary.replace(",", "/").split("/") if t.strip(" _")]
    path = any(t.startswith("pathogenic") for t in tokens)
    lpath = any(t.startswith("likely_pathogenic") for t in tokens)
    if path and lpath:
        return "Pathogenic/Likely pathogenic"
    if path:
        return "Pathogenic"
    if lpath:
        return "Likely pathogenic"
    if any(t.startswith("uncertain_significance") for t in tokens):
        return "VUS"
    benign = "benign" in tokens
    lbenign = "likely_benign" in tokens
    if benign and lbenign:
        return "Benign/Likely benign"
    if benign:
        return "Benign"
    if lbenign:
        return "Likely benign"
    return f"Other: {raw.split('|')[0].strip()}"


_VUS_SUBTIER = re.compile(r"(?:Other: )?(VUS[-_ ](?:low|mid|high))", re.IGNORECASE)


def vus_subtier(clnsig_or_class: str) -> str:
    """The raw 'VUS-low' / 'VUS-mid' / 'VUS-high' text in a CLNSIG value or a stored class, or ''."""
    m = _VUS_SUBTIER.fullmatch((clnsig_or_class or "").split("|")[0].strip())
    return m.group(1) if m else ""


def canonical_class(cls: str) -> str:
    """A stored class with VUS sub-tiers (including 'Other: VUS-high' from older snapshots) mapped to 'VUS'."""
    return "VUS" if vus_subtier(cls) else cls


def is_tracked(cls: str) -> bool:
    return cls in TRACKED_CLASSES


def class_direction(old_cls: str, new_cls: str) -> str:
    """'up' (toward pathogenic), 'down', or 'lateral' (same rank, e.g. VUS <-> conflicting, or unranked)."""
    a, b = CLASS_RANK.get(old_cls), CLASS_RANK.get(new_cls)
    if a is None or b is None or a == b:
        return "lateral"
    return "up" if b > a else "down"


def stars_direction(old: int, new: int) -> str:
    """'up' or 'down' by review stars, or 'lateral' when only the review-status text changed."""
    return "lateral" if old == new else "up" if new > old else "down"


def zygosity_from_gt(gt: str) -> str:
    alleles = [a for a in gt.replace("|", "/").split("/") if a not in ("", ".")]
    if not alleles:
        return "no call"
    alts = [a for a in alleles if a != "0"]
    if not alts:
        return "ref"
    if len(alleles) == 1:
        return "hemizygous"
    return "homozygous" if len(alts) == len(alleles) and len(set(alts)) == 1 else "heterozygous"


def variant_entry(
    clnsig: str,
    revstat: str,
    clinvar_id: str,
    geneinfo: str,
    condition: str,
    gt: str,
    filt: str = "",
    dp: str = "",
    gq: str = "",
) -> dict[str, Any]:
    """One tracked variant as stored in a snapshot."""
    revstat_s, stars = parse_revstat_stars(revstat)
    genes = [g.split(":")[0] for g in (geneinfo or "").split("|") if g and g != "."]
    entry = {
        "gene": ",".join(dict.fromkeys(genes)),
        "clinvar_id": clinvar_id if clinvar_id not in ("", ".") else "",
        "class": clinvar_class(clnsig),
        "clnsig": clnsig,
        "review_status": revstat_s.replace("_", " "),
        "stars": stars,
        "condition": (condition or "").replace("_", " ") if condition not in (None, ".") else "",
        "gt": gt,
        "zygosity": zygosity_from_gt(gt),
        "filter": filt,
        "dp": dp,
        "gq": gq,
        "qc_tier": "",
        "artifact_flag": "",
    }
    if subtier := vus_subtier(clnsig):
        entry["vus_subtier"] = subtier
    return entry


def build_snapshot(
    label: str,
    run_date: str,
    meta: dict[str, Any],
    variants: dict[str, dict[str, Any]],
    lof_rescues: list[dict[str, Any]] | None,
    card_rows: list[dict[str, str]],
    hla_rows: list[dict[str, str]],
    pharmcat_rows: list[dict[str, str]],
    step10: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """step10: Step 10's bam_blind_spots.json payload, or None when there is none or it must not be used."""
    return {
        "schema_version": SCHEMA_VERSION,
        "label": label,
        "run_date": run_date,
        "meta": meta,
        "variants": {k: variants[k] for k in sorted(variants)},
        "lof_rescues": None if lof_rescues is None else {
            r["variant_id"]: {"gene": r.get("gene", ""), "consequence": r.get("consequence", r.get("most_severe_consequence", ""))}
            for r in lof_rescues if r.get("variant_id")
        },
        "medication_card": {
            r["gene"]: {"diplotype": r.get("diplotype", ""), "phenotype": r.get("phenotype", ""), "tier": r.get("tier", "")}
            for r in card_rows if r.get("gene")
        },
        "hla_associations": {
            r["trait"]: {"genotype": r.get("genotype", ""), "tier": r.get("tier", ""), "result": r.get("result", "")}
            for r in hla_rows if r.get("trait")
        },
        "pharmcat": {
            r["gene"]: {
                "diplotype": r.get("pharmcat_diplotype", ""),
                "phenotype": r.get("pharmcat_phenotype", ""),
                "status": r.get("status", ""),
            }
            for r in pharmcat_rows if r.get("gene")
        },
        **step10_sections(step10),
    }


def _sv_verdict(verdict: Any) -> str:
    """An SV verdict in today's wording: CONFIRMED_* from a Step 10 run before D-8d reads DEPTH_SUPPORTS_*."""
    v = str(verdict or "")
    return "DEPTH_SUPPORTS_" + v.removeprefix("CONFIRMED_") if v.startswith("CONFIRMED_") else v


def _str(value: Any) -> str:
    return "" if value is None else str(value)


def step10_sections(payload: dict[str, Any] | None) -> dict[str, dict[str, dict[str, str]] | None]:
    """The repeats, smn and sv_verification snapshot sections from a bam_blind_spots.json payload.

    Each is None when that part has no result (no payload, or the caller did not finish with status OK), so
    "not assessed" never reads as "nothing found".
    """
    p = payload if isinstance(payload, dict) else {}
    eh, smn, svs = p.get("expansion_hunter"), p.get("smn"), p.get("sv_verification")
    repeats = None
    if isinstance(eh, dict) and eh.get("status") == "OK" and isinstance(eh.get("loci"), list):
        repeats = {
            str(r["locus"]): {
                "genotype": _str(r.get("genotype")),
                "classification": _str(r.get("classification")),
                "alleles_expanded": _str(r.get("alleles_expanded")),
                "borderline": _str(r.get("borderline")),
            }
            for r in eh["loci"] if isinstance(r, dict) and r.get("locus")
        }
    smn_sec = None
    if isinstance(smn, dict) and smn.get("status") == "OK":
        smn_sec = {"SMN1/SMN2": {
            "smn1_cn": _str(smn.get("smn1_cn")),
            "smn2_cn": _str(smn.get("smn2_cn")),
            # The verdict word only (e.g. SMA_CARRIER); the rest of the text repeats the copy numbers
            "call": _str(smn.get("interpretation")).split(" ", 1)[0],
        }}
    sv_sec = None
    if isinstance(svs, list):
        sv_sec = {
            f"{r.get('chrom', '')}:{r.get('start', '')}-{r.get('end', '')} {r.get('svtype', '')}": {
                "genes": _str(r.get("cds_genes")),
                "gt_or_cn": _str(r.get("gt_or_cn")),
                "bam_verdict": _sv_verdict(r.get("bam_verdict")),
            }
            for r in svs if isinstance(r, dict)
        }
    return {"repeats": repeats, "smn": smn_sec, "sv_verification": sv_sec}


def keep_previous_copy(path: Path) -> Path | None:
    """Copy an existing snapshot aside before it is replaced; return the copy's path, or None if there is none.

    The first copy is <date>.json.prev, later ones <date>.json.prev.2, .prev.3, ...: no earlier copy is ever
    overwritten or deleted. None of these names end in .json, so they are never compared against.
    """
    path = Path(path)
    if not path.exists():
        return None
    data = path.read_bytes()
    n = 1
    while True:
        dest = path.with_name(path.name + (".prev" if n == 1 else f".prev.{n}"))
        try:
            with open(dest, "xb") as fh:  # exclusive create: never replaces an earlier copy
                fh.write(data)
            return dest
        except FileExistsError:
            n += 1


def write_snapshot(path: Path, snap: dict[str, Any]) -> None:
    """Write via a temp file in the same directory and os.replace, so a crash never leaves a torn snapshot."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(dir=path.parent, prefix=f".{path.name}.", suffix=".tmp")
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(json.dumps(snap, indent=1, sort_keys=True) + "\n")
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp_name, path)
    except BaseException:
        try:
            os.unlink(tmp_name)
        except OSError:
            pass
        raise


_VARIANT_DEFAULTS: dict[str, Any] = {
    "gene": "", "clinvar_id": "", "class": "", "clnsig": "", "review_status": "", "stars": 0, "condition": "",
    "gt": "", "zygosity": "", "filter": "", "dp": "", "gq": "", "qc_tier": "", "artifact_flag": "",
}


def _fill_defaults(snap: dict[str, Any]) -> dict[str, Any]:
    """Fill fields a snapshot of another readable schema may lack, and map VUS sub-tiers to VUS."""
    for key, default in (("label", ""), ("run_date", ""), ("meta", {}), ("variants", {}), ("lof_rescues", {}),
                         ("medication_card", {}), ("hla_associations", {}), ("pharmcat", {})):
        if key == "lof_rescues" and key in snap and snap[key] is None:
            continue  # null means Step 5 could not assess the scan; {} would read as "no candidates"
        if not isinstance(snap.get(key), type(default)):
            snap[key] = default
    for key in STEP10_SECTIONS:
        # Absent (a snapshot from before they were recorded) or malformed: None, "nothing to compare"
        if not isinstance(snap.get(key), dict):
            snap[key] = None
    for key, v in list(snap["variants"].items()):
        if not isinstance(v, dict):
            del snap["variants"][key]
            continue
        for f, default in _VARIANT_DEFAULTS.items():
            v.setdefault(f, default)
        sub = vus_subtier(v["class"])
        if sub:
            v.setdefault("vus_subtier", sub)
            v["class"] = "VUS"
    return snap


def load_snapshot(path: Path) -> dict[str, Any]:
    snap = json.loads(Path(path).read_text(encoding="utf-8"))
    if not isinstance(snap, dict):
        raise ValueError(f"{path}: not a snapshot (expected a JSON object)")
    version = snap.get("schema_version", SCHEMA_VERSION)
    if version not in READABLE_SCHEMAS:
        raise ValueError(f"{path}: snapshot schema {version} is not supported (this code reads "
                         f"{', '.join(map(str, sorted(READABLE_SCHEMAS)))}); update the pipeline code before running Step 13")
    return _fill_defaults(snap)


def try_load_snapshot(path: Path) -> dict[str, Any] | None:
    """load_snapshot, but an unreadable, truncated or non-snapshot file gives a stderr warning and None.

    A snapshot of an unsupported schema still raises: that file is intact, so skipping it would hide a version problem.
    """
    try:
        return load_snapshot(path)
    except (OSError, UnicodeDecodeError) as exc:
        print(f"WARNING: skipping unreadable snapshot {path}: {exc}", file=sys.stderr)
    except json.JSONDecodeError as exc:
        print(f"WARNING: skipping truncated or corrupt snapshot {path}: {exc}", file=sys.stderr)
    except ValueError as exc:
        if "not a snapshot" not in str(exc):
            raise
        print(f"WARNING: skipping {exc}", file=sys.stderr)
    return None


def snapshot_failed(snap: dict[str, Any] | None) -> bool:
    """True when the run that wrote this snapshot was marked failed (meta.run_failed; absent means OK)."""
    meta = (snap or {}).get("meta")
    return bool(isinstance(meta, dict) and meta.get("run_failed"))


def load_previous_snapshot(snap_dir: Path, run_date: str) -> tuple[Path, dict[str, Any]] | None:
    """The latest readable, non-failed snapshot dated strictly before run_date, with its content."""
    if not snap_dir.is_dir():
        return None
    # Compare parsed dates, not stems: fromisoformat also accepts the basic form (20260105), which sorts wrongly as text.
    cutoff = datetime.date.fromisoformat(run_date)
    earlier: list[tuple[datetime.date, Path]] = []
    for p in snap_dir.glob("*.json"):
        try:
            d = datetime.date.fromisoformat(p.stem)
        except ValueError:
            continue
        if d < cutoff:
            earlier.append((d, p))
    for _, p in sorted(earlier, reverse=True):
        snap = try_load_snapshot(p)
        if snap is None:
            continue
        if snapshot_failed(snap):
            print(f"WARNING: not comparing against {p.name}: that run was marked failed", file=sys.stderr)
            continue
        return p, snap
    return None


def find_previous_snapshot(snap_dir: Path, run_date: str) -> Path | None:
    """Path of the latest earlier snapshot that is readable and not from a failed run (see load_previous_snapshot)."""
    found = load_previous_snapshot(snap_dir, run_date)
    return found[0] if found else None


def _row(section: str, key: str, gene: str, old: str, new: str, note: str = "", direction: str = "") -> dict[str, str]:
    return {"section": section, "key": key, "gene": gene, "old": old, "new": new, "direction": direction, "note": note}


def _stars(n: Any) -> str:
    return f"{n} star" if n == 1 else f"{n} stars"


def _fmt_variant(v: dict[str, Any] | None) -> str:
    if not v:
        return ""
    return f"{canonical_class(v['class'])} ({_stars(v['stars'])})"


def _dict_changes(section: str, old: dict[str, dict], new: dict[str, dict], fields: tuple[str, ...]) -> list[dict[str, str]]:
    rows = []
    for key in sorted(set(old) | set(new)):
        a, b = old.get(key), new.get(key)
        fa = " / ".join(str(a.get(f, "")) for f in fields) if a else ""
        fb = " / ".join(str(b.get(f, "")) for f in fields) if b else ""
        if a is None:
            rows.append(_row(section, key, key, "", fb, "added"))
        elif b is None:
            rows.append(_row(section, key, key, fa, "", "removed"))
        elif fa != fb:
            changed = [f for f in fields if str(a.get(f, "")) != str(b.get(f, ""))]
            rows.append(_row(section, key, key, fa, fb, "changed: " + ", ".join(changed)))
    return rows


_RUN_FAILED_NOTE = ("> **Pipeline run failed:** the latest run for this sample did not finish cleanly, so these results may "
                    "come from an earlier run.")

# Medication-card and PharmCAT genes whose result rests on Step 10's BAM calls
_BAM_GENES = {"HLA-A", "HLA-B", "CYP2D6"}


def _explain_removed(rows: list[dict[str, str]], meta: dict[str, Any]) -> list[dict[str, str]]:
    """Say why a row is missing when this run withheld the BAM results or had no PharmCAT result."""
    identity_failed = meta.get("identity_qc") == "FAIL"
    for r in rows:
        if r["note"] != "removed":
            continue
        if r["section"] == "pharmcat" and meta.get("pharmcat_failed"):
            r["note"] = "not available this run: Step 11 failed"
        elif identity_failed and (r["section"] == "hla" or r["key"] in _BAM_GENES):
            r["note"] = "not available this run: sample identity QC failed"
    return rows


def _subtier_of(v: dict[str, Any] | None) -> str:
    """The VUS sub-tier of a stored variant whose class is VUS, or ''."""
    if not v or canonical_class(v.get("class", "")) != "VUS":
        return ""
    return v.get("vus_subtier") or vus_subtier(v.get("class", "")) or vus_subtier(v.get("clnsig", ""))


def _subtier_note(a: dict[str, Any] | None, b: dict[str, Any] | None) -> str:
    """The VUS sub-tier note of a row: the sub-tier reads as VUS in the comparison, and is shown here."""
    sa, sb = _subtier_of(a), _subtier_of(b)
    if sa and sb and sa != sb:
        return f"VUS sub-tier: {sa} → {sb}"
    if sb:
        return f"VUS sub-tier: {sb}"
    if sa:
        return f"VUS sub-tier last run: {sa}"
    return ""


def _with_note(note: str, extra: str) -> str:
    return f"{note}; {extra}" if note and extra else note or extra


Lookup = Callable[[str], dict[str, Any]]


def diff_snapshots(old: dict[str, Any], new: dict[str, Any], lookup: Lookup | None = None) -> list[dict[str, str]]:
    """All changes from one snapshot to the next, as rows ordered by SECTION_ORDER.

    lookup(variant_key) -> {"class": current ClinVar class or "", "carried": bool} explains a dropped variant:
    still carried with a class below VUS is a downgrade; not carried means the VCF no longer calls it.
    """
    rows: list[dict[str, str]] = []
    ov, nv = old.get("variants", {}), new.get("variants", {})

    for key in sorted(set(ov) | set(nv)):
        a, b = ov.get(key), nv.get(key)
        gene = (b or a or {}).get("gene", "")
        sub_note = _subtier_note(a, b)
        if a and b:
            ca, cb = canonical_class(a["class"]), canonical_class(b["class"])
            sa, sb = _subtier_of(a), _subtier_of(b)
            if ca != cb:
                rows.append(_row("reclassification", key, gene, _fmt_variant(a), _fmt_variant(b),
                                 _with_note(b.get("condition", ""), sub_note), class_direction(ca, cb)))
            elif (a.get("stars") != b.get("stars") or a.get("review_status") != b.get("review_status")
                  or (sa and sb and sa != sb)):
                # A VUS sub-tier change alone is listed here, with the class unchanged, never as a reclassification.
                # A sub-tier on one side only (ClinVar releases before sub-tiers) is not a change.
                rows.append(_row("review_status", key, gene, f"{a.get('review_status', '')} ({_stars(a.get('stars'))})",
                                 f"{b.get('review_status', '')} ({_stars(b.get('stars'))})",
                                 _with_note(canonical_class(b["class"]), sub_note),
                                 stars_direction(a.get("stars") or 0, b.get("stars") or 0)))
        elif b:
            rows.append(_row("new_finding", key, gene, "", _fmt_variant(b), _with_note(
                "Not tracked last run (then benign or likely benign, absent from ClinVar, or not called)."
                + (f" {b['condition']}" if b.get("condition") else ""), sub_note)))
        else:
            info = lookup(key) if lookup else None
            if info and info.get("carried") and info.get("class"):
                cls = info["class"]
                rows.append(_row("reclassification", key, gene, _fmt_variant(a), f"{cls} (now untracked)",
                                 _with_note(a.get("condition", ""), sub_note),
                                 class_direction(canonical_class(a["class"]), canonical_class(cls))))
            elif info and info.get("carried"):
                rows.append(_row("dropped_finding", key, gene, _fmt_variant(a), "",
                                 _with_note("Still carried, but no longer in ClinVar.", sub_note)))
            elif info is not None:
                rows.append(_row("dropped_finding", key, gene, _fmt_variant(a), "", _with_note(
                    "Not called in this run's VCF: check call quality or what changed in the pipeline.", sub_note)))
            else:
                rows.append(_row("dropped_finding", key, gene, _fmt_variant(a), "",
                                 _with_note("Not in this snapshot.", sub_note)))

    # A null side was not assessed (VEP unavailable), so nothing in this section counts as added or removed
    ol, nl = old.get("lof_rescues", {}), new.get("lof_rescues", {})
    for key in sorted(set(ol) ^ set(nl)) if ol is not None and nl is not None else ():
        v = nl.get(key) or ol.get(key)
        rows.append(_row("lof_rescue", key, v.get("gene", ""), "" if key in nl else "present",
                         "present" if key in nl else "", "new candidate" if key in nl else "no longer a candidate"))

    rows += _dict_changes("medication_card", old.get("medication_card", {}), new.get("medication_card", {}),
                          ("diplotype", "phenotype", "tier"))
    rows += _dict_changes("hla", old.get("hla_associations", {}), new.get("hla_associations", {}),
                          ("genotype", "tier"))
    rows += _dict_changes("pharmcat", old.get("pharmcat", {}), new.get("pharmcat", {}),
                          ("diplotype", "phenotype"))
    step10_fields = {"repeats": ("genotype", "classification"), "smn": ("smn1_cn", "smn2_cn", "call"),
                     "sv_verification": ("gt_or_cn", "bam_verdict")}
    for section in STEP10_SECTIONS:
        o, n = old.get(section), new.get(section)
        if isinstance(o, dict) and isinstance(n, dict):
            srows = _dict_changes(section, o, n, step10_fields[section])
            if section == "sv_verification":
                for r in srows:
                    r["gene"] = (n.get(r["key"]) or o.get(r["key"]) or {}).get("genes", "")
            rows += srows
    _explain_removed(rows, new.get("meta", {}))

    dir_order = {"up": 0, "lateral": 1, "down": 2, "": 3}
    rows.sort(key=lambda r: (SECTION_ORDER.index(r["section"]), dir_order.get(r["direction"], 3), r["gene"], r["key"]))
    return rows


def _md_cell(s: Any) -> str:
    return str(s).replace("|", "\\|").replace("\n", " ") or "—"


def render_changes_report(label: str, old: dict[str, Any] | None, new: dict[str, Any], rows: list[dict[str, str]]) -> str:
    """Markdown 'what changed since the last run' report for one sample."""
    title = label.capitalize()
    nm = new.get("meta", {})
    md = [f"# What Changed Since the Last Annual Run — {title}", ""]
    if old is None:
        md += [
            f"**This run:** {new['run_date']} (ClinVar {nm.get('clinvar_date', '?')})",
            "",
            *([_RUN_FAILED_NOTE, ""] if nm.get("run_failed") else []),
            "This is the first snapshot for this sample, so there is nothing to compare yet. Next year's run will list "
            f"ClinVar reclassifications of the {len(new.get('variants', {}))} tracked variants (P/LP, conflicting and "
            "VUS), new or dropped findings, medication-card, HLA and PharmCAT changes, and changes in the Step 10 "
            "repeat, SMN and SV results.",
            "",
        ]
        return "\n".join(md)

    om = old.get("meta", {})
    md += [
        "| | Last run | This run |",
        "|---|---|---|",
        f"| Run date | {old['run_date']} | {new['run_date']} |",
        f"| ClinVar release | {om.get('clinvar_date', '?')} | {nm.get('clinvar_date', '?')} |",
        f"| GenCC download | {om.get('gencc_date', '?')} | {nm.get('gencc_date', '?')} |",
        f"| PharmCAT | {om.get('pharmcat_version') or '—'} | {nm.get('pharmcat_version') or '—'} |",
        f"| Pipeline commit | {om.get('git_commit') or '—'} | {nm.get('git_commit') or '—'} |",
        f"| Tracked variants (P/LP, conflicting, VUS) | {len(old.get('variants', {}))} | {len(new.get('variants', {}))} |",
        "",
    ]
    if nm.get("run_failed"):
        md += [_RUN_FAILED_NOTE, ""]
    if om.get("clinvar_date") and om.get("clinvar_date") == nm.get("clinvar_date"):
        md += ["> ClinVar was not refreshed between these runs, so no reclassifications are expected. "
               "Run `bash scripts/run_annual_checkup.sh --refresh-refs` for the annual comparison.", ""]

    counts = {s: sum(1 for r in rows if r["section"] == s) for s in SECTION_ORDER}
    up = sum(1 for r in rows if r["section"] == "reclassification" and r["direction"] == "up")
    md += [
        f"**Summary:** {counts['reclassification']} reclassification(s) ({up} toward pathogenic), "
        f"{counts['new_finding']} new and {counts['dropped_finding']} dropped finding(s), "
        f"{counts['medication_card']} medication-card, {counts['hla']} HLA, {counts['pharmcat']} PharmCAT and "
        f"{sum(counts[s] for s in STEP10_SECTIONS)} Step 10 (repeat, SMN, SV) change(s).",
        "",
        "> Reclassifications toward pathogenic are listed first. A new P/LP finding or an upgrade is worth raising "
        "with a genetic counselor or physician; confirm any finding in a CLIA-certified laboratory before acting on it.",
        "",
    ]
    for section in SECTION_ORDER:
        srows = [r for r in rows if r["section"] == section]
        md.append(f"## {SECTION_TITLES[section]}")
        md.append("")
        if section == "lof_rescue" and new.get("lof_rescues", {}) is None:
            md += ["Unreported loss-of-function scan not assessed in this run (VEP unavailable).", ""]
            continue
        if section == "lof_rescue" and old.get("lof_rescues", {}) is None:
            md += ["Unreported loss-of-function scan not assessed in the last run (VEP unavailable), so there is "
                   "nothing to compare.", ""]
            continue
        if section in STEP10_SECTIONS and new.get(section) is None:
            md += [("Not available this run: sample identity QC failed." if nm.get("identity_qc") == "FAIL"
                    else "Not assessed in this run (no Step 10 result)."), ""]
            continue
        if section in STEP10_SECTIONS and old.get(section) is None:
            md += ["Not recorded in the last run's snapshot (not assessed then, or the snapshot predates these "
                   "results), so there is nothing to compare.", ""]
            continue
        if not srows:
            md += ["No changes.", ""]
            continue
        if section == "sv_verification":
            md += ["| Genes | SV | Last run | This run | Change |", "|---|---|---|---|---|"]
            md += [f"| {_md_cell(r['gene'])} | `{r['key']}` | {_md_cell(r['old'])} | {_md_cell(r['new'])} | "
                   f"{_md_cell(r['note'])} |" for r in srows]
        elif section in ("medication_card", "hla", "pharmcat", "repeats", "smn"):
            md += ["| Gene / trait | Last run | This run | Change |", "|---|---|---|---|"]
            md += [f"| {_md_cell(r['key'])} | {_md_cell(r['old'])} | {_md_cell(r['new'])} | {_md_cell(r['note'])} |"
                   for r in srows]
        else:
            md += ["| Gene | Variant | Last run | This run | Direction | Note |", "|---|---|---|---|---|---|"]
            md += [f"| {_md_cell(r['gene'])} | `{r['key']}` | {_md_cell(r['old'])} | {_md_cell(r['new'])} | "
                   f"{_md_cell(r['direction'])} | {_md_cell(r['note'])} |" for r in srows]
        md.append("")
    return "\n".join(md)
