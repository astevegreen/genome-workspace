"""Shared clinical variant parsing, interval math, coverage auditing, and artifact flagging."""

from __future__ import annotations

import csv
import datetime
import gzip
import re
from collections import defaultdict
from pathlib import Path
from typing import Any

import pandas as pd
import pysam

from .constants import (
    ACMG_SF_GENES,
    ACMG_SF_VERSION,
    AD_BS1_AF,
    BA1_COMMON_AF,
    CLINVAR_STARS,
    GENCODE_FALLBACK_RELEASE,
    GENCODE_RELEASE,
    gencode_cds_bed_name,
    gencode_gene_bed_name,
)


def parse_revstat_stars(revstat_val: Any) -> tuple[str, int]:
    """Return (revstat_str, star_count) for a ClinVar CLNREVSTAT INFO value."""
    if revstat_val is None:
        return ("", 0)
    if isinstance(revstat_val, (tuple, list)):
        s = ",".join(str(x) for x in revstat_val)
    else:
        s = str(revstat_val)
    return (s, CLINVAR_STARS.get(s, 0))


def parse_info_str(val: Any) -> str:
    """Convert a pysam INFO value (scalar, tuple, list, or None) to string."""
    if val is None:
        return ""
    if isinstance(val, (tuple, list)):
        return ",".join(str(x) for x in val)
    return str(val)


# ClinVar CLNSIG terms Step 4 files as RISK_OR_DRUG and Step 7 tables as risk/protective rows (lower case; matched as
# substrings). The 2024 risk-allele terms Established_risk_allele and Likely_risk_allele are in (D-17);
# Uncertain_risk_allele is left out on purpose, and neither entry is a substring of it.
CLINVAR_RISK_TERMS: tuple[str, ...] = (
    "risk_factor",
    "protective",
    "association",
    "established_risk_allele",
    "likely_risk_allele",
)


def classify_clnsig(clnsig_str: str, clnsigconf_str: str = "") -> str | None:
    """Classify a ClinVar CLNSIG string into 'PLP', 'CONFLICTING_PLP', 'RISK_OR_DRUG', or None."""
    low = clnsig_str.lower()
    if not low or low == ".":
        return None
    if "conflicting" not in low and ("pathogenic" in low or "likely_pathogenic" in low):
        tokens = [t.strip() for t in low.replace("|", "/").replace(",", "/").split("/")]
        if any(t in ("pathogenic", "likely_pathogenic") for t in tokens):
            return "PLP"
    if "conflicting" in low and "pathogenic" in clnsigconf_str.lower():
        return "CONFLICTING_PLP"
    if "drug_response" in low or any(k in low for k in CLINVAR_RISK_TERMS):
        return "RISK_OR_DRUG"
    return None


def extract_genes(geneinfo: str) -> list[str]:
    """Extract unique HGNC gene symbols from ClinVar GENEINFO string."""
    if not geneinfo:
        return []
    genes: list[str] = []
    for item in geneinfo.split("|"):
        sym = item.split(":")[0].strip()
        if sym and sym not in genes:
            genes.append(sym)
    return genes


def resolve_gene_moi(
    genes: list[str],
    gencc_moi: dict[str, dict[str, Any]],
    chrom: str = "",
) -> tuple[str, str, str]:
    """
    Resolve primary gene, Mode of Inheritance (MOI), and GenCC diseases across
    all genes listed in ClinVar GENEINFO. Prefers the first gene with a curated
    GenCC MOI rather than blindly stopping at genes[0].
    """
    primary_gene = genes[0] if genes else ""
    moi = "UNKNOWN"
    gencc_diseases = ""

    for g in genes:
        entry = gencc_moi.get(g)
        if entry and entry.get("moi", "UNKNOWN") != "UNKNOWN":
            primary_gene = g
            moi = entry["moi"]
            # On chrX an X-linked submission in the gene's MOI set wins over AD or AR ones
            if chrom == "X" and "XL" in str(entry.get("mois_raw", "")).split(","):
                moi = "XL"
            gencc_diseases = entry.get("gencc_diseases", "")
            break
    else:
        if primary_gene and primary_gene in gencc_moi:
            gencc_diseases = gencc_moi[primary_gene].get("gencc_diseases", "")

    if chrom == "MT" and moi == "UNKNOWN":
        moi = "MT"
    elif chrom == "X" and moi == "UNKNOWN":
        moi = "XL"

    return primary_gene, moi, gencc_diseases


def read_sample_sex(samples_tsv: Path, sample_label: str) -> str:
    """Look up sample sex ('M'/'F', or '' if unknown) from a config/samples.tsv registry."""
    if not samples_tsv.exists():
        return ""
    with open(samples_tsv, encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row.get("label") == sample_label:
                return (row.get("sex") or "").strip().upper()
    return ""


def normalize_gt_unphased(gt_str: str) -> str:
    """Normalize a genotype's separator and allele order ('1|0' and '1/0' -> '0/1') for diplotype lookup."""
    s = (gt_str or "").strip().replace("|", "/")
    parts = s.split("/")
    if len(parts) == 2 and all(p.isdigit() for p in parts):
        return "/".join(sorted(parts, key=int))
    return s


def derive_apoe_diplotype(gt_429: str, gt_741: str) -> str:
    """Derive APOE diplotype from rs429358 and rs7412 genotypes (phased or unphased)."""
    g429 = normalize_gt_unphased(gt_429)
    g741 = normalize_gt_unphased(gt_741)
    if g429 == "0/0":
        g429 = "0/0 (REF)"
    if g741 == "0/0":
        g741 = "0/0 (REF)"
    apoe_map = {
        ("0/0 (REF)", "0/0 (REF)"): "ε3/ε3 (most common / neutral reference)",
        ("0/0 (REF)", "0/1"): "ε2/ε3",
        ("0/0 (REF)", "1/1"): "ε2/ε2",
        ("0/1", "0/0 (REF)"): "ε3/ε4",
        ("1/1", "0/0 (REF)"): "ε4/ε4",
        ("0/1", "0/1"): "ε2/ε4 (unphased; rarely ε1/ε3)",
    }
    return apoe_map.get((g429, g741), f"Unresolved (rs429358={gt_429}, rs7412={gt_741})")


def is_strong_conflicting(row: dict[str, Any]) -> bool:
    """Return True if a Conflicting_PLP variant has meaningful P/LP submitter support.

    ClinVar's GRCh38 VCF writes CLNSIGCONF as ``Pathogenic_(2)|Uncertain_significance_(1)`` (checked against the
    2026-11-22 release); the underscore before the count is optional here so ``Pathogenic(2)`` also counts.
    The low-penetrance terms ``Pathogenic,_low_penetrance_(N)`` and ``Likely_pathogenic,_low_penetrance_(N)`` count
    as P/LP submitters, as ``classify_clnsig`` already treats them in CLNSIG (decision D-18).
    """
    conf = str(row.get("clnsigconf") or "")
    p_cnt = sum(
        int(m) for m in re.findall(r"(?:Pathogenic|Likely_pathogenic)(?:,_low_penetrance)?_?\((\d+)\)", conf)
    )
    b_cnt = sum(int(m) for m in re.findall(r"(?:Benign|Likely_benign)_?\((\d+)\)", conf))
    return p_cnt >= 2 and p_cnt >= b_cnt


def assess_artifact_or_common(row: dict[str, Any]) -> tuple[str, str]:
    """
    Apply automated ACMG BA1/BS1 & low-evidence checks to flag likely sequencing
    artifacts, common benign polymorphisms, blood-group traits, or 0-star legacy hits.

    Returns (flag, reason) where flag is 'OK' or 'LIKELY_ARTIFACT_OR_COMMON'.
    """
    af = row.get("gnomad_af")
    stars = int(row.get("clinvar_stars") or 0)
    moi = str(row.get("moi") or "UNKNOWN")
    clndn = str(row.get("clndn") or "").lower()
    reasons: list[str] = []

    if "blood group" in clndn or "blood_group" in clndn:
        reasons.append("Benign blood-group trait")

    if af is not None:
        if af >= BA1_COMMON_AF:
            reasons.append(f"BA1 common AF ({af:.2%} >= {BA1_COMMON_AF:.0%}; likely artifact or benign polymorphism)")
        elif moi == "AD" and af >= AD_BS1_AF:
            reasons.append(f"BS1 high AF for AD ({af:.2%} >= {AD_BS1_AF:.0%})")
        elif stars == 0 and af >= 0.005:
            reasons.append(f"0-star ClinVar entry with elevated AF ({af:.2%})")

    if stars == 0 and any(k in clndn for k in ("carcinoma", "melanoma", "leukemia", "lymphoma", "glioma")) and moi == "UNKNOWN":
        reasons.append("0-star legacy somatic tumor entry without curated germline MOI")

    if reasons:
        return ("LIKELY_ARTIFACT_OR_COMMON", "; ".join(reasons))
    return ("OK", "")


# GenCC classifications, split by weight. The MOI comes from the qualifying tier; the weaker tier counts only for a
# gene with no qualifying MOI (S0308-1: one Limited or Supportive row used to outweigh several Definitive ones).
GENCC_QUALIFYING_CLASSIFICATIONS = frozenset({"Definitive", "Strong", "Moderate"})
GENCC_FALLBACK_CLASSIFICATIONS = frozenset({"Supportive", "Limited"})
GENCC_REQUIRED_COLUMNS = ("gene_symbol", "classification_title", "moi_title")


def _gencc_moi_code(moi_title: str) -> str | None:
    moi_low = moi_title.lower()
    if "autosomal recessive" in moi_low:
        return "AR"
    if "autosomal dominant" in moi_low:
        return "AD"
    if "x-linked" in moi_low:
        return "XL"
    if "mitochondrial" in moi_low:
        return "MT"
    if "semidominant" in moi_low:
        return "AD/AR"
    if "y-linked" in moi_low:
        return "YL"
    return None


def gencc_file_problem(gencc_path: Path) -> str | None:
    """Return why `gencc_path` is not a usable GenCC submissions TSV (missing, an HTML page, wrong header), or None."""
    if not gencc_path.exists():
        return f"{gencc_path.name} not found"
    with open(gencc_path, encoding="utf-8", errors="replace") as fh:
        first = fh.readline().lstrip("\ufeff").strip()
    if not first:
        return f"{gencc_path.name} is empty"
    if first.startswith("<") or "<html" in first.lower():
        return f"{gencc_path.name} looks like an HTML page, not the GenCC TSV"
    columns = {c.strip().strip('"') for c in first.split("\t")}
    missing = [c for c in GENCC_REQUIRED_COLUMNS if c not in columns]
    if missing:
        return f"{gencc_path.name} header lacks column(s) {', '.join(missing)}"
    return None


def load_gencc_moi(gencc_path: Path) -> dict[str, dict[str, Any]]:
    """Aggregate GenCC curated Mode of Inheritance per gene symbol.

    The MOI set comes from Definitive, Strong and Moderate submissions; Limited and Supportive ones count only for a
    gene with no MOI from those. `mois_raw` holds the set used, so `resolve_gene_moi` can apply the chrX rule.
    """
    if not gencc_path.exists():
        return {}
    # Blank cells read as NaN, and str(NaN) is "nan": without fillna a row lacking a gene symbol
    # became a gene called "nan"
    df = pd.read_csv(gencc_path, sep="\t", dtype=str, low_memory=False).fillna("")
    valid_strengths = GENCC_QUALIFYING_CLASSIFICATIONS | GENCC_FALLBACK_CLASSIFICATIONS
    gene_info: dict[str, dict[str, set[str]]] = defaultdict(
        lambda: {"mois_qualifying": set(), "mois_fallback": set(), "diseases": set()}
    )
    for _, row in df.iterrows():
        gene = str(row.get("gene_symbol", "")).strip()
        cls = str(row.get("classification_title", "")).strip()
        moi = str(row.get("moi_title", "")).strip()
        dis = str(row.get("disease_title", "")).strip()
        if not gene or cls not in valid_strengths:
            continue
        info = gene_info[gene]  # a gene whose MOIs are all unknown is still listed, as UNKNOWN
        if dis:
            info["diseases"].add(dis)
        code = _gencc_moi_code(moi)
        if code is not None:
            tier = "mois_qualifying" if cls in GENCC_QUALIFYING_CLASSIFICATIONS else "mois_fallback"
            info[tier].add(code)

    summary: dict[str, dict[str, Any]] = {}
    for g, d in gene_info.items():
        mois = sorted(d["mois_qualifying"] or d["mois_fallback"])
        if "AD/AR" in mois or ("AD" in mois and "AR" in mois):
            moi_cat = "AD/AR"
        elif "AD" in mois:
            moi_cat = "AD"
        elif "AR" in mois:
            moi_cat = "AR"
        elif "XL" in mois:
            moi_cat = "XL"
        elif "MT" in mois:
            moi_cat = "MT"
        elif "YL" in mois:
            moi_cat = "YL"
        else:
            moi_cat = "UNKNOWN"
        summary[g] = {
            "moi": moi_cat,
            "mois_raw": ",".join(mois) if mois else "UNKNOWN",
            "gencc_diseases": "; ".join(sorted(d["diseases"])[:5]),
        }
    return summary


def merge_intervals(intervals: list[tuple[int, int]]) -> list[tuple[int, int]]:
    """Merge overlapping or adjacent half-open [start, end) intervals."""
    if not intervals:
        return []
    s = sorted(intervals)
    merged = [s[0]]
    for start, end in s[1:]:
        p_start, p_end = merged[-1]
        if start <= p_end:
            merged[-1] = (p_start, max(p_end, end))
        else:
            merged.append((start, end))
    return merged


def reciprocal_overlap(a_start: int, a_end: int, b_start: int, b_end: int) -> float:
    """Return min(ov/len_a, ov/len_b) for two half-open intervals."""
    ov = max(0, min(a_end, b_end) - max(a_start, b_start))
    if ov == 0:
        return 0.0
    len_a = max(1, a_end - a_start)
    len_b = max(1, b_end - b_start)
    return min(ov / len_a, ov / len_b)


# Reference folders whose GENCODE fallback note was already printed, so a step prints it once
_GENCODE_FALLBACK_NOTED: set[Path] = set()
# Reference folders whose missing gene-bounds BED note was already printed
_GENCODE_GENE_BED_NOTED: set[Path] = set()


def resolve_gencode_cds(reference_dir: Path, *, quiet: bool = False) -> tuple[Path, str]:
    """Return (CDS BED path, release label such as "v50") for the GENCODE CDS BED the steps should read.

    The current release (GENCODE_RELEASE) is used when its BED exists. When it does not, but the previous release's
    (GENCODE_FALLBACK_RELEASE) does, that one is used and one console note says so: setup_references.sh builds the
    new BED only at a `--refresh`. With neither BED present, the current release's path is returned.
    """
    current = reference_dir / gencode_cds_bed_name(GENCODE_RELEASE)
    fallback = reference_dir / gencode_cds_bed_name(GENCODE_FALLBACK_RELEASE)
    if not current.exists() and fallback.exists():
        if not quiet and reference_dir not in _GENCODE_FALLBACK_NOTED:
            _GENCODE_FALLBACK_NOTED.add(reference_dir)
            print(
                f"[GENCODE] Note: the GENCODE v{GENCODE_RELEASE} CDS BED is not built yet, so this run uses "
                f"GENCODE v{GENCODE_FALLBACK_RELEASE}; `bash scripts/setup_references.sh --refresh` builds "
                f"v{GENCODE_RELEASE}."
            )
        return fallback, f"v{GENCODE_FALLBACK_RELEASE}"
    return current, f"v{GENCODE_RELEASE}"


def resolve_gencode_gene_bounds(reference_dir: Path, *, quiet: bool = False) -> tuple[Path, str]:
    """Return (BED path, "gene" or "CDS") for Step 4's CNV/SV gene bounds.

    The gene-bounds BED (whole GENCODE `gene` features, so UTRs count) of the same release as resolve_gencode_cds is
    used when it exists. Otherwise the CDS BED is returned, so an SV that touches only a UTR is still missed, and one
    console note says that `setup_references.sh --refresh` builds the gene-bounds BED.
    """
    cds_bed, release = resolve_gencode_cds(reference_dir, quiet=quiet)
    gene_bed = reference_dir / gencode_gene_bed_name(release.removeprefix("v"))
    if gene_bed.exists():
        return gene_bed, "gene"
    if not quiet and reference_dir not in _GENCODE_GENE_BED_NOTED:
        _GENCODE_GENE_BED_NOTED.add(reference_dir)
        print(
            f"[GENCODE] Note: the GENCODE {release} gene-bounds BED is not built yet, so CNV/SV overlap uses CDS "
            "bounds and misses an SV that touches only a UTR; `bash scripts/setup_references.sh --refresh` builds it."
        )
    return cds_bed, "CDS"


def load_gencode_cds(
    cds_bed_gz: Path,
) -> tuple[dict[str, list[tuple[int, int, str]]], dict[str, tuple[str, list[tuple[int, int]]]]]:
    """Load CDS intervals by chrom (for SV/CNV overlap) and merged per gene (for coverage audit)."""
    by_chrom: dict[str, list[tuple[int, int, str]]] = defaultdict(list)
    by_gene_raw: dict[str, tuple[str, list[tuple[int, int]]]] = {}

    with gzip.open(cds_bed_gz, "rt", encoding="utf-8") as f:
        for line in f:
            if line.startswith(("#", "track", "browser")):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 4:
                continue
            chrom, start_s, end_s, gene = parts[0], int(parts[1]), int(parts[2]), parts[3]
            by_chrom[chrom].append((start_s, end_s, gene))
            if gene not in by_gene_raw:
                by_gene_raw[gene] = (chrom, [])
            # A gene on two chromosomes (X/Y pseudoautosomal copies) keeps its first chromosome;
            # the other copy's coordinates must not be merged into it
            if by_gene_raw[gene][0] == chrom:
                by_gene_raw[gene][1].append((start_s, end_s))

    by_gene_merged = {
        g: (chrom, merge_intervals(ivs)) for g, (chrom, ivs) in by_gene_raw.items()
    }
    return by_chrom, by_gene_merged


def record_is_pass(rec: pysam.VariantRecord) -> bool:
    """Return True if VCF record FILTER is PASS or empty ('.')."""
    return len(rec.filter) == 0 or "PASS" in rec.filter


def record_effective_min_dp(rec: pysam.VariantRecord, sample: Any) -> int:
    """
    Extract conservative minimum depth for a gVCF block or variant record.
    Prefers MinDP (INFO) / MIN_DP (FORMAT) when present on reference blocks,
    falling back to sample DP or INFO DP.
    """
    # pysam raises ValueError ("Invalid header") for a key the header does not define, so a gVCF
    # without e.g. an INFO MinDP line used to crash here; check the header first
    info_keys = rec.header.info
    fmt_keys = rec.header.formats
    min_dp = rec.info.get("MinDP") if "MinDP" in info_keys else None
    if min_dp is None and "MIN_DP" in fmt_keys:
        min_dp = sample.get("MIN_DP")
    dp = sample.get("DP") if "DP" in fmt_keys else None
    if dp is None and "DP" in info_keys:
        dp = rec.info.get("DP")
    if min_dp is not None and dp is not None:
        return int(min(min_dp, dp))
    if min_dp is not None:
        return int(min_dp)
    if dp is not None:
        return int(dp)
    return 0


class ContigNotInFileError(ValueError):
    """The contig is not in a VCF/gVCF header, so the file cannot be queried for it.

    pysam raises a bare ValueError ("invalid contig") from fetch() in that case; this subclass lets a
    caller report the gene as not checked instead of stopping. A contig that is in the header but has no
    records is not an error: fetch() then yields nothing (0x coverage)."""

    def __init__(self, chrom: str) -> None:
        super().__init__(f"contig {chrom!r} is not in the file's header")
        self.chrom = chrom


def require_contig(vf: pysam.VariantFile, chrom: str) -> None:
    """Raise ContigNotInFileError unless `chrom` is a contig in the open file's header."""
    if chrom not in vf.header.contigs:
        raise ContigNotInFileError(chrom)


def compute_gene_gvcf_coverage(
    gvcf: pysam.VariantFile,
    chrom: str,
    exons: list[tuple[int, int]],
    min_pass_dp: int = 10,
) -> dict[str, Any]:
    """
    Compute per-gene CDS coverage from an open gVCF:
      - pct_ge_10x: % of CDS bases covered by FILTER==PASS records with effective MinDP >= 10
      - pct_ge_1x:  % of CDS bases with any coverage (DP >= 1, regardless of FILTER)
      - pct_0x_nocall: % of CDS bases with 0x / no gVCF record
    Raises ContigNotInFileError when `chrom` is not in the gVCF header.
    """
    if exons:
        require_contig(gvcf, chrom)
    total_bp = sum(e - s for s, e in exons)
    bp_ge10_pass = 0
    bp_ge1 = 0

    for ex_s, ex_e in exons:
        ivs_10_pass: list[tuple[int, int]] = []
        ivs_1: list[tuple[int, int]] = []
        for rec in gvcf.fetch(chrom, ex_s, ex_e):
            r_start = rec.pos - 1
            r_end = rec.stop or rec.info.get("END") or rec.pos
            ov_s = max(ex_s, r_start)
            ov_e = min(ex_e, r_end)
            if ov_e <= ov_s:
                continue
            sample = next(iter(rec.samples.values()))
            eff_dp = record_effective_min_dp(rec, sample)
            if eff_dp >= 1:
                ivs_1.append((ov_s, ov_e))
            if eff_dp >= min_pass_dp and record_is_pass(rec):
                ivs_10_pass.append((ov_s, ov_e))
        bp_ge1 += sum(e - s for s, e in merge_intervals(ivs_1))
        bp_ge10_pass += sum(e - s for s, e in merge_intervals(ivs_10_pass))

    pct10 = round(100.0 * bp_ge10_pass / total_bp, 2) if total_bp else 0.0
    pct1 = round(100.0 * bp_ge1 / total_bp, 2) if total_bp else 0.0
    return {
        "cds_bp": total_bp,
        "pct_ge_10x": pct10,
        "pct_ge_1x": pct1,
        "pct_0x_nocall": round(max(0.0, 100.0 - pct1), 2),
    }


def get_reference_metadata(reference_dir: Path) -> dict[str, str]:
    """Read reference provenance (ClinVar fileDate, GenCC mtime, GENCODE release in use, ACMG SF version, run date)."""
    meta = {
        "run_date": datetime.date.today().isoformat(),
        "clinvar_date": "unknown",
        "gencc_date": "unknown",
        "gencode_release": resolve_gencode_cds(reference_dir, quiet=True)[1],
        "acmg_sf_version": f"{ACMG_SF_VERSION} ({len(ACMG_SF_GENES)} genes)",
    }
    clinvar_vcf = reference_dir / "clinvar_GRCh38.norm.vcf.gz"
    if not clinvar_vcf.exists():
        clinvar_vcf = reference_dir / "clinvar_GRCh38.vcf.gz"
    if clinvar_vcf.exists():
        try:
            with pysam.VariantFile(str(clinvar_vcf)) as vf:
                for rec in vf.header.records:
                    if rec.key == "fileDate":
                        meta["clinvar_date"] = str(rec.value)
                        break
        except Exception:
            pass
        if meta["clinvar_date"] == "unknown":
            ts = clinvar_vcf.stat().st_mtime
            meta["clinvar_date"] = datetime.date.fromtimestamp(ts).isoformat()

    gencc_tsv = reference_dir / "gencc_submissions.tsv"
    if gencc_tsv.exists():
        ts = gencc_tsv.stat().st_mtime
        meta["gencc_date"] = datetime.date.fromtimestamp(ts).isoformat()

    return meta
