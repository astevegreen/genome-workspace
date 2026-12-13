"""Low-confidence marker calls read as no call, never as a confirmed genotype (W-07).

Step 7's APOE diplotype and Step 8's plain-summary sections 3A (APOE), 3B (PGx; the medication card's phenotype since F-04) and 3C (clinical and trait
markers). Sample labels are generic (sampleA = male partner, sampleB = female partner); every genotype,
depth and status below is synthetic, and the annotation service is faked.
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

from lib.constants import TARGETED_MARKERS  # noqa: E402


def _load_script_module(filename: str, mod_name: str):
    spec = importlib.util.spec_from_file_location(mod_name, SCRIPT_DIR / filename)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


step7 = _load_script_module("07_deep_analysis.py", "step7_w07_under_test")
step8 = _load_script_module("08_couple_carrier_screen.py", "step8_w07_under_test")

LOW_QUALITY = "no call (low quality)"
LOW_DEPTH = "no call (low depth)"

_HEADER = [
    "##fileformat=VCFv4.2",
    '##FILTER=<ID=PASS,Description="All filters passed">',
    '##FILTER=<ID=LowQual,Description="Low quality">',
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
    '##INFO=<ID=MinDP,Number=1,Type=Integer,Description="Min DP">',
    '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
    '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">',
]


def _write_vcf(path: Path, body: list[str], contigs: dict[str, int]) -> Path:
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


def _marker(rsid: str) -> tuple:
    return next(m for m in TARGETED_MARKERS if m[2] == rsid)


# ---------------------------------------------------------------------------
# The cell rule (Step 8) and the APOE input rule (Step 7) agree
# ---------------------------------------------------------------------------

@pytest.mark.parametrize(("status", "call", "dp", "want"), [
    ("VARIANT_LOW_CONFIDENCE", "0/1", 12, LOW_QUALITY),
    ("VARIANT_LOW_CONFIDENCE", "1/1", 40, LOW_QUALITY),
    ("REF_LOW_DP", "0/0 (REF)", 6, LOW_DEPTH),
    ("REF_LOW_DP", "0/0 (REF)", float("nan"), LOW_DEPTH),  # blank depth read back from the TSV
    ("REF_LOW_DP", "0/0 (REF)", None, LOW_DEPTH),
    ("REF_LOW_DP", "0/0 (REF)", 30, LOW_QUALITY),  # deep enough, but the reference block failed a filter
    ("REF_LOW_DP", "0/0 (REF)", 30.0, LOW_QUALITY),
    ("VARIANT_PRESENT", "0/1", 30, "0/1"),
    ("REF_CONFIRMED", "0/0 (REF)", 30, "0/0 (REF)"),
    ("NOT_COVERED", "./.", float("nan"), "./."),
    ("DIFFERENT_ALT", "./.", None, "./."),
    (None, "0/0 (REF)", 30, "0/0 (REF)"),  # an older couple TSV without a status column
    (float("nan"), "0/1", 30, "0/1"),
])
def test_marker_cell(status: Any, call: str, dp: Any, want: str) -> None:
    assert step8._marker_cell(status, call, dp) == want
    if isinstance(status, str) and not (isinstance(dp, float) and dp != dp):
        assert step7._apoe_marker_text(status, call, dp) == want


# ---------------------------------------------------------------------------
# Step 7: the APOE diplotype from the VCFs
# ---------------------------------------------------------------------------

def _apoe_from(tmp_path: Path, var_429: str | None, ref_429: str | None, ref_741: str) -> str:
    """APOE diplotype from Step 7. var_429 is a call at rs429358 (FILTER, GT:DP:GQ:AD); ref_429 / ref_741 are
    reference blocks (FILTER, depth)."""
    _, _, _, c429, p429, r429, a429, _ = _marker("rs429358")
    _, _, _, c741, p741, r741, _, _ = _marker("rs7412")
    contigs = {c429: 60_000_000}
    norm_body = ["19\t100\t.\tA\tG\t99\tPASS\t.\tGT:DP:GQ:AD\t0/1:30:99:15,15"]
    if var_429:
        flt, fmt = var_429.split(" ")
        norm_body.append(f"{c429}\t{p429}\t.\t{r429}\t{a429}\t50\t{flt}\t.\tGT:DP:GQ:AD\t{fmt}")
    gvcf_body = []
    for (pos, ref), block in (((p429, r429), ref_429), ((p741, r741), ref_741)):
        if block:
            flt, depth = block.split(" ")
            gvcf_body.append(f"{c429}\t{pos}\t.\t{ref}\t.\t.\t{flt}\tEND={pos};MinDP={depth}\tGT:DP\t0/0:{depth}")
    tag = f"{abs(hash((var_429, ref_429, ref_741)))}"
    norm = _write_vcf(tmp_path / f"n{tag}.vcf.gz", norm_body, contigs)
    gvcf = _write_vcf(tmp_path / f"g{tag}.vcf.gz", gvcf_body, contigs)
    return step7.run_targeted_marker_genotyping(gvcf, norm)[1]


def test_step7_low_quality_apoe_variant_is_no_call(tmp_path: Path) -> None:
    # The same het call reads as e3/e4 when it passes the caller's filters, and as no call when it does not
    assert _apoe_from(tmp_path, "PASS 0/1:30:99:15,15", None, "PASS 30") == "ε3/ε4"
    low = _apoe_from(tmp_path, "LowQual 0/1:30:99:15,15", None, "PASS 30")
    assert low == f"Unresolved (rs429358={LOW_QUALITY}, rs7412=0/0 (REF))"
    assert "ε4" not in low


def test_step7_low_depth_and_filtered_apoe_reference_name_the_reason(tmp_path: Path) -> None:
    assert _apoe_from(tmp_path, None, "PASS 30", "PASS 30").startswith("ε3/ε3")
    assert _apoe_from(tmp_path, None, "PASS 5", "PASS 30") == f"Unresolved (rs429358={LOW_DEPTH}, rs7412=0/0 (REF))"
    assert _apoe_from(tmp_path, None, "LowQual 30", "PASS 30") == (
        f"Unresolved (rs429358={LOW_QUALITY}, rs7412=0/0 (REF))"
    )


# ---------------------------------------------------------------------------
# Step 8: synthetic marker TSVs through main(), then the re-render from JSON
# ---------------------------------------------------------------------------

# rsid -> (category, gene, sampleA (status, call, depth), sampleB (status, call, depth))
_MARKER_ROWS: dict[str, tuple[str, str, tuple[str, str, Any], tuple[str, str, Any]]] = {
    "rs429358": ("clinical", "APOE", ("VARIANT_LOW_CONFIDENCE", "0/1", 12), ("REF_CONFIRMED", "0/0 (REF)", 30)),
    "rs7412": ("clinical", "APOE", ("REF_CONFIRMED", "0/0 (REF)", 30), ("REF_CONFIRMED", "0/0 (REF)", 30)),
    "rs4244285": ("pgx", "CYP2C19", ("REF_LOW_DP", "0/0 (REF)", 6), ("REF_CONFIRMED", "0/0 (REF)", 30)),
    "rs4149056": ("pgx", "SLCO1B1", ("REF_CONFIRMED", "0/0 (REF)", 30), ("REF_CONFIRMED", "0/0 (REF)", 30)),
    "rs1065852": ("pgx", "CYP2D6", ("VARIANT_LOW_CONFIDENCE", "0/1", 25), ("VARIANT_PRESENT", "0/1", 30)),
    "rs113993960": ("clinical", "CFTR", ("REF_LOW_DP", "0/0 (REF)", 4), ("REF_LOW_DP", "0/0 (REF)", 30)),
    "rs1800562": ("clinical", "HFE", ("VARIANT_LOW_CONFIDENCE", "0/1", 18), ("VARIANT_PRESENT", "0/1", 30)),
    "rs6025": ("clinical", "F5", ("NOT_COVERED", "./.", None), ("REF_CONFIRMED", "0/0 (REF)", 30)),
}

# Medication card rows per partner (sampleA, sampleB), as Step 7 would write them for the markers above
_CARD_ROWS = [
    [{"gene": "CYP2C19", "phenotype": "Indeterminate", "drugs": "drugs-2c19"},
     {"gene": "CYP2D6", "phenotype": "Indeterminate", "drugs": "drugs-2d6"}],
    [{"gene": "CYP2C19", "phenotype": "Normal Metabolizer", "drugs": "drugs-2c19"},
     {"gene": "CYP2D6", "phenotype": "Intermediate Metabolizer", "drugs": "drugs-2d6"}],
]

_X_CALLS = ["X\t10000000\t.\tA\tG\t99\tPASS\t.\tGT:DP:GQ:AD\t0/1:30:99:15,15",
            "X\t20000000\t.\tA\tG\t99\tPASS\t.\tGT:DP:GQ:AD\t1/1:30:99:0,30"]
_CONTIGS = {"1": 10_000_000, "X": 160_000_000, "Y": 60_000_000}


class FakeApi:
    """Stands in for CachedAnnotationClient: no network."""

    def query_ensembl_vep_batch(self, inputs):
        return {}

    def query_gnomad_variant(self, variant_id: str) -> dict[str, Any]:
        return {"gnomad_af": None, "gnomad_status": "absent"}

    def save(self) -> None:
        pass


def _setup(root: Path) -> None:
    ref = root / "data" / "reference"
    ref.mkdir(parents=True)
    with gzip.open(ref / "gencode.v46.cds.nochr.bed.gz", "wt", encoding="utf-8") as f:
        f.write("1\t1000\t1100\tGENEAR\n")
    for i, lbl in enumerate(("sampleA", "sampleB")):
        proc = root / "data" / "processed" / lbl
        _write_vcf(proc / "snp_indel.variants.norm.vcf.gz", _X_CALLS, _CONTIGS)
        _write_vcf(proc / "snp_indel.genome.vcf.gz", ["1\t1001\t.\tA\t.\t.\tPASS\tEND=1100;MinDP=30\tGT:DP\t0/0:30"],
                   _CONTIGS)
        rep = root / "results" / "reports" / lbl
        rep.mkdir(parents=True)
        pd.DataFrame([]).to_csv(rep / "cnv_sv_exonic_clinical.tsv", sep="\t", index=False)
        table = []
        for rs, (cat, gene, *per) in _MARKER_ROWS.items():
            status, call, depth = per[i]
            table.append({"category": cat, "gene": gene, "rsid": rs, "locus": "1:1 A>G",
                          "description": f"{gene.lower()}-note", "gt": call, "dp": depth, "status": status})
        pd.DataFrame(table).to_csv(rep / "targeted_markers.tsv", sep="\t", index=False)
        # Section 3B reads the medication card (F-04); Step 7 calls a gene with a no-call marker Indeterminate
        pd.DataFrame(_CARD_ROWS[i]).to_csv(rep / "pgx_medication_card.tsv", sep="\t", index=False)
        (rep / "carrier_screen_enriched.json").write_text(json.dumps({"buckets": {}}), encoding="utf-8")


def _run(monkeypatch: pytest.MonkeyPatch, root: Path, *extra: str) -> str:
    monkeypatch.setattr(step8, "REPO_ROOT", root)
    monkeypatch.setattr(step8, "REFERENCE_DIR", root / "data" / "reference")
    monkeypatch.setattr(step8, "CachedAnnotationClient", lambda *a, **k: FakeApi())
    monkeypatch.setattr(sys, "argv", ["08", "--male", "sampleA", "--female", "sampleB", *extra])
    step8.main()
    return (root / "results/reports/couple/plain_language_summary.md").read_text(encoding="utf-8")


def _row(md: str, gene: str) -> str:
    (row,) = [ln for ln in md.splitlines() if ln.startswith("|") and f"**{gene}**" in ln]
    return row


def _check_summary(md: str) -> None:
    # 3A: a low-quality rs429358 het is no call, not e3/e4
    assert f"- **sampleA:** `Unresolved (rs429358={LOW_QUALITY}, rs7412=0/0 (REF))`" in md
    assert "- **sampleB:** `ε3/ε3" in md
    assert "ε3/ε4" not in md
    assert f"- _{step8._step7.APOE_CONTEXT}_" in md
    # 3B: the card's phenotype (F-04), so a no-call marker reads as the card's Indeterminate, never as a genotype
    assert _row(md, "CYP2C19") == "| **CYP2C19** | Indeterminate | Normal Metabolizer | drugs-2c19 |"
    assert _row(md, "CYP2D6") == "| **CYP2D6** | Indeterminate | Intermediate Metabolizer | drugs-2d6 |"
    # 3C: no-calls name their reason; other calls keep their genotype text
    assert _row(md, "CFTR") == f"| Clinical | **CFTR** | rs113993960 | `{LOW_DEPTH}` | `{LOW_QUALITY}` | cftr-note |"
    assert _row(md, "HFE") == f"| Clinical | **HFE** | rs1800562 | `{LOW_QUALITY}` | `0/1` | hfe-note |"
    assert _row(md, "F5") == "| Clinical | **F5** | rs6025 | `./.` | `0/0 (REF)` | f5-note |"


def test_step8_plain_summary_marker_cells(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    _setup(tmp_path)
    _check_summary(_run(monkeypatch, tmp_path, "--include-apoe"))
    # The re-render reads couple_targeted_markers.tsv back (status and depth columns included)
    _check_summary(_run(monkeypatch, tmp_path, "--from-existing-json", "--include-apoe"))
