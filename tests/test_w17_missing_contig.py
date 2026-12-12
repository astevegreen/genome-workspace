"""Step 8 partner check: a carrier gene on a contig missing from the partner's VCF or gVCF header gets a
"Not checked" row instead of stopping the step (W-17).

Sample labels are generic (sampleA = male partner, sampleB = female partner); every genotype, position
and gene below is synthetic, and the annotation service is faked.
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

from lib.genomics import ContigNotInFileError, compute_gene_gvcf_coverage  # noqa: E402


def _load_script_module(filename: str, mod_name: str):
    spec = importlib.util.spec_from_file_location(mod_name, SCRIPT_DIR / filename)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


step8 = _load_script_module("08_couple_carrier_screen.py", "step8_w17_under_test")

ROW_TEXT = "Not checked (contig not in Sampleb's file)"

_HEADER = [
    "##fileformat=VCFv4.2",
    '##FILTER=<ID=PASS,Description="All filters passed">',
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
    '##INFO=<ID=MinDP,Number=1,Type=Integer,Description="Min DP">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
]
_ALL = {"1": 10_000_000, "X": 160_000_000, "Y": 60_000_000}
_NO_1 = {"X": 160_000_000, "Y": 60_000_000}
_X_CALLS = ["X\t10000000\t.\tA\tG\t99\tPASS\t.\tGT\t0/1", "X\t20000000\t.\tA\tG\t99\tPASS\t.\tGT\t1/1"]
_BLOCK_1 = ["1\t1001\t.\tA\t.\t.\tPASS\tEND=1100;MinDP=30\tGT:DP\t0/0:30"]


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


def _hit(vid: str, gene: str, chrom: str) -> dict[str, Any]:
    return {
        "variant_id": vid, "gene": gene, "chrom": chrom, "rsid": ".", "moi": "AR",
        "clnsig": "Pathogenic", "clnsigconf": "", "clinvar_stars": 2, "artifact_flag": "OK",
        "artifact_reason": "", "gt": "0/1", "qc_tier": "HIGH", "dp": 30, "gq": 99, "ab": 0.5,
        "mq": 60, "gnomad_af": None, "gnomad_status": "absent", "clndn": "synthetic_condition",
        "acmg_sf": False,
    }


def _write_markers(path: Path) -> None:
    pd.DataFrame([
        {"category": "clinical", "gene": "APOE", "rsid": r, "locus": "19:1 T>C", "description": "apoe",
         "gt": "0/0 (REF)", "dp": 30, "status": "x"}
        for r in ("rs429358", "rs7412")
    ]).to_csv(path, sep="\t", index=False)


class FakeApi:
    """Stands in for CachedAnnotationClient: no network; records queries and save()."""

    def __init__(self) -> None:
        self.saved = False
        self.queries = 0

    def query_ensembl_vep_batch(self, inputs):
        self.queries += 1
        return {}

    def query_gnomad_variant(self, variant_id: str) -> dict[str, Any]:
        self.queries += 1
        return {"gnomad_af": None, "gnomad_status": "absent"}

    def save(self) -> None:
        self.saved = True


def _setup(root: Path, missing_from: str) -> None:
    """sampleA carries a synthetic AR variant in GENEAR on contig 1; sampleB's `missing_from` file
    ("gvcf" or "vcf") has no contig 1 in its header."""
    ref = root / "data" / "reference"
    ref.mkdir(parents=True)
    with gzip.open(ref / "gencode.v46.cds.nochr.bed.gz", "wt", encoding="utf-8") as f:
        f.write("1\t1000\t1100\tGENEAR\n")
    for lbl in ("sampleA", "sampleB"):
        proc = root / "data" / "processed" / lbl
        drop = lbl == "sampleB"
        _write_vcf(proc / "snp_indel.variants.norm.vcf.gz", _X_CALLS,
                   _NO_1 if drop and missing_from == "vcf" else _ALL)
        if drop and missing_from == "gvcf":
            _write_vcf(proc / "snp_indel.genome.vcf.gz", [], _NO_1)
        else:
            _write_vcf(proc / "snp_indel.genome.vcf.gz", _BLOCK_1, _ALL)
        rep = root / "results" / "reports" / lbl
        rep.mkdir(parents=True)
        pd.DataFrame([]).to_csv(rep / "cnv_sv_exonic_clinical.tsv", sep="\t", index=False)
        _write_markers(rep / "targeted_markers.tsv")
    (root / "results/reports/sampleA/carrier_screen_enriched.json").write_text(json.dumps({"buckets": {
        "carrier_ar_xl": [_hit("1-1050-A-G", "GENEAR", "1")],
    }}), encoding="utf-8")
    (root / "results/reports/sampleB/carrier_screen_enriched.json").write_text(
        json.dumps({"buckets": {}}), encoding="utf-8")


def _run(monkeypatch: pytest.MonkeyPatch, root: Path, api: Any, *extra: str) -> None:
    monkeypatch.setattr(step8, "REPO_ROOT", root)
    monkeypatch.setattr(step8, "REFERENCE_DIR", root / "data" / "reference")
    monkeypatch.setattr(step8, "CachedAnnotationClient", lambda *a, **k: api)
    monkeypatch.setattr(sys, "argv", ["08", "--male", "sampleA", "--female", "sampleB", *extra])
    step8.main()


def _gene_rows(md: str) -> list[str]:
    return [ln for ln in md.splitlines() if ln.startswith("|") and "**GENEAR**" in ln]


# ---------------------------------------------------------------------------
# lib/genomics.py: the fetch guard
# ---------------------------------------------------------------------------

def test_coverage_on_a_contig_missing_from_the_header_raises_the_specific_error(tmp_path: Path) -> None:
    gvcf = _write_vcf(tmp_path / "g.vcf.gz", ["X\t101\t.\tA\t.\t.\tPASS\tEND=150;MinDP=30\tGT:DP\t0/0:30"], _NO_1)
    with pysam.VariantFile(str(gvcf)) as vf:
        with pytest.raises(ContigNotInFileError) as exc:
            compute_gene_gvcf_coverage(vf, "1", [(100, 200)])
    assert exc.value.chrom == "1"
    assert isinstance(exc.value, ValueError)  # callers that caught ValueError still do


def test_contig_in_the_header_without_records_is_zero_coverage_not_an_error(tmp_path: Path) -> None:
    gvcf = _write_vcf(tmp_path / "g.vcf.gz", ["X\t101\t.\tA\t.\t.\tPASS\tEND=150;MinDP=30\tGT:DP\t0/0:30"], _ALL)
    with pysam.VariantFile(str(gvcf)) as vf:
        cov = compute_gene_gvcf_coverage(vf, "1", [(100, 200)])
    assert (cov["cds_bp"], cov["pct_ge_10x"], cov["pct_0x_nocall"]) == (100, 0.0, 100.0)


# ---------------------------------------------------------------------------
# Step 8: the partner-check row
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("missing_from", ["gvcf", "vcf"])
def test_gene_on_a_contig_missing_from_the_partner_file_gets_a_not_checked_row(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, missing_from: str
) -> None:
    _setup(tmp_path, missing_from)
    api = FakeApi()
    _run(monkeypatch, tmp_path, api)  # used to stop with pysam's ValueError
    assert api.saved and api.queries == 0
    couple = tmp_path / "results" / "reports" / "couple"

    payload = json.loads((couple / "couple_carrier_screen.json").read_text(encoding="utf-8"))
    rows = [r for r in payload["partner_rescue"] if r["gene"] == "GENEAR"]
    assert len(rows) == 1
    assert rows[0]["not_checked"] == "contig not in Sampleb's file"
    assert rows[0]["checked_partner"] == "sampleB" and rows[0]["partner_pct_ge_10x"] is None

    report = (couple / "couple_carrier_screening_report.md").read_text(encoding="utf-8")
    (row,) = _gene_rows(report)
    assert ROW_TEXT in row and "Cleared" not in row

    summary = (couple / "plain_language_summary.md").read_text(encoding="utf-8")
    (row,) = _gene_rows(summary)
    assert "**Not checked** (contig not in Sampleb's file)" in row and "Cleared" not in row
    # W-06's unassessed_sections() picks the row up from `not_checked`, so the headline is withheld
    assert step8.NOT_ASSESSED_HEADLINE in summary
    assert "Partner check: GENEAR in Sampleb (contig not in Sampleb's file)" in summary
    assert "very reassuring for potential offspring" not in summary


def test_not_checked_contig_row_survives_the_re_render_from_json(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _setup(tmp_path, "gvcf")
    _run(monkeypatch, tmp_path, FakeApi())
    _run(monkeypatch, tmp_path, None, "--from-existing-json")
    couple = tmp_path / "results" / "reports" / "couple"
    assert ROW_TEXT in (couple / "couple_carrier_screening_report.md").read_text(encoding="utf-8")
    assert step8.NOT_ASSESSED_HEADLINE in (couple / "plain_language_summary.md").read_text(encoding="utf-8")


def test_gene_on_a_contig_present_in_both_files_is_still_checked(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _setup(tmp_path, "none")
    _run(monkeypatch, tmp_path, FakeApi())
    report = (tmp_path / "results/reports/couple/couple_carrier_screening_report.md").read_text(encoding="utf-8")
    (row,) = _gene_rows(report)
    assert "Not checked" not in row and "100.00%" in row
