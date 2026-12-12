"""W-12 (audit S0308-7): Step 4 tests CNV/SV overlap against GENCODE gene bounds, not the ClinVar P/LP span.

All data is synthetic: made-up gene symbols and positions, no real calls.
"""

from __future__ import annotations

import gzip
import importlib.util
import json
import sys
from pathlib import Path

import pysam
import pytest

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))


def _load(filename: str, name: str):
    spec = importlib.util.spec_from_file_location(name, SCRIPT_DIR / filename)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


step4 = _load("04_carrier_screen.py", "w12_step04")

_REV = "CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts"
_HEADER = [
    "##fileformat=VCFv4.2",
    '##FILTER=<ID=PASS,Description="pass">',
    '##ALT=<ID=DEL,Description="d">',
    *(f'##INFO=<ID={i},Number=1,Type={t},Description="x">' for i, t in (
        ("CLNSIG", "String"), ("CLNSIGCONF", "String"), ("CLNREVSTAT", "String"), ("GENEINFO", "String"),
        ("CLNDN", "String"), ("MC", "String"), ("RS", "String"), ("SVTYPE", "String"), ("SVLEN", "Integer"),
        ("END", "Integer"))),
    *(f'##FORMAT=<ID={i},Number=1,Type={t},Description="x">' for i, t in (
        ("GT", "String"), ("DP", "Integer"), ("GQ", "Integer"), ("CN", "Integer"), ("QS", "Float"),
        ("FT", "String"), ("PR", "Integer"), ("SR", "Integer"))),
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="x">',
    "##contig=<ID=1,length=10000000>",
    "##contig=<ID=2,length=10000000>",
]

# GENESV: ClinVar P/LP positions span 5050-5080; its GENCODE CDS runs 4001-9000 (BED 4000-9000)
_CLINVAR_SPAN = {"1": [(5050, 5080, "GENESV", 2)], "2": [(3000, 3010, "GENENC", 1)]}
_CDS_ROWS = "1\t4000\t4500\tGENESV\n1\t8800\t9000\tGENESV\n1\t50000\t51000\tOTHERGENE\n"


def _vcf(path: Path, body: list[str], sample: bool = True) -> Path:
    cols = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO" + ("\tFORMAT\tS1" if sample else "")
    raw = path.with_suffix("")
    raw.write_text("\n".join([*_HEADER, cols, *body]) + "\n", encoding="utf-8")
    pysam.tabix_compress(str(raw), str(path), force=True)
    pysam.tabix_index(str(path), preset="vcf", force=True)
    raw.unlink()
    return path


def _cds_bed(path: Path, rows: str = _CDS_ROWS) -> Path:
    with gzip.open(path, "wt", encoding="utf-8") as f:
        f.write(rows)
    return path


def _sv_del(pos: int, end: int, call_id: str, chrom: str = "1") -> str:
    return (f"{chrom}\t{pos}\t{call_id}\tN\t<DEL>\t80\tPASS\tSVTYPE=DEL;END={end};SVLEN=-{end - pos}"
            "\tGT:PR:SR\t0/1:10:8")


# ---------------------------------------------------------------- widen_to_gencode_gene_bounds

def test_widen_uses_gencode_bounds_and_keeps_clinvar_span_for_genes_without_cds(tmp_path: Path) -> None:
    widened = step4.widen_to_gencode_gene_bounds(_CLINVAR_SPAN, _cds_bed(tmp_path / "cds.bed.gz"))
    assert widened["1"] == [(4001, 9000, "GENESV", 2)]  # BED 0-based start -> 1-based
    assert widened["2"] == [(3000, 3010, "GENENC", 1)]  # no CDS row: ClinVar span kept
    assert all(g != "OTHERGENE" for rows in widened.values() for *_, g, _n in rows)  # no new genes added


def test_widen_never_narrows_the_clinvar_span(tmp_path: Path) -> None:
    span = {"1": [(3900, 9100, "GENESV", 3)]}  # ClinVar positions reach past the CDS (e.g. UTR)
    widened = step4.widen_to_gencode_gene_bounds(span, _cds_bed(tmp_path / "cds.bed.gz"))
    assert widened["1"] == [(3900, 9100, "GENESV", 3)]


def test_widen_falls_back_when_the_cds_bed_is_missing_or_unreadable(tmp_path: Path) -> None:
    assert step4.widen_to_gencode_gene_bounds(_CLINVAR_SPAN, tmp_path / "absent.bed.gz") == _CLINVAR_SPAN
    broken = tmp_path / "broken.bed.gz"
    broken.write_bytes(b"not gzip at all")
    assert step4.widen_to_gencode_gene_bounds(_CLINVAR_SPAN, broken) == _CLINVAR_SPAN


def test_sv_inside_gene_but_outside_clinvar_span_is_reported(tmp_path: Path) -> None:
    cnv = _vcf(tmp_path / "cnv.vcf.gz", [])
    sv = _vcf(tmp_path / "sv.vcf.gz", [
        _sv_del(8000, 8200, "MantaDEL:inGene"),    # inside GENESV, outside its ClinVar span
        _sv_del(20000, 20500, "MantaDEL:outside"),  # outside the gene
    ])
    before = step4.screen_cnv_sv(cnv, sv, _CLINVAR_SPAN, {})
    assert before == []  # the old ClinVar-span test missed it

    widened = step4.widen_to_gencode_gene_bounds(_CLINVAR_SPAN, _cds_bed(tmp_path / "cds.bed.gz"))
    rows = step4.screen_cnv_sv(cnv, sv, widened, {})
    assert [(r["call_id"], r["genes_preview"]) for r in rows] == [("MantaDEL:inGene", "GENESV")]


def test_fallback_gene_still_matches_on_its_clinvar_span(tmp_path: Path) -> None:
    cnv = _vcf(tmp_path / "cnv.vcf.gz", [])
    sv = _vcf(tmp_path / "sv.vcf.gz", [
        _sv_del(2990, 3005, "MantaDEL:span", chrom="2"),
        _sv_del(3500, 3600, "MantaDEL:past", chrom="2"),
    ])
    widened = step4.widen_to_gencode_gene_bounds(_CLINVAR_SPAN, tmp_path / "absent.bed.gz")
    rows = step4.screen_cnv_sv(cnv, sv, widened, {})
    assert [r["call_id"] for r in rows] == ["MantaDEL:span"]


# ---------------------------------------------------------------- main() wiring

def _build_repo(root: Path, with_cds: bool) -> None:
    ref = root / "data" / "reference"
    ref.mkdir(parents=True)
    _vcf(ref / "clinvar_GRCh38.norm.vcf.gz", [
        f"1\t5050\t9001\tA\tG\t.\t.\tCLNSIG=Pathogenic;{_REV};GENEINFO=GENESV:1;CLNDN=Synthetic_disorder",
        f"1\t5080\t9002\tC\tT\t.\t.\tCLNSIG=Pathogenic;{_REV};GENEINFO=GENESV:1;CLNDN=Synthetic_disorder",
    ], sample=False)
    (ref / "gencc_submissions.tsv").write_text(
        "gene_symbol\tclassification_title\tmoi_title\tdisease_title\n"
        "GENESV\tDefinitive\tAutosomal recessive\tSynthetic disorder\n", encoding="utf-8")
    if with_cds:
        _cds_bed(ref / step4.GENCODE_CDS_BED_NAME)
    proc = root / "data" / "processed" / "sample_a"
    proc.mkdir(parents=True)
    _vcf(proc / "snp_indel.variants.norm.vcf.gz", [])
    _vcf(proc / "cnv.vcf.gz", [])
    _vcf(proc / "sv.vcf.gz", [_sv_del(8000, 8200, "MantaDEL:inGene"), _sv_del(20000, 20500, "MantaDEL:outside")])


@pytest.mark.parametrize(("with_cds", "expected"), [(True, ["MantaDEL:inGene"]), (False, [])])
def test_main_screens_svs_against_gene_bounds(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, with_cds: bool, expected: list[str]
) -> None:
    _build_repo(tmp_path, with_cds)
    monkeypatch.setattr(step4, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(step4, "REFERENCE_DIR", tmp_path / "data" / "reference")
    monkeypatch.setattr(step4, "GENCC_MIN_GENES", 1)
    monkeypatch.setattr(step4.shutil, "which", lambda _name: None)
    monkeypatch.setattr(sys, "argv", ["04", "--sample", "sample_a"])
    step4.main()

    raw = json.loads((tmp_path / "results/reports/sample_a/carrier_screen_raw.json").read_text(encoding="utf-8"))
    assert [r["call_id"] for r in raw["cnv_sv_overlaps"]] == expected
