"""W-04: the PharmCAT input VCF writes filtered calls as no-calls and male non-PAR chrX fills as haploid.

Synthetic data only: made-up positions on a 1 Mb chr1 and a full-length chrX.
"""

from __future__ import annotations

import gzip
import sys
from pathlib import Path

import pysam

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from lib.pharmcat import write_pharmcat_input  # noqa: E402

CONTIG_LENGTHS = {"1": 1_000_000, "X": 156_040_895, "chr1": 1_000_000, "chrX": 156_040_895}


def _write_vcf(path: Path, body: list[str], contigs: tuple[str, ...]) -> Path:
    head = [
        "##fileformat=VCFv4.2",
        '##FILTER=<ID=PASS,Description="All filters passed">',
        '##FILTER=<ID=LowQual,Description="Low quality">',
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
        '##INFO=<ID=MinDP,Number=1,Type=Integer,Description="Min DP">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
        *(f"##contig=<ID={c},length={CONTIG_LENGTHS[c]}>" for c in contigs),
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample_a",
    ]
    raw = path.with_suffix("")
    raw.write_text("\n".join(head + body) + "\n", encoding="utf-8")
    pysam.tabix_compress(str(raw), str(path), force=True)
    pysam.tabix_index(str(path), preset="vcf", force=True)
    return path


# Positions: chrX 5,000,020 is non-PAR; chrX 1,000,050 is inside PAR1 (10,001-2,781,479).
GVCF_BODY = [
    "1\t100\t.\tA\t.\t.\tPASS\tEND=199;MinDP=30\tGT:DP\t0/0:30",
    "1\t200\t.\tC\tT\t99\tPASS\t.\tGT:DP\t0/1:25",
    "1\t201\t.\tG\t.\t.\tPASS\tEND=299;MinDP=30\tGT:DP\t0/0:30",
    "1\t300\t.\tA\tG\t12\tLowQual\t.\tGT:DP\t1/1:4",
    "1\t301\t.\tT\t.\t.\tPASS\tEND=400;MinDP=30\tGT:DP\t0/0:30",
    "X\t1000000\t.\tA\t.\t.\tPASS\tEND=1000100;MinDP=30\tGT:DP\t0/0:30",
    "X\t5000000\t.\tA\t.\t.\tPASS\tEND=5000040;MinDP=15\tGT:DP\t0:15",
    "X\t5000041\t.\tG\tA\t60\tPASS\t.\tGT:DP\t1:14",
    "X\t5000042\t.\tA\t.\t.\tPASS\tEND=5000100;MinDP=15\tGT:DP\t0:15",
    "X\t5000070\t.\tC\tT\t9\tLowQual\t.\tGT:DP\t1:3",
]
VARIANTS_BODY = [
    "1\t200\t.\tC\tT\t99\tPASS\t.\tGT:DP\t0/1:25",
    "1\t300\t.\tA\tG\t12\tLowQual\t.\tGT:DP\t1/1:4",
    "X\t5000041\t.\tG\tA\t60\tPASS\t.\tGT:DP\t1:14",
    "X\t5000070\t.\tC\tT\t9\tLowQual\t.\tGT:DP\t1:3",
]
POSITIONS_BODY = [
    "chr1\t150\trs_fill\tA\tG\t.\tPASS\t.\tGT\t./.",
    "chr1\t200\trs_pass\tC\tT\t.\tPASS\t.\tGT\t./.",
    "chr1\t300\trs_lowqual\tA\tG\t.\tPASS\t.\tGT\t./.",
    "chrX\t1000050\trs_par\tT\tC\t.\tPASS\t.\tGT\t./.",
    "chrX\t5000020\trs_nonpar\tC\tG\t.\tPASS\t.\tGT\t./.",
    "chrX\t5000041\trs_hemi\tG\tA\t.\tPASS\t.\tGT\t./.",
    "chrX\t5000070\trs_hemi_lowqual\tC\tT\t.\tPASS\t.\tGT\t./.",
]


def _build(tmp_path: Path, male: bool) -> dict[int, tuple[tuple[int | None, ...], list[str]]]:
    gvcf = _write_vcf(tmp_path / "sample_a.genome.vcf.gz", GVCF_BODY, ("1", "X"))
    variants = _write_vcf(tmp_path / "sample_a.variants.vcf.gz", VARIANTS_BODY, ("1", "X"))
    positions = _write_vcf(tmp_path / "positions.vcf.gz", POSITIONS_BODY, ("chr1", "chrX"))
    out = tmp_path / f"sample_a.{'m' if male else 'f'}.vcf.bgz"
    write_pharmcat_input(variants, gvcf, positions, out, male=male)
    with pysam.VariantFile(str(out)) as vf:
        return {r.pos: (tuple(r.samples[0]["GT"]), list(r.filter.keys())) for r in vf}


def test_filtered_record_is_kept_as_a_no_call(tmp_path: Path) -> None:
    calls = _build(tmp_path, male=False)
    gt, filters = calls[300]
    assert gt == (None, None)  # ./. : not the filtered 1/1, and not 0/0
    assert filters == ["LowQual"]  # the record stays, so PharmCAT sees an uncalled position
    assert calls[200] == ((0, 1), ["PASS"])  # PASS call unchanged


def test_filtered_haploid_record_is_a_haploid_no_call(tmp_path: Path) -> None:
    calls = _build(tmp_path, male=True)
    assert calls[5000070] == ((None,), ["LowQual"])
    assert calls[5000041] == ((1,), ["PASS"])  # PASS hemizygous call unchanged


def test_male_non_par_chrx_fill_is_haploid(tmp_path: Path) -> None:
    calls = _build(tmp_path, male=True)
    assert calls[5000020][0] == (0,)
    assert calls[1000050][0] == (0, 0)  # PAR1 stays diploid
    assert calls[150][0] == (0, 0)  # autosome unchanged


def test_female_chrx_fill_stays_diploid(tmp_path: Path) -> None:
    calls = _build(tmp_path, male=False)
    assert calls[5000020][0] == (0, 0)
    assert calls[1000050][0] == (0, 0)
    assert calls[150][0] == (0, 0)


def test_written_vcf_text_has_no_call_and_haploid_fill(tmp_path: Path) -> None:
    _build(tmp_path, male=True)
    out = tmp_path / "sample_a.m.vcf.bgz"
    with gzip.open(out, "rt", encoding="utf-8") as fh:
        lines = [ln.split("\t") for ln in fh.read().splitlines() if not ln.startswith("#")]
    gt_by_pos = {int(cols[1]): cols[9] for cols in lines}
    assert gt_by_pos[300] == "./."
    assert gt_by_pos[5000070] == "."
    assert gt_by_pos[5000020] == "0"
    assert gt_by_pos[1000050] == "0/0"
    assert gt_by_pos[200] == "0/1"


def test_stats_count_the_withheld_records(tmp_path: Path) -> None:
    gvcf = _write_vcf(tmp_path / "sample_a.genome.vcf.gz", GVCF_BODY, ("1", "X"))
    variants = _write_vcf(tmp_path / "sample_a.variants.vcf.gz", VARIANTS_BODY, ("1", "X"))
    positions = _write_vcf(tmp_path / "positions.vcf.gz", POSITIONS_BODY, ("chr1", "chrX"))
    stats = write_pharmcat_input(variants, gvcf, positions, tmp_path / "s.vcf.bgz", male=True)
    assert stats["variant_records"] == 4
    assert stats["variant_records_withheld"] == 2  # the two LowQual records, written as no-calls


def test_crosscheck_report_shows_the_withheld_count() -> None:
    from lib.pharmcat import render_crosscheck_report

    meta = {"run_date": "2026-01-01", "variant_records": 4, "variant_records_withheld": 2, "reference_fills": 3}
    md = render_crosscheck_report("t", [], meta, versions={})
    assert "4 PGx-region variant records (2 non-PASS, withheld as no-calls) + 3" in md
    older = render_crosscheck_report("t", [], {"variant_records": 4, "reference_fills": 3}, versions={})
    assert "4 PGx-region variant records + 3" in older  # stats from before the count: no claim either way
