"""Unit tests for Step 7 (scripts/07_deep_analysis.py) on tiny synthetic VCFs/TSVs.

Gene symbols and marker positions are real public identifiers so the panel logic
(ACMG membership, TARGETED_MARKERS) is exercised; every genotype is synthetic.
"""

from __future__ import annotations

import gzip
import importlib.util
import json
import sys
from pathlib import Path

import pandas as pd
import pysam
import pytest

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from lib.constants import ACMG_SF_GENES, CARRIER_AND_BLINDSPOT_GENES, TARGETED_MARKERS


def _load_script_module(filename: str, mod_name: str):
    spec = importlib.util.spec_from_file_location(mod_name, SCRIPT_DIR / filename)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


step7 = _load_script_module("07_deep_analysis.py", "step7_deep_analysis_under_test")

_HEADER = [
    "##fileformat=VCFv4.2",
    '##FILTER=<ID=PASS,Description="All filters passed">',
    '##FILTER=<ID=LowQual,Description="Low quality">',
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
    '##INFO=<ID=MinDP,Number=1,Type=Integer,Description="Min DP">',
    '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">',
    '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">',
    '##INFO=<ID=SVLEN,Number=.,Type=Integer,Description="SV length">',
    '##INFO=<ID=CLNSIG,Number=.,Type=String,Description="ClinVar significance">',
    '##INFO=<ID=CLNREVSTAT,Number=.,Type=String,Description="ClinVar review status">',
    '##INFO=<ID=GENEINFO,Number=1,Type=String,Description="Gene info">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
    '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">',
    '##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="Min DP">',
    '##FORMAT=<ID=CN,Number=1,Type=Integer,Description="Copy number">',
    '##FORMAT=<ID=QS,Number=1,Type=Float,Description="Quality score">',
    '##FORMAT=<ID=BC,Number=1,Type=Integer,Description="Bin count">',
    '##FORMAT=<ID=RC,Number=1,Type=Integer,Description="Read count">',
    '##FORMAT=<ID=PR,Number=.,Type=Integer,Description="Paired reads">',
    '##FORMAT=<ID=SR,Number=.,Type=Integer,Description="Split reads">',
]


def _write_vcf(path: Path, body: list[str], contigs: dict[str, int], samples: bool = True) -> Path:
    """Write, bgzip and tabix-index a VCF with the given body lines (tab-separated)."""
    head = list(_HEADER) + [f"##contig=<ID={c},length={n}>" for c, n in contigs.items()]
    cols = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
    head.append(cols + ("\tFORMAT\tsampleA" if samples else ""))
    order = {c: i for i, c in enumerate(contigs)}
    body = sorted(body, key=lambda ln: (order[ln.split("\t")[0]], int(ln.split("\t")[1])))
    raw = path.with_suffix("")
    raw.write_text("\n".join(head + body) + "\n", encoding="utf-8")
    pysam.tabix_compress(str(raw), str(path), force=True)
    pysam.tabix_index(str(path), preset="vcf", force=True)
    return path


# ---------------------------------------------------------------------------
# ClinVar P/LP gene index
# ---------------------------------------------------------------------------

def test_load_clinvar_plp_genes_keeps_only_reviewed_plp(tmp_path: Path) -> None:
    vcf = _write_vcf(tmp_path / "clinvar.vcf.gz", [
        "1\t100\t1\tA\tG\t.\t.\tCLNSIG=Pathogenic;CLNREVSTAT=criteria_provided,_single_submitter;GENEINFO=GENEA:1|GENEB:2",
        "1\t200\t2\tA\tG\t.\t.\tCLNSIG=Likely_pathogenic;CLNREVSTAT=reviewed_by_expert_panel;GENEINFO=GENEC:3",
        "1\t300\t3\tA\tG\t.\t.\tCLNSIG=Conflicting_classifications_of_pathogenicity;CLNREVSTAT=criteria_provided;GENEINFO=GENED:4",
        "1\t400\t4\tA\tG\t.\t.\tCLNSIG=Benign;CLNREVSTAT=criteria_provided,_single_submitter;GENEINFO=GENEE:5",
        "1\t500\t5\tA\tG\t.\t.\tCLNSIG=Pathogenic;CLNREVSTAT=no_assertion_criteria_provided;GENEINFO=GENEF:6",
        "1\t600\t6\tA\tG\t.\t.\tCLNSIG=Pathogenic;CLNREVSTAT=no_classification_provided;GENEINFO=GENEG:7",
        "1\t700\t7\tA\tG\t.\t.\tCLNSIG=Pathogenic;CLNREVSTAT=criteria_provided,_single_submitter",
    ], {"1": 10_000}, samples=False)
    assert step7.load_clinvar_plp_genes(vcf) == {"GENEA", "GENEB", "GENEC"}


# ---------------------------------------------------------------------------
# Exonic CNV / SV filter
# ---------------------------------------------------------------------------

def test_sv_annotation_note_prefers_known_polymorphic_locus() -> None:
    assert step7._sv_annotation_note(["GENEX", "KANSL1"], "Manta_SV").startswith("Common 17q21.31")
    assert step7._sv_annotation_note(["GENEX"], "Canvas_CNV") == "Exonic CNV overlap"
    assert step7._sv_annotation_note(["GENEX"], "Manta_SV").startswith("Exonic SV overlap")


def _cds_by_chrom() -> dict[str, list[tuple[int, int, str]]]:
    # Sorted by start, as the real GENCODE CDS BED is (setup_references.sh sorts it).
    return {
        "1": [
            (1_000, 1_200, "BRCA1"),         # ACMG gene
            (5_000, 5_300, "GENECV"),        # ClinVar-only gene
            (8_000, 8_100, "NONCLINICAL"),   # neither ACMG nor ClinVar: ignored
            (3_000_000, 3_000_500, "TP53"),  # inside the Canvas-supported mega-DUP
            (6_000_000, 6_000_200, "LDLR"),  # inside the unsupported mega-DEL
        ],
    }


def test_run_exonic_cnv_sv_filter_canvas_and_manta(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    contigs = {"1": 10_000_000, "GL000220.1": 200_000}
    cnv = _write_vcf(tmp_path / "cnv.vcf.gz", [
        # Reference segment: skipped by ID even though PASS
        "1\t1\tCanvas:REF:1:1-900\tN\t.\t.\tPASS\tEND=900\tGT:CN\t0/0:2",
        # PASS LOSS over BRCA1 CDS -> retained
        "1\t901\tCanvas:LOSS:1:901-1500\tN\t<DEL>\t20\tPASS\tSVTYPE=CNV;END=1500\tGT:CN:QS:BC:RC\t0/1:1:35.5:4:60",
        # Filtered GAIN over GENECV -> dropped
        "1\t4901\tCanvas:GAIN:1:4901-5400\tN\t<DUP>\t5\tLowQual\tSVTYPE=CNV;END=5400\tGT:CN\t./1:3",
        # LOH over GENECV -> dropped
        "1\t4950\tCanvas:LOH:1:4950-5350\tN\t<DEL>\t20\tPASS\tSVTYPE=LOH;END=5350\tGT:CN\t1/1:2",
        # PASS GAIN over a non-clinical gene only -> no overlap, but still counts as Canvas support
        "1\t7901\tCanvas:GAIN:1:7901-8200\tN\t<DUP>\t20\tPASS\tSVTYPE=CNV;END=8200\tGT:CN\t./1:3",
        # PASS GAIN over TP53: retained itself, and gives the mega-DUP reciprocal support
        "1\t2500001\tCanvas:GAIN:1:2500001-4000000\tN\t<DUP>\t30\tPASS\tSVTYPE=CNV;END=4000000\tGT:CN\t./1:3",
    ], contigs)
    sv = _write_vcf(tmp_path / "sv.vcf.gz", [
        # Small PASS DEL over GENECV -> retained
        "1\t5100\tMantaDEL:1\tA\t<DEL>\t50\tPASS\tSVTYPE=DEL;END=5200;SVLEN=-100\tGT:PR:SR\t0/1:10,5:8,4",
        # Filtered DEL over BRCA1 -> dropped
        "1\t1050\tMantaDEL:2\tA\t<DEL>\t3\tLowQual\tSVTYPE=DEL;END=1100;SVLEN=-50\tGT:PR:SR\t0/1:1,1:1,1",
        # Mega DEL (>1 Mb) without Canvas support -> dropped even though it hits LDLR
        "1\t5500001\tMantaDEL:3\tA\t<DEL>\t60\tPASS\tSVTYPE=DEL;END=6700000;SVLEN=-1200000\tGT:PR:SR\t0/1:20,9:20,9",
        # Mega DUP (>1 Mb) with >=50% reciprocal Canvas support -> retained
        "1\t2600001\tMantaDUP:4\tA\t<DUP>\t60\tPASS\tSVTYPE=DUP;END=3800000;SVLEN=1200000\tGT:PR:SR\t0/1:20,9:20,9",
        # BND to a decoy contig -> dropped
        "1\t1100\tMantaBND:5\tA\tA[hs38d1_decoy:100[\t40\tPASS\tSVTYPE=BND\tGT:PR:SR\t0/1:5,5:5,5",
        # Non-primary contig -> dropped
        "GL000220.1\t100\tMantaDEL:6\tA\t<DEL>\t40\tPASS\tSVTYPE=DEL;END=500;SVLEN=-400\tGT:PR:SR\t0/1:5,5:5,5",
    ], contigs)

    rows = step7.run_exonic_cnv_sv_filter(cnv, sv, _cds_by_chrom(), clinvar_genes={"GENECV"})
    by_id = {r["call_id"]: r for r in rows}
    assert set(by_id) == {
        "Canvas:LOSS:1:901-1500", "Canvas:GAIN:1:2500001-4000000", "MantaDEL:1", "MantaDUP:4",
    }
    assert by_id["Canvas:GAIN:1:2500001-4000000"]["svtype"] == "GAIN"
    assert "(1 unconfirmed Manta mega-SVs" in capsys.readouterr().out

    loss = by_id["Canvas:LOSS:1:901-1500"]
    assert loss["source"] == "Canvas_CNV"
    assert loss["svtype"] == "LOSS"
    assert (loss["start"], loss["end"], loss["length_bp"]) == (901, 1500, 599)
    assert loss["gt_or_cn"] == "CN=1"
    assert loss["qual_or_qs"] == 35.5
    assert loss["support"] == "BC=4;RC=60"
    assert loss["acmg_cds_genes"] == "BRCA1"
    assert loss["note"] == "Exonic CNV overlap"

    small = by_id["MantaDEL:1"]
    assert small["cds_genes"] == "GENECV"
    assert small["acmg_cds_genes"] == ""
    assert small["length_bp"] == 100
    assert small["gt_or_cn"] == "0/1"
    assert small["support"] == "PR=(10, 5);SR=(8, 4)"

    dup = by_id["MantaDUP:4"]
    assert dup["svtype"] == "DUP"
    assert dup["cds_genes"] == "TP53"
    assert dup["acmg_cds_genes"] == "TP53"
    assert dup["length_bp"] == 1_200_000


def test_run_exonic_cnv_sv_filter_svlen_fallback_and_bnd(tmp_path: Path) -> None:
    contigs = {"1": 10_000_000}
    cnv = _write_vcf(tmp_path / "cnv.vcf.gz", [], contigs)
    sv = _write_vcf(tmp_path / "sv.vcf.gz", [
        # No SVLEN: length falls back to END - POS
        "1\t1001\tMantaINV:1\tA\t<INV>\t.\tPASS\tSVTYPE=INV;END=1101\tGT\t0/1",
        # Plain BND inside a CDS: a 1 bp point, retained
        "1\t5100\tMantaBND:2\tA\tA[2:100[\t40\tPASS\tSVTYPE=BND\tGT\t0/1",
    ], contigs)
    rows = step7.run_exonic_cnv_sv_filter(cnv, sv, _cds_by_chrom(), clinvar_genes={"GENECV"})
    by_id = {r["call_id"]: r for r in rows}
    assert by_id["MantaINV:1"]["length_bp"] == 100
    assert by_id["MantaINV:1"]["qual_or_qs"] is None
    assert by_id["MantaBND:2"]["length_bp"] == 1
    assert by_id["MantaBND:2"]["cds_genes"] == "GENECV"


# ---------------------------------------------------------------------------
# gVCF coding coverage audit
# ---------------------------------------------------------------------------

def test_run_gvcf_coverage_audit_panels_and_sorting(tmp_path: Path) -> None:
    gvcf = _write_vcf(tmp_path / "s.genome.vcf.gz", [
        # BRCA1 CDS (0-based 0..100): 1..50 PASS MinDP 30, 51..100 PASS DP 5
        "1\t1\t.\tA\t.\t.\tPASS\tEND=50;MinDP=30\tGT:DP\t0/0:30",
        "1\t51\t.\tA\t.\t.\tPASS\tEND=100\tGT:DP\t0/0:5",
        # CFTR CDS (0-based 1000..1100): fully PASS at 40x
        "1\t1001\t.\tA\t.\t.\tPASS\tEND=1100;MinDP=40\tGT:DP\t0/0:40",
    ], {"1": 10_000})
    cds_by_gene = {
        "BRCA1": ("1", [(0, 100)]),
        "CFTR": ("1", [(1000, 1100)]),
        "GENEHIT": ("1", [(2000, 2010)]),
    }
    rows = step7.run_gvcf_coverage_audit(gvcf, cds_by_gene, {"GENEHIT", "CFTR", "BRCA1"})
    by_gene = {r["gene"]: r for r in rows}

    expected = set(ACMG_SF_GENES) | set(CARRIER_AND_BLINDSPOT_GENES) | {"GENEHIT"}
    assert set(by_gene) == expected

    assert by_gene["BRCA1"]["panel"] == "ACMG_SF_v3.3+Sample_Carrier_Hit"
    assert by_gene["BRCA1"]["pct_ge_10x"] == 50.0
    assert by_gene["BRCA1"]["pct_ge_1x"] == 100.0
    assert by_gene["CFTR"]["panel"] == "Carrier_Core+Sample_Carrier_Hit"
    assert by_gene["CFTR"]["pct_ge_10x"] == 100.0
    assert by_gene["GENEHIT"]["panel"] == "Sample_Carrier_Hit"
    assert by_gene["GENEHIT"]["pct_0x_nocall"] == 100.0
    assert by_gene["GENEHIT"]["chrom"] == "1"

    # Genes absent from the CDS table are flagged, not dropped
    assert by_gene["TP53"]["chrom"] == "NOT_IN_GTF"
    assert by_gene["TP53"]["pct_0x_nocall"] == 100.0

    # Lowest coverage first, ties broken by gene name
    keys = [(r["pct_ge_10x"], r["gene"]) for r in rows]
    assert keys == sorted(keys)
    assert rows[-1]["gene"] == "CFTR"


def test_coverage_audit_marks_acmg_genes_that_are_also_core_panel(tmp_path: Path) -> None:
    gvcf = _write_vcf(tmp_path / "s.genome.vcf.gz", [], {"1": 10_000})
    shared = sorted(set(ACMG_SF_GENES) & set(CARRIER_AND_BLINDSPOT_GENES))
    rows = step7.run_gvcf_coverage_audit(gvcf, {}, set())
    by_gene = {r["gene"]: r for r in rows}
    for g in shared:
        assert by_gene[g]["panel"] == f"ACMG+{CARRIER_AND_BLINDSPOT_GENES[g]}"


# ---------------------------------------------------------------------------
# Targeted marker genotyping
# ---------------------------------------------------------------------------

def _marker(rsid: str) -> tuple:
    return next(m for m in TARGETED_MARKERS if m[2] == rsid)


def test_run_targeted_marker_genotyping_statuses(tmp_path: Path) -> None:
    _, _, _, c429, p429, r429, a429, _ = _marker("rs429358")
    _, _, _, c741, p741, r741, _, _ = _marker("rs7412")
    _, _, _, c282, p282, r282, a282, _ = _marker("rs1800562")
    _, _, _, c63, p63, r63, _, _ = _marker("rs1799945")
    assert c429 == c741 == "19" and c282 == c63 == "6"

    contigs = {"6": 50_000_000, "19": 50_000_000}
    norm = _write_vcf(tmp_path / "s.norm.vcf.gz", [
        f"6\t{p282}\trsX\t{r282}\t{a282}\t20\tLowQual\t.\tGT:DP:GQ:AD\t0/1:12:30:6,6",
        f"19\t{p429}\trsY\t{r429}\tG,{a429}\t99\tPASS\tDP=41\tGT:GQ:AD\t0/2:99:20,1,20",
    ], contigs)
    gvcf = _write_vcf(tmp_path / "s.genome.vcf.gz", [
        f"6\t{p63 - 10}\t.\t{r63}\t.\t.\tPASS\tEND={p63 + 10}\tGT:DP\t0/0:5",
        f"19\t{p741 - 50}\t.\t{r741}\t.\t.\tLowQual\tEND={p741 + 50};MinDP=40\tGT:DP\t0/0:40",
        f"19\t{p741 - 5}\t.\t{r741}\t.\t.\tPASS\tEND={p741 + 5};MinDP=25\tGT:DP\t0/0:30",
    ], contigs)

    rows, apoe = step7.run_targeted_marker_genotyping(gvcf, norm)
    assert len(rows) == len(TARGETED_MARKERS)
    by_rs = {r["rsid"]: r for r in rows}

    e4 = by_rs["rs429358"]  # multi-allelic: the marker alt is allele 2
    assert e4["status"] == "VARIANT_PRESENT"
    assert e4["gt"] == "0/2"
    assert e4["dp"] == 41  # falls back to INFO DP
    assert e4["gq"] == 99
    assert e4["ab"] == 0.5

    e2 = by_rs["rs7412"]  # PASS block wins over a deeper non-PASS block
    assert e2["status"] == "REF_CONFIRMED"
    assert e2["gt"] == "0/0 (REF)"
    assert e2["dp"] == 25
    assert e2["filter"] == "PASS"

    c282y = by_rs["rs1800562"]
    assert c282y["status"] == "VARIANT_LOW_CONFIDENCE"
    assert c282y["filter"] == "LowQual"
    assert c282y["ab"] == 0.5

    h63d = by_rs["rs1799945"]
    assert h63d["status"] == "REF_LOW_DP"
    assert h63d["dp"] == 5

    # Contigs absent from the VCFs are reported as not covered, not crashed on
    f5 = by_rs["rs6025"]
    assert f5["status"] == "NOT_COVERED"
    assert f5["gt"] == "./."
    assert f5["dp"] is None

    # 0/2 at rs429358 is passed through unnormalised, so the diplotype is unresolved
    assert apoe.startswith("Unresolved")


def test_targeted_markers_apoe_diplotype_and_non_carrier_record(tmp_path: Path) -> None:
    _, _, _, _, p429, r429, a429, _ = _marker("rs429358")
    _, _, _, _, p741, r741, _, _ = _marker("rs7412")
    contigs = {"19": 50_000_000}
    norm = _write_vcf(tmp_path / "s.norm.vcf.gz", [
        f"19\t{p429}\t.\t{r429}\t{a429}\t99\tPASS\t.\tGT:DP:GQ:AD\t0/1:30:99:15,15",
        # A record at the rs7412 site whose GT does not carry the alt: falls back to the gVCF
        f"19\t{p741}\t.\t{r741}\tT\t10\tPASS\t.\tGT:DP\t0/0:30",
    ], contigs)
    gvcf = _write_vcf(tmp_path / "s.genome.vcf.gz", [
        f"19\t{p741 - 5}\t.\t{r741}\t.\t.\tPASS\tEND={p741 + 5};MinDP=30\tGT:DP\t0/0:30",
    ], contigs)
    rows, apoe = step7.run_targeted_marker_genotyping(gvcf, norm)
    by_rs = {r["rsid"]: r for r in rows}
    assert by_rs["rs7412"]["status"] == "REF_CONFIRMED"
    assert apoe == "ε3/ε4"


def test_targeted_markers_tolerate_missing_allele_depths(tmp_path: Path) -> None:
    _, _, _, _, p429, r429, a429, _ = _marker("rs429358")
    norm = _write_vcf(tmp_path / "s.norm.vcf.gz", [
        f"19\t{p429}\t.\t{r429}\t{a429}\t99\tPASS\t.\tGT:DP:AD\t0/1:30:.,.",
    ], {"19": 50_000_000})
    gvcf = _write_vcf(tmp_path / "s.genome.vcf.gz", [], {"19": 50_000_000})
    rows, _ = step7.run_targeted_marker_genotyping(gvcf, norm)
    e4 = next(r for r in rows if r["rsid"] == "rs429358")
    assert e4["status"] == "VARIANT_PRESENT"
    assert e4["ab"] is None


# ---------------------------------------------------------------------------
# Risk / drug summary and table rendering
# ---------------------------------------------------------------------------

def test_summarize_risk_and_drug_splits_and_sorts(tmp_path: Path) -> None:
    missing = tmp_path / "absent.tsv"
    d, r = step7.summarize_risk_and_drug(missing)
    assert d.empty and r.empty
    tiny = tmp_path / "tiny.tsv"
    tiny.write_text("\n", encoding="utf-8")
    d, r = step7.summarize_risk_and_drug(tiny)
    assert d.empty and r.empty

    tsv = tmp_path / "risk.tsv"
    pd.DataFrame([
        {"gene": "GENEB", "clnsig": "drug_response", "clinvar_stars": "1"},
        {"gene": "GENEA", "clnsig": "drug_response", "clinvar_stars": "1"},
        {"gene": "GENEC", "clnsig": "Drug_response|risk_factor", "clinvar_stars": "2"},
        {"gene": "GENED", "clnsig": "risk_factor", "clinvar_stars": ""},
        {"gene": "GENEE", "clnsig": "protective", "clinvar_stars": "3"},
        {"gene": "GENEF", "clnsig": "Pathogenic", "clinvar_stars": "2"},
    ]).to_csv(tsv, sep="\t", index=False)
    drug, risk = step7.summarize_risk_and_drug(tsv)
    assert list(drug["gene"]) == ["GENEC", "GENEA", "GENEB"]
    assert list(risk["gene"]) == ["GENEE", "GENED"]
    assert list(risk["clinvar_stars_num"]) == [3, 0]


def test_render_marker_table_bolds_present_variants() -> None:
    rows = [
        {"gene": "GENEA", "rsid": "rs1", "locus": "1:100 A>G", "status": "VARIANT_PRESENT",
         "gt": "0/1", "dp": 30, "gq": 99, "ab": 0.5, "description": "d1"},
        {"gene": "GENEB", "rsid": "rs2", "locus": "1:200 C>T", "status": "NOT_COVERED",
         "gt": "./.", "dp": None, "gq": None, "ab": None, "description": "d2"},
    ]
    lines = step7._render_marker_table(rows)
    assert len(lines) == 4
    assert lines[2].startswith("| **GENEA** | rs1 |")
    assert "**VARIANT_PRESENT**" in lines[2]
    assert lines[3] == "| GENEB | rs2 | `1:200 C>T` | NOT_COVERED | `./.` | - | - | - | d2 |"


# ---------------------------------------------------------------------------
# main() end-to-end on a synthetic repo layout
# ---------------------------------------------------------------------------

def test_main_end_to_end_on_synthetic_inputs(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    ref_dir = tmp_path / "data" / "reference"
    proc = tmp_path / "data" / "processed" / "sampleA"
    reports = tmp_path / "results" / "reports" / "sampleA"
    for d in (ref_dir, proc, reports, tmp_path / "config"):
        d.mkdir(parents=True)

    with gzip.open(ref_dir / "gencode.v46.cds.nochr.bed.gz", "wt", encoding="utf-8") as f:
        f.write("1\t1000\t1200\tBRCA1\n1\t5000\t5300\tGENECV\n")
    contigs = {"1": 10_000_000, "X": 160_000_000}
    _write_vcf(proc / "cnv.vcf.gz", [
        "1\t901\tCanvas:LOSS:1:901-1500\tN\t<DEL>\t20\tPASS\tSVTYPE=CNV;END=1500\tGT:CN:QS:BC:RC\t0/1:1:35.5:4:60",
    ], contigs)
    _write_vcf(proc / "sv.vcf.gz", [], contigs)
    _write_vcf(proc / "snp_indel.genome.vcf.gz", [
        "1\t1001\t.\tA\t.\t.\tPASS\tEND=1200;MinDP=30\tGT:DP\t0/0:30",
    ], contigs)
    _write_vcf(proc / "snp_indel.variants.norm.vcf.gz", [], contigs)
    (reports / "carrier_screen_enriched.json").write_text(json.dumps({
        "cnv_sv_non_artifact": 7,
        "clinvar_plp_genes": ["GENECV"],
        "buckets": {"carrier_ar_xl": [
            {"gene": "GENECV", "artifact_flag": "OK"},
            {"gene": "GENEART", "artifact_flag": "LIKELY_ARTIFACT_OR_COMMON"},
        ]},
    }), encoding="utf-8")
    pd.DataFrame([
        {"gene": "GENEA", "rsid": "rs1", "gt": "0/1", "clnsig": "drug_response", "clinvar_stars": "2",
         "clndn": "synthetic_drug_trait", "qc_tier": "HIGH", "dp": 30, "gq": 99, "ab": 0.5},
        {"gene": "GENEB", "rsid": "rs2", "gt": "0/1", "clnsig": "risk_factor", "clinvar_stars": "1",
         "clndn": "synthetic_trait", "qc_tier": "HIGH", "dp": 30, "gq": 99, "ab": 0.5},
    ]).to_csv(reports / "snp_indel_risk_or_drug.tsv", sep="\t", index=False)
    (tmp_path / "config" / "samples.tsv").write_text("label\tsex\nsampleA\tF\n", encoding="utf-8")

    monkeypatch.setattr(step7, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(step7, "REFERENCE_DIR", ref_dir)
    monkeypatch.setattr(sys, "argv", ["07_deep_analysis.py", "--sample", "sampleA"])
    step7.main()

    sv_tsv = pd.read_csv(reports / "cnv_sv_exonic_clinical.tsv", sep="\t")
    assert list(sv_tsv["call_id"]) == ["Canvas:LOSS:1:901-1500"]
    cov = pd.read_csv(reports / "gvcf_coding_coverage_audit.tsv", sep="\t")
    panels = dict(zip(cov["gene"], cov["panel"]))
    assert panels["GENECV"] == "Sample_Carrier_Hit"
    assert "GENEART" not in panels
    assert float(cov.loc[cov["gene"] == "BRCA1", "pct_ge_10x"].iloc[0]) == 100.0
    markers = pd.read_csv(reports / "targeted_markers.tsv", sep="\t")
    assert len(markers) == len(TARGETED_MARKERS)
    assert (reports / "pgx_medication_card.md").exists()
    assert (reports / "pgx_medication_card.tsv").exists()

    md = (reports / "deep_dive_report.md").read_text(encoding="utf-8")
    assert "Deep-Dive Audit (Samplea)" in md
    assert "**1**" in md and "down from 7 gene-body overlaps" in md
    assert "| Canvas_CNV | LOSS | `1:901-1,500` |" in md
    assert "## 4. ClinVar Drug-Response Hits (`1` total" in md
    assert "synthetic drug trait" in md
    assert "## 5. ClinVar Risk-Factor / Protective Hits (`1` total" in md


@pytest.mark.xfail(
    strict=True,
    reason="Reporting question left to the owner: when the variant VCF has no index entry for a "
    "marker's contig (e.g. no MT calls at all), the gVCF lookup is skipped too, so a covered "
    "reference site is reported NOT_COVERED instead of REF_CONFIRMED.",
)
def test_marker_on_contig_missing_from_variant_vcf_still_uses_gvcf(tmp_path: Path) -> None:
    _, _, _, chrom, pos, ref, _, _ = _marker("rs267606617")
    assert chrom == "MT"
    norm = _write_vcf(tmp_path / "s.norm.vcf.gz", [], {"1": 10_000})
    gvcf = _write_vcf(tmp_path / "s.genome.vcf.gz", [
        f"MT\t{pos - 5}\t.\t{ref}\t.\t.\tPASS\tEND={pos + 5};MinDP=500\tGT:DP\t0/0:500",
    ], {"1": 10_000, "MT": 16_569})
    rows, _ = step7.run_targeted_marker_genotyping(gvcf, norm)
    assert next(r for r in rows if r["rsid"] == "rs267606617")["status"] == "REF_CONFIRMED"
