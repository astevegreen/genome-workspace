"""W-10: a ClinVar value carrying '|' (e.g. CLNSIG 'Pathogenic|risk_factor') stays in one Markdown table cell.

Unit tests for lib.report_md.md_cell, then a no-network chain (Steps 4 -> 5 -> 7 -> 8) over synthetic ClinVar
records whose CLNSIG, CLNDN and VEP answers carry pipes: every table row in the Step 5, 7 and 8 reports must have
its header's column count. All data is synthetic (made-up genes, positions and partners).
"""

from __future__ import annotations

import gzip
import importlib.util
import re
import sys
from pathlib import Path
from typing import Any

import pysam
import pytest

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from lib.pdf_render import markdown_to_html_body  # noqa: E402
from lib.report_md import md_cell  # noqa: E402


def _load(filename: str, name: str):
    spec = importlib.util.spec_from_file_location(name, SCRIPT_DIR / filename)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


step4 = _load("04_carrier_screen.py", "w10_step04")
step5 = _load("05_annotate_candidates.py", "w10_step05")
step7 = _load("07_deep_analysis.py", "w10_step07")
step8 = _load("08_couple_carrier_screen.py", "w10_step08")


# ---------------------------------------------------------------- md_cell


@pytest.mark.parametrize(("value", "expected"), [
    ("Pathogenic|risk_factor", "Pathogenic\\|risk_factor"),
    ("a|b|c", "a\\|b\\|c"),
    ("line one\nline two", "line one line two"),
    ("crlf\r\nend", "crlf end"),
    ("cr\rend", "cr end"),
    ("**bold** `code` *it* _u_ <x>", "**bold** `code` *it* _u_ <x>"),
    ("", ""),
    (None, "None"),
    (3, "3"),
    (0.5, "0.5"),
])
def test_md_cell(value: Any, expected: str) -> None:
    assert md_cell(value) == expected


def test_md_cell_renders_as_one_literal_pipe_cell_in_the_pdf_renderer() -> None:
    html = markdown_to_html_body(
        "| Gene | ClinVar | Condition |\n|---|---|---|\n"
        f"| GENEX | {md_cell('Pathogenic|risk_factor')} (★★☆☆) | {md_cell('Synthetic one|Synthetic two')} |\n"
    )
    assert "<td>Pathogenic|risk_factor (★★☆☆)</td>" in html
    assert "<td>Synthetic one|Synthetic two</td>" in html
    assert html.count("<td>") == 3


# ---------------------------------------------------------------- chain over pipe-bearing records

MALE, FEMALE = "sample_a", "partner_b"
_REV = "CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts"
_HEADER = [
    "##fileformat=VCFv4.2",
    '##FILTER=<ID=PASS,Description="pass">',
    '##ALT=<ID=DEL,Description="d">',
    *(f'##INFO=<ID={i},Number=1,Type={t},Description="x">' for i, t in (
        ("CLNSIG", "String"), ("CLNSIGCONF", "String"), ("CLNREVSTAT", "String"), ("GENEINFO", "String"),
        ("CLNDN", "String"), ("MC", "String"), ("RS", "String"), ("SVTYPE", "String"), ("SVLEN", "Integer"),
        ("END", "Integer"), ("MinDP", "Integer"), ("DP", "Integer"), ("MQ", "Float"))),
    *(f'##FORMAT=<ID={i},Number=1,Type={t},Description="x">' for i, t in (
        ("GT", "String"), ("DP", "Integer"), ("GQ", "Integer"), ("CN", "Integer"), ("QS", "Float"),
        ("BC", "Integer"), ("RC", "Integer"), ("FT", "String"), ("PR", "Integer"), ("SR", "Integer"))),
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="x">',
    "##contig=<ID=1,length=10000000>",
    "##contig=<ID=X,length=160000000>",
]
PIPE_SIG = "Pathogenic|risk_factor"
ESC_SIG = "Pathogenic\\|risk_factor"


def _vcf(path: Path, body: list[str], sample: bool = True) -> Path:
    cols = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO" + ("\tFORMAT\tS1" if sample else "")
    raw = path.with_suffix("")
    raw.write_text("\n".join([*_HEADER, cols, *body]) + "\n", encoding="utf-8")
    pysam.tabix_compress(str(raw), str(path), force=True)
    pysam.tabix_index(str(path), preset="vcf", force=True)
    raw.unlink()
    return path


class FakeApi:
    """Canned gnomAD/VEP answers, no network; the VEP answers carry pipes too."""

    def query_gnomad_variant(self, variant_id: str) -> dict[str, Any]:
        af = 0.2 if variant_id == "1-7050-T-C" else None  # BA1-common: Step 5 flags it as an artifact
        return {"gnomad_af": af, "gnomad_popmax_af": None, "gnomad_popmax_pop": "", "gnomad_hom": None,
                "gnomad_status": "ok" if af is not None else "absent"}

    def query_gnomad_gene(self, gene: str) -> dict[str, Any]:
        return {"gene_name": gene, "ensembl_id": "ENSG_SYN", "pLI": 0.5, "LOEUF": 0.9}

    def query_ensembl_vep_batch(self, variants: list[tuple]) -> dict[str, dict[str, Any]]:
        canned = {
            "1-3050-G-A": {"impact": "HIGH", "consequence": "stop_gained|splice_region_variant",
                           "hgvsc": "c.1G>A", "hgvsp": "p.Syn1Ter|p.Syn1Alt"},
            "1-1050-A-G": {"impact": "MODERATE", "consequence": "missense_variant|splice_region_variant",
                           "hgvsc": "", "hgvsp": "p.Syn2X|p.Syn2Y"},
            "1-1080-C-T": {"impact": "MODERATE", "consequence": "missense_variant", "hgvsc": "", "hgvsp": "p.Syn3X"},
        }
        return {v[0]: {**canned[v[0]], "vep_status": "ok"} for v in variants if v[0] in canned}

    def save(self) -> None:
        pass


def _build_inputs(root: Path) -> None:
    ref = root / "data" / "reference"
    ref.mkdir(parents=True)
    (root / "config").mkdir()
    (root / "config" / "samples.tsv").write_text(f"label\tsex\n{MALE}\tM\n{FEMALE}\tF\n", encoding="utf-8")
    _vcf(ref / "clinvar_GRCh38.norm.vcf.gz", [
        f"1\t1050\t9001\tA\tG\t.\t.\tCLNSIG={PIPE_SIG};{_REV};GENEINFO=GENEAR:1;CLNDN=Synthetic_recessive_disorder",
        f"1\t1080\t9002\tC\tT\t.\t.\tCLNSIG=Pathogenic;{_REV};GENEINFO=GENEAR:1;CLNDN=Synthetic_recessive_disorder",
        f"1\t3020\t9003\tC\tG\t.\t.\tCLNSIG={PIPE_SIG};{_REV};GENEINFO=BRCA1:2;"
        "CLNDN=Synthetic_cancer_one|Synthetic_cancer_two",
        f"1\t5010\t9004\tA\tC\t.\t.\tCLNSIG=drug_response;{_REV};GENEINFO=GENEDR:3;CLNDN=Synthetic_drug_a|Synthetic_drug_b",
        f"1\t5020\t9005\tG\tT\t.\t.\tCLNSIG=Uncertain_significance|risk_factor;{_REV};GENEINFO=GENERF:4;"
        "CLNDN=Synthetic_trait",
        f"1\t7050\t9006\tT\tC\t.\t.\tCLNSIG={PIPE_SIG};{_REV};GENEINFO=GENEBA:5;CLNDN=Synthetic_common_disorder",
        f"X\t2050\t9007\tA\tT\t.\t.\tCLNSIG={PIPE_SIG};{_REV};GENEINFO=GENEXL:6;CLNDN=Synthetic_x_disorder",
    ], sample=False)
    (ref / "gencc_submissions.tsv").write_text(
        "gene_symbol\tclassification_title\tmoi_title\tdisease_title\n"
        "GENEAR\tDefinitive\tAutosomal recessive\tSynthetic recessive disorder\n"
        "BRCA1\tDefinitive\tAutosomal dominant\tSynthetic cancer\n"
        "GENEBA\tDefinitive\tAutosomal recessive\tSynthetic common disorder\n"
        "GENEXL\tDefinitive\tX-linked recessive\tSynthetic x disorder\n", encoding="utf-8")
    with gzip.open(ref / "gencode.v46.cds.nochr.bed.gz", "wt", encoding="utf-8") as f:
        f.write("1\t1000\t1200\tGENEAR\n1\t3000\t3100\tBRCA1\n1\t7000\t7100\tGENEBA\nX\t2000\t2100\tGENEXL\n")

    het = "\tGT:DP:GQ:AD\t0/1:30:99:15,15"
    calls = {
        MALE: [f"1\t1050\t.\tA\tG\t50\tPASS\t.{het}", f"1\t3050\t.\tG\tA\t50\tPASS\t.{het}",
               f"1\t5010\t.\tA\tC\t50\tPASS\t.{het}", f"1\t5020\t.\tG\tT\t50\tPASS\t.{het}"],
        FEMALE: [f"1\t1080\t.\tC\tT\t50\tPASS\t.{het}", f"1\t3020\t.\tC\tG\t50\tPASS\t.{het}",
                 f"1\t7050\t.\tT\tC\t50\tPASS\t.{het}", f"X\t2050\t.\tA\tT\t50\tPASS\t.{het}"],
    }
    gvcf = [f"{c}\t{s + 1}\t.\tA\t.\t.\tPASS\tEND={e};MinDP=30\tGT:DP\t0/0:30"
            for c, s, e in (("1", 1000, 1200), ("1", 3000, 3100), ("1", 7000, 7100), ("X", 2000, 2100))]
    for lbl in (MALE, FEMALE):
        proc = root / "data" / "processed" / lbl
        proc.mkdir(parents=True)
        _vcf(proc / "snp_indel.variants.norm.vcf.gz", calls[lbl])
        _vcf(proc / "snp_indel.genome.vcf.gz", gvcf)
        _vcf(proc / "cnv.vcf.gz", [])
        _vcf(proc / "sv.vcf.gz", [])


@pytest.fixture(scope="module")
def pipe_repo(tmp_path_factory: pytest.TempPathFactory) -> Path:
    root = tmp_path_factory.mktemp("w10")
    _build_inputs(root)
    with pytest.MonkeyPatch.context() as mp:
        for mod in (step4, step5, step7, step8):
            mp.setattr(mod, "REPO_ROOT", root)
            mp.setattr(mod, "REFERENCE_DIR", root / "data" / "reference")
        mp.setattr(step5, "CachedAnnotationClient", lambda *a, **k: FakeApi())
        mp.setattr(step8, "CachedAnnotationClient", lambda *a, **k: FakeApi())
        mp.setattr(step4, "GENCC_MIN_GENES", 1)
        for lbl in (MALE, FEMALE):
            with mp.context() as no_bcftools:  # Step 4 full scan only: shutil is shared with the other steps
                no_bcftools.setattr(step4.shutil, "which", lambda _name: None)
                no_bcftools.setattr(sys, "argv", ["04", "--sample", lbl])
                step4.main()
            for num, mod in (("05", step5), ("07", step7)):
                mp.setattr(sys, "argv", [num, "--sample", lbl])
                mod.main()
        mp.setattr(sys, "argv", ["08", "--male", MALE, "--female", FEMALE])
        step8.main()
    return root


_UNESCAPED_PIPE = re.compile(r"(?<!\\)\|")
_SEP = re.compile(r"^\s*\|?\s*:?-{3,}:?\s*(\|\s*:?-{3,}:?\s*)*\|?\s*$")


def _cells(line: str) -> list[str]:
    return [c.strip() for c in _UNESCAPED_PIPE.split(line.strip().removeprefix("|").removesuffix("|"))]


def _table_rows(md: str) -> list[tuple[str, list[str], list[str]]]:
    """(section heading, header cells, row cells) for every body row of every Markdown table."""
    out: list[tuple[str, list[str], list[str]]] = []
    lines = md.splitlines()
    header: list[str] | None = None
    heading = ""
    for i, line in enumerate(lines):
        if line.startswith("#"):
            heading = line
        if _SEP.match(line) and i > 0 and lines[i - 1].lstrip().startswith("|"):
            header = _cells(lines[i - 1])
        elif header is not None and line.lstrip().startswith("|"):
            out.append((heading, header, _cells(line)))
        else:
            header = None
    return out


def _assert_rows_keep_columns(md: str, needles: dict[str, str]) -> None:
    """Every table row has its header's width, and each needle sits in a row under the named heading."""
    rows = _table_rows(md)
    for heading, header, cells in rows:
        assert len(cells) == len(header), (heading, cells)
    for heading_part, needle in needles.items():
        hits = [cells for heading, _h, cells in rows if heading_part in heading and any(needle in c for c in cells)]
        assert hits, f"{needle!r} not in a table under a heading containing {heading_part!r}"


def _report(root: Path, lbl: str, name: str) -> str:
    return (root / "results" / "reports" / lbl / name).read_text(encoding="utf-8")


def test_step5_tables_keep_their_columns(pipe_repo: Path) -> None:
    _assert_rows_keep_columns(_report(pipe_repo, MALE, "carrier_screening_report.md"), {
        "": f"{ESC_SIG} (",  # GENEAR carrier row
        "2b.": "stop_gained\\|splice_region_variant",  # unreported LoF: consequence
    })
    male = _report(pipe_repo, MALE, "carrier_screening_report.md")
    assert "p.Syn1Ter\\|p.Syn1Alt" in male  # HGVS
    female = _report(pipe_repo, FEMALE, "carrier_screening_report.md")
    _assert_rows_keep_columns(female, {"": "Synthetic cancer one; Synthetic cancer two"})
    # the BA1-common record lands in the filtered table, which has one extra column (11 cells with the ClinVar ID column)
    assert any("GENEBA" in c[0] and len(c) == 11 for _h, _hd, c in _table_rows(female))


def test_step7_drug_and_risk_tables_keep_their_columns(pipe_repo: Path) -> None:
    deep = _report(pipe_repo, MALE, "deep_dive_report.md")
    _assert_rows_keep_columns(deep, {
        "## 4.": "Synthetic drug a; Synthetic drug b",
        "## 5.": "Uncertain_significance\\|risk_factor",
    })
    assert "<td>Uncertain_significance|risk_factor</td>" in markdown_to_html_body(deep)


def test_step8_tables_keep_their_columns(pipe_repo: Path) -> None:
    couple = _report(pipe_repo, "couple", "couple_carrier_screening_report.md")
    _assert_rows_keep_columns(couple, {
        "## 3. Reciprocal": f"CLINVAR_PLP ({ESC_SIG})",  # carrier evidence
        "4a.": ESC_SIG,  # maternal X-linked
        "## 5. Autosomal": ESC_SIG,
        "5b.": "stop_gained\\|splice_region_variant",
        "## 6.": ESC_SIG,  # filtered false alarms
    })
    reciprocal = [c for h, _hd, c in _table_rows(couple) if "## 3. Reciprocal" in h]
    assert any("missense_variant\\|splice_region_variant" in c and "p.Syn2X\\|p.Syn2Y" in c
               for row in reciprocal for c in row)  # partner's rare coding variant: VEP consequence and HGVS
    assert f"<td>CLINVAR_PLP ({PIPE_SIG})</td>" in markdown_to_html_body(couple)

    plain = _report(pipe_repo, "couple", "plain_language_summary.md")
    _assert_rows_keep_columns(plain, {"Checked in": f"CLINVAR_PLP ({ESC_SIG})"})
    assert "Cyrius/Aldy" not in plain
    assert "once BAM/CRAM files are added, Cyrius can resolve full *CYP2D6* star alleles." in plain
