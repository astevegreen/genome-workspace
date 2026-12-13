"""APOE context line and couple opt-in (F-09, owner decision D-10).

The deep dive prints the context line under the APOE diplotype. The couple plain summary leaves APOE out
unless the owner opts in (`--include-apoe`); with the opt-in it prints both diplotypes and the context line.

Sample labels are generic (sampleA = male partner, sampleB = female partner); every input is synthetic,
and nothing calls the annotation services.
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


def _load_script_module(filename: str, mod_name: str):
    spec = importlib.util.spec_from_file_location(mod_name, SCRIPT_DIR / filename)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


step7 = _load_script_module("07_deep_analysis.py", "step7_f09_under_test")
step8 = _load_script_module("08_couple_carrier_screen.py", "step8_f09_under_test")

CONTEXT = "APOE modifies risk for cholesterol levels and late-onset Alzheimer's disease; it does not diagnose either."
APOE_HEADING = "### A. *APOE* (Cholesterol & Brain Aging Modifier)"
_REF_META = {"run_date": "2000-01-01", "clinvar_date": "c-date", "gencc_date": "g-date",
             "acmg_sf_version": "v3.3 (84 genes)", "gencode_release": "v46"}


def test_context_text_is_the_owner_approved_wording() -> None:
    assert step7.APOE_CONTEXT == CONTEXT
    assert step8._step7.APOE_CONTEXT == CONTEXT


# ---------------------------------------------------------------------------
# Step 8: the couple plain summary
# ---------------------------------------------------------------------------

def _tm_merged() -> pd.DataFrame:
    return pd.DataFrame([
        {"category": "clinical", "gene": "APOE", "rsid": "rs429358", "locus": "19:1 T>C", "description": "apoe4",
         "gt_sampleA": "0/1", "dp_sampleA": 30, "gt_sampleB": "0/0 (REF)", "dp_sampleB": 30},
        {"category": "clinical", "gene": "APOE", "rsid": "rs7412", "locus": "19:2 C>T", "description": "apoe2",
         "gt_sampleA": "0/0 (REF)", "dp_sampleA": 30, "gt_sampleB": "0/0 (REF)", "dp_sampleB": 30},
        {"category": "common_trait", "gene": "GENETRAIT", "rsid": "rs9", "locus": "1:9 A>G", "description": "trait",
         "gt_sampleA": "0/1", "dp_sampleA": 30, "gt_sampleB": "0/0 (REF)", "dp_sampleB": 30},
    ])


def _summary(**over: object) -> str:
    kwargs: dict[str, object] = dict(
        male_lbl="sampleA", fem_lbl="sampleB", ref_meta=_REF_META,
        shared_snv_matches=[], shared_sv_only=[], partner_rescue_rows=[],
        maternal_x_snv=[], maternal_x_sv=[], maternal_mt_snv=[], ad_acmg_hits=[],
        novel_acmg_lofs=[], filtered_artifacts=[], tm_merged=_tm_merged(),
    )
    kwargs.update(over)
    return step8.render_plain_language_summary(**kwargs)


def test_couple_summary_leaves_apoe_out_by_default() -> None:
    md = _summary()
    assert "APOE" not in md
    assert "ε" not in md
    # Sections B and C keep their letters, and APOE stays out of the trait table
    lines = md.splitlines()
    b = lines.index("### B. Pharmacogenomics (Medication Processing — CPIC Tier-1 Markers)")
    assert lines[b - 2] == "## 3. Personal Health, Medication (PGx) & Common Traits"
    assert "### C. Other Canonical Clinical & Common Traits" in lines
    assert "| Common Trait | **GENETRAIT** |" in md


def test_couple_summary_opt_in_prints_apoe_with_context_line() -> None:
    lines = _summary(include_apoe=True).splitlines()
    a = lines.index(APOE_HEADING)
    assert lines[a:a + 5] == [
        APOE_HEADING,
        "- **sampleA:** `ε3/ε4`",
        "- **sampleB:** `ε3/ε3 (most common / neutral reference)`",
        f"- _{CONTEXT}_",
        "",
    ]
    assert lines[a + 5] == "### B. Pharmacogenomics (Medication Processing — CPIC Tier-1 Markers)"
    assert sum(CONTEXT in ln for ln in lines) == 1


@pytest.mark.parametrize(("extra", "want"), [((), False), (("--include-apoe",), True)])
def test_cli_flag_is_off_by_default(monkeypatch: pytest.MonkeyPatch, extra: tuple[str, ...], want: bool) -> None:
    parsed: list[object] = []
    real_parse = step8.argparse.ArgumentParser.parse_args

    def _capture(self, *a, **k):
        parsed.append(real_parse(self, *a, **k))
        raise SystemExit(0)  # stop before main() reads any input

    monkeypatch.setattr(step8.argparse.ArgumentParser, "parse_args", _capture)
    monkeypatch.setattr(sys, "argv", ["08", "--male", "sampleA", "--female", "sampleB", *extra])
    with pytest.raises(SystemExit):
        step8.main()
    assert parsed[0].include_apoe is want
    assert "include_apoe=args.include_apoe" in (SCRIPT_DIR / "08_couple_carrier_screen.py").read_text(encoding="utf-8")


def test_annual_checkup_passes_the_opt_in_only_when_asked() -> None:
    sh = (SCRIPT_DIR / "run_annual_checkup.sh").read_text(encoding="utf-8")
    assert '--include-apoe) APOE_FLAG="--include-apoe" ;;' in sh
    assert 'APOE_FLAG=""' in sh
    assert '${APOE_FLAG:+"${APOE_FLAG}"}' in sh


# ---------------------------------------------------------------------------
# Step 7: the deep dive
# ---------------------------------------------------------------------------

_HEADER = [
    "##fileformat=VCFv4.2",
    '##FILTER=<ID=PASS,Description="All filters passed">',
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
    '##INFO=<ID=MinDP,Number=1,Type=Integer,Description="Min DP">',
    '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
]


def _write_vcf(path: Path, body: list[str], contigs: dict[str, int]) -> None:
    head = _HEADER + [f"##contig=<ID={c},length={n}>" for c, n in contigs.items()]
    head.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsampleA")
    raw = path.with_suffix("")
    raw.write_text("\n".join(head + body) + "\n", encoding="utf-8")
    pysam.tabix_compress(str(raw), str(path), force=True)
    pysam.tabix_index(str(path), preset="vcf", force=True)


def test_deep_dive_prints_context_line_under_the_diplotype(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    ref_dir = tmp_path / "data" / "reference"
    proc = tmp_path / "data" / "processed" / "sampleA"
    reports = tmp_path / "results" / "reports" / "sampleA"
    for d in (ref_dir, proc, reports, tmp_path / "config"):
        d.mkdir(parents=True)
    with gzip.open(ref_dir / "gencode.v46.cds.nochr.bed.gz", "wt", encoding="utf-8") as f:
        f.write("1\t1000\t1200\tGENEA\n")
    contigs = {"1": 10_000_000, "19": 50_000_000, "X": 160_000_000}
    for name in ("cnv.vcf.gz", "sv.vcf.gz", "snp_indel.variants.norm.vcf.gz"):
        _write_vcf(proc / name, [], contigs)
    _write_vcf(proc / "snp_indel.genome.vcf.gz", ["1\t1001\t.\tA\t.\t.\tPASS\tEND=1200;MinDP=30\tGT:DP\t0/0:30"],
               contigs)
    # A non-empty Step 4 gene list spares Step 7 the ClinVar VCF
    enriched = {"clinvar_plp_genes": ["GENEA"], "buckets": {}}
    (reports / "carrier_screen_enriched.json").write_text(json.dumps(enriched), encoding="utf-8")
    (tmp_path / "config" / "samples.tsv").write_text("label\tsex\nsampleA\tF\n", encoding="utf-8")

    monkeypatch.setattr(step7, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(step7, "REFERENCE_DIR", ref_dir)
    monkeypatch.setattr(sys, "argv", ["07_deep_analysis.py", "--sample", "sampleA"])
    step7.main()

    lines = (reports / "deep_dive_report.md").read_text(encoding="utf-8").splitlines()
    (i,) = [n for n, ln in enumerate(lines) if ln.startswith("- **Derived *APOE* Diplotype:**")]
    assert lines[i + 1] == f"- _{CONTEXT}_"
