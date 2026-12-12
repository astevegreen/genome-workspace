"""Chained no-network test, Steps 4 -> 5 -> 7 -> 8 -> 13 (audit rows CODE-2 and CODE-3).

Every other main() test hand-writes the previous step's output files, so a renamed key or column in a writer
still passes. Here each step's real main() runs in order in one tmp_path repo layout and reads only what the step
before it wrote. All data is synthetic (made-up genes, positions and partners); the annotation API is faked.

Scenario: both partners carry a ClinVar P variant in the same recessive gene GENEAR; sample_a also has a Canvas
loss over GENEAR's coding exons and an unreported high-impact variant in BRCA1.
"""

from __future__ import annotations

import gzip
import importlib.util
import json
import shutil
import sys
import types
from datetime import date
from pathlib import Path
from typing import Any

import pandas as pd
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


step4 = _load("04_carrier_screen.py", "chain_step04")
step5 = _load("05_annotate_candidates.py", "chain_step05")
step7 = _load("07_deep_analysis.py", "chain_step07")
step8 = _load("08_couple_carrier_screen.py", "chain_step08")
step13 = _load("13_annual_snapshot.py", "chain_step13")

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


def _vcf(path: Path, body: list[str], sample: bool = True) -> Path:
    cols = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO" + ("\tFORMAT\tS1" if sample else "")
    raw = path.with_suffix("")
    raw.write_text("\n".join([*_HEADER, cols, *body]) + "\n", encoding="utf-8")
    pysam.tabix_compress(str(raw), str(path), force=True)
    pysam.tabix_index(str(path), preset="vcf", force=True)
    raw.unlink()
    return path


class FakeApi:
    """Stands in for CachedAnnotationClient in Steps 5 and 8: canned answers, no network."""

    def query_gnomad_variant(self, variant_id: str) -> dict[str, Any]:
        return {"gnomad_af": None, "gnomad_popmax_af": None, "gnomad_popmax_pop": "", "gnomad_hom": None,
                "gnomad_status": "absent"}

    def query_gnomad_gene(self, gene: str) -> dict[str, Any]:
        return {"gene_name": gene, "ensembl_id": "ENSG_SYN", "pLI": 0.5, "LOEUF": 0.9}

    def query_ensembl_vep_batch(self, variants: list[tuple]) -> dict[str, dict[str, Any]]:
        canned = {
            "1-3050-G-A": {"impact": "HIGH", "consequence": "stop_gained", "hgvsc": "c.1G>A", "hgvsp": "p.Syn1Ter"},
            "1-1050-A-G": {"impact": "MODERATE", "consequence": "missense_variant", "hgvsc": "", "hgvsp": "p.Syn2X"},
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
        f"1\t1050\t9001\tA\tG\t.\t.\tCLNSIG=Pathogenic;{_REV};GENEINFO=GENEAR:1;CLNDN=Synthetic_recessive_disorder",
        f"1\t1080\t9002\tC\tT\t.\t.\tCLNSIG=Pathogenic;{_REV};GENEINFO=GENEAR:1;CLNDN=Synthetic_recessive_disorder",
    ], sample=False)
    (ref / "gencc_submissions.tsv").write_text(
        "gene_symbol\tclassification_title\tmoi_title\tdisease_title\n"
        "GENEAR\tDefinitive\tAutosomal recessive\tSynthetic recessive disorder\n", encoding="utf-8")
    with gzip.open(ref / "gencode.v46.cds.nochr.bed.gz", "wt", encoding="utf-8") as f:
        f.write("1\t1000\t1200\tGENEAR\n1\t3000\t3100\tBRCA1\n")

    calls = {
        MALE: ["1\t1050\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ:AD\t0/1:30:99:15,15",
               "1\t3050\t.\tG\tA\t50\tPASS\t.\tGT:DP:GQ:AD\t0/1:30:99:15,15"],
        FEMALE: ["1\t1080\t.\tC\tT\t50\tPASS\t.\tGT:DP:GQ:AD\t0/1:30:99:14,16"],
    }
    loss = ["1\t901\tCanvas:LOSS:1:901-1500\tN\t<DEL>\t20\tPASS\tSVTYPE=CNV;END=1500\tGT:CN:QS:BC:RC\t0/1:1:35.5:4:60"]
    for lbl in (MALE, FEMALE):
        proc = root / "data" / "processed" / lbl
        proc.mkdir(parents=True)
        _vcf(proc / "snp_indel.variants.norm.vcf.gz", calls[lbl])
        _vcf(proc / "snp_indel.genome.vcf.gz",
             ["1\t1001\t.\tA\t.\t.\tPASS\tEND=1200;MinDP=30\tGT:DP\t0/0:30",
              "1\t3001\t.\tA\t.\t.\tPASS\tEND=3100;MinDP=30\tGT:DP\t0/0:30"])
        _vcf(proc / "cnv.vcf.gz", loss if lbl == MALE else [])
        _vcf(proc / "sv.vcf.gz", [])


@pytest.fixture(scope="module")
def chain_repo(tmp_path_factory: pytest.TempPathFactory):
    """Runs Steps 4, 5, 7 and 8 in order, each consuming what the previous one wrote."""
    root = tmp_path_factory.mktemp("chain")
    _build_inputs(root)
    with pytest.MonkeyPatch.context() as mp:
        for mod in (step4, step5, step7, step8):
            mp.setattr(mod, "REPO_ROOT", root)
            mp.setattr(mod, "REFERENCE_DIR", root / "data" / "reference")
        mp.setattr(step5, "CachedAnnotationClient", lambda *a, **k: FakeApi())
        mp.setattr(step8, "CachedAnnotationClient", lambda *a, **k: FakeApi())
        mp.setattr(step4, "GENCC_MIN_GENES", 1)  # the synthetic GenCC file names one gene
        for lbl in (MALE, FEMALE):
            with mp.context() as no_bcftools:  # Step 4 full scan: shutil is shared, so undo it for Step 13
                no_bcftools.setattr(step4.shutil, "which", lambda _name: None)
                no_bcftools.setattr(sys, "argv", ["04", "--sample", lbl])
                step4.main()
            mp.setattr(sys, "argv", ["05", "--sample", lbl])
            step5.main()
            mp.setattr(sys, "argv", ["07", "--sample", lbl])
            step7.main()
        mp.setattr(sys, "argv", ["08", "--male", MALE, "--female", FEMALE])
        step8.main()
    return root


def _reports(root: Path, lbl: str) -> Path:
    return root / "results" / "reports" / lbl


def test_step4_to_step7_carry_the_het_and_the_cnv(chain_repo: Path) -> None:
    raw = json.loads((_reports(chain_repo, MALE) / "carrier_screen_raw.json").read_text(encoding="utf-8"))
    assert [h["variant_id"] for h in raw["buckets"]["carrier_ar_xl"]] == ["1-1050-A-G"]
    assert raw["cnv_sv_non_artifact"] == 1

    enriched = json.loads((_reports(chain_repo, MALE) / "carrier_screen_enriched.json").read_text(encoding="utf-8"))
    assert [r["variant_id"] for r in enriched["novel_acmg_lof"]] == ["1-3050-G-A"]  # Step 5 scan, from Step 4's VCF
    report5 = (_reports(chain_repo, MALE) / "carrier_screening_report.md").read_text(encoding="utf-8")
    assert "GENEAR" in report5.split("## 4.")[1].split("## 5.")[0]

    deep = (_reports(chain_repo, MALE) / "deep_dive_report.md").read_text(encoding="utf-8")
    assert "down from 1 gene-body overlaps" in deep  # Step 7 reads Step 4's cnv_sv_non_artifact
    cov = pd.read_csv(_reports(chain_repo, MALE) / "gvcf_coding_coverage_audit.tsv", sep="\t")
    assert dict(zip(cov["gene"], cov["panel"]))["GENEAR"] == "Sample_Carrier_Hit"  # from Step 5's bucket rows
    sv = pd.read_csv(_reports(chain_repo, MALE) / "cnv_sv_exonic_clinical.tsv", sep="\t")
    assert list(sv["cds_genes"]) == ["GENEAR"]  # Step 7 kept it because Step 4 listed GENEAR as a P/LP gene


def test_step8_shared_gene_uses_both_partners_real_outputs(chain_repo: Path) -> None:
    payload = json.loads((chain_repo / "results/reports/couple/couple_carrier_screen.json").read_text(encoding="utf-8"))
    (shared,) = payload["shared_clinical_matches"]
    assert shared["gene"] == "GENEAR"
    assert [h["variant_id"] for h in shared[f"{MALE}_snv"]] == ["1-1050-A-G"]
    assert [h["variant_id"] for h in shared[f"{FEMALE}_snv"]] == ["1-1080-C-T"]
    assert len(shared[f"{MALE}_sv"]) == 1 and shared[f"{FEMALE}_sv"] == []
    assert [(r["partner"], r["gene"]) for r in payload["novel_acmg_lofs"]] == [(MALE, "BRCA1")]
    assert payload["sex_qc"][MALE]["expected_sex"] == "M"
    plain = (chain_repo / "results/reports/couple/plain_language_summary.md").read_text(encoding="utf-8")
    assert "**1** shared SNV/indel" in plain


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="bcftools not installed (Step 13 needs it)")
def test_step13_snapshot_holds_what_steps_4_to_7_wrote(chain_repo: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(step13, "REPO_ROOT", chain_repo)
    monkeypatch.setattr(step13, "datetime", types.SimpleNamespace(date=type("D", (date,), {
        "today": classmethod(lambda cls: cls(2027, 1, 15))})))
    monkeypatch.setattr(sys, "argv", ["13", "--sample", MALE])
    step13.main()

    snap = json.loads((chain_repo / "data/snapshots" / MALE / "2027-01-15.json").read_text(encoding="utf-8"))
    v = snap["variants"]["1-1050-A-G"]
    assert (v["class"], v["gene"], v["zygosity"]) == ("Pathogenic", "GENEAR", "heterozygous")
    assert (v["qc_tier"], v["artifact_flag"]) == ("HIGH", "OK")  # joined from Step 5's enriched TSV
    assert list(snap["lof_rescues"]) == ["1-3050-G-A"]  # Step 5's novel LoF list
    assert snap["medication_card"]  # Step 7's pgx_medication_card.tsv
    assert (_reports(chain_repo, MALE) / "changes_since_last_run.md").exists()
