"""F-16 (D-17): ClinVar's newer risk-allele terms reach the risk table; Uncertain_risk_allele stays out.

Synthetic CLNSIG strings and made-up genes and positions only.
"""

from __future__ import annotations

import importlib.util
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from lib.genomics import CLINVAR_RISK_TERMS, classify_clnsig


def _load_step7():
    spec = importlib.util.spec_from_file_location("step7_f16_under_test", SCRIPT_DIR / "07_deep_analysis.py")
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


step7 = _load_step7()


@pytest.mark.parametrize("clnsig", [
    "Established_risk_allele",
    "Likely_risk_allele",
    "Benign|Likely_risk_allele",
    "Uncertain_significance|Established_risk_allele",
])
def test_new_risk_terms_are_risk_or_drug(clnsig: str) -> None:
    assert classify_clnsig(clnsig) == "RISK_OR_DRUG"


@pytest.mark.parametrize("clnsig", ["Uncertain_risk_allele", "Benign|Uncertain_risk_allele"])
def test_uncertain_risk_allele_is_left_out(clnsig: str) -> None:
    assert classify_clnsig(clnsig) is None


def test_no_risk_term_is_a_substring_of_uncertain_risk_allele() -> None:
    assert not any(t in "uncertain_risk_allele" for t in CLINVAR_RISK_TERMS)


@pytest.mark.parametrize("clnsig", [
    "Pathogenic|Established_risk_allele",
    "Likely_pathogenic|Likely_risk_allele",
    "Pathogenic/Likely_pathogenic|Uncertain_risk_allele",
])
def test_pathogenic_still_wins_over_risk_terms(clnsig: str) -> None:
    assert classify_clnsig(clnsig) == "PLP"


def test_conflicting_plp_unchanged_by_risk_terms() -> None:
    assert classify_clnsig("Conflicting_classifications_of_pathogenicity|Likely_risk_allele",
                           "Pathogenic(2)|Uncertain_significance(1)") == "CONFLICTING_PLP"
    # Without a P/LP submission it falls through to the risk term
    assert classify_clnsig("Conflicting_classifications_of_pathogenicity|Likely_risk_allele",
                           "Benign(2)|Uncertain_significance(1)") == "RISK_OR_DRUG"


def test_old_terms_still_classified() -> None:
    for clnsig in ("risk_factor", "protective", "association", "drug_response", "Benign|protective"):
        assert classify_clnsig(clnsig) == "RISK_OR_DRUG"


def test_step7_risk_table_takes_new_terms(tmp_path: Path) -> None:
    tsv = tmp_path / "risk.tsv"
    pd.DataFrame([
        {"gene": "GENEA", "clnsig": "Established_risk_allele", "clinvar_stars": "3"},
        {"gene": "GENEB", "clnsig": "Likely_risk_allele", "clinvar_stars": "1"},
        {"gene": "GENEC", "clnsig": "Uncertain_risk_allele", "clinvar_stars": "2"},
        {"gene": "GENED", "clnsig": "risk_factor", "clinvar_stars": "2"},
        {"gene": "GENEE", "clnsig": "drug_response|Likely_risk_allele", "clinvar_stars": "1"},
    ]).to_csv(tsv, sep="\t", index=False)
    drug, risk = step7.summarize_risk_and_drug(tsv)
    assert list(risk["gene"]) == ["GENEA", "GENED", "GENEB"]
    assert list(drug["gene"]) == ["GENEE"]


def _subset_awk_program() -> str:
    text = (SCRIPT_DIR / "setup_references.sh").read_text(encoding="utf-8")
    m = re.search(r"awk '(/\^#/ \|\| \$8 ~ /[^']+/)'", text)
    assert m, "clinical-subset awk not found in setup_references.sh"
    return m.group(1)


def test_subset_awk_pattern_covers_old_and_new_terms() -> None:
    prog = _subset_awk_program()
    for term in ("Pathogenic", "pathogenic", "Conflicting", "drug_response", "risk_factor", "protective",
                 "association", "Established_risk_allele", "Likely_risk_allele"):
        assert term in prog


@pytest.mark.skipif(shutil.which("awk") is None, reason="needs awk")
def test_subset_awk_keeps_old_records_and_new_terms(tmp_path: Path) -> None:
    rows = {
        "p": "CLNSIG=Pathogenic", "lp": "CLNSIG=Likely_pathogenic", "conf": "CLNSIG=Conflicting_classifications_of_pathogenicity",
        "drug": "CLNSIG=drug_response", "rf": "CLNSIG=risk_factor", "prot": "CLNSIG=protective",
        "assoc": "CLNSIG=association", "est": "CLNSIG=Established_risk_allele", "lik": "CLNSIG=Likely_risk_allele",
        "unc": "CLNSIG=Uncertain_risk_allele", "ben": "CLNSIG=Benign", "vus": "CLNSIG=Uncertain_significance",
    }
    lines = ["##fileformat=VCFv4.2", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"]
    for i, (name, info) in enumerate(rows.items(), start=1):
        lines.append(f"1\t{1000 + i}\t{name}\tA\tG\t.\t.\t{info};GENEINFO=GENEX:1")
    vcf = tmp_path / "in.vcf"
    vcf.write_text("\n".join(lines) + "\n", encoding="utf-8")
    out = subprocess.run(["awk", _subset_awk_program(), str(vcf)], capture_output=True, text=True, check=True).stdout
    kept = [ln.split("\t")[2] for ln in out.splitlines() if not ln.startswith("#")]
    assert kept == ["p", "lp", "conf", "drug", "rf", "prot", "assoc", "est", "lik"]
    assert sum(ln.startswith("#") for ln in out.splitlines()) == 2
