"""F-12 (D-13): T1K's secondary alleles (genotype.tsv column 9) are read, and an HLA-B27 allele found only there
reads "possible (T1K secondary call; confirm clinically)".

All allele calls, abundances and qualities below are synthetic.
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path
from typing import Any

import pytest

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from lib.hla_traits import SECONDARY_ONLY, hla_secondary, interpret_hla_associations  # noqa: E402

# Column 9 as T1K writes it: empty when there are none, else '|'-separated 'allele[,tie...];abundance;quality'
PAYLOADS = {
    "secondary_b27": (
        "HLA-A\t2\tHLA-A*01:01\t80.0\t60\tHLA-A*02:01\t70.0\t60\t\n"
        "HLA-B\t2\tHLA-B*07:02\t60.0\t40\tHLA-B*44:02\t55.0\t38\tHLA-B*27:05;18.5;8|HLA-B*07:10,HLA-B*07:11;9.0;4\n"
    ),
    "secondary_low_q": "HLA-B\t2\tHLA-B*07:02\t60.0\t40\tHLA-B*44:02\t55.0\t38\tHLA-B*27:05;3.0;0\n",
    "secondary_dot": "HLA-B\t1\tHLA-B*07:02\t60.0\t40\t.\t0\t-1\t.\n",
    "old_eight_columns": "HLA-B\t2\tHLA-B*07:02\t60.0\t40\tHLA-B*44:02\t55.0\t38\n",
}


@pytest.fixture(scope="module")
def step10():
    spec = importlib.util.spec_from_file_location("step10_f12_mod", SCRIPT_DIR / "10_bam_blind_spots.py")
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _typed(step10, tmp_path: Path, key: str) -> dict[str, Any]:
    tsv = tmp_path / f"{key}_genotype.tsv"
    tsv.write_text(PAYLOADS[key], encoding="utf-8")
    return step10.t1k_result(tsv)


def _b27(hla: dict[str, Any]) -> dict[str, Any]:
    return interpret_hla_associations(hla)[1]


def _hla(b_calls: list[str], secondary: list[str] | None = None) -> dict[str, Any]:
    return {
        "status": "OK",
        "genotypes": {"HLA-B": b_calls, "HLA-DQA1": [], "HLA-DQB1": []},
        "qualities": {},
        "dropped": {},
        "secondary": {"HLA-B": secondary or []},
    }


def test_parse_reads_column_9(step10, tmp_path):
    res = _typed(step10, tmp_path, "secondary_b27")
    assert res["secondary"] == {"HLA-B": ["HLA-B*27:05", "HLA-B*07:10,HLA-B*07:11"]}
    assert res["genotypes"]["HLA-B"] == ["HLA-B*07:02", "HLA-B*44:02"]  # primary calls unchanged
    rows = {r["gene"]: r for r in res["rows"]}
    assert rows["HLA-A"]["secondary"] == ""
    assert rows["HLA-B"]["secondary"].startswith("HLA-B*27:05;")


@pytest.mark.parametrize("key", ["secondary_low_q", "secondary_dot", "old_eight_columns"])
def test_parse_no_usable_secondary(step10, tmp_path, key):
    assert _typed(step10, tmp_path, key)["secondary"] == {}


def test_b27_secondary_only_reads_possible(step10, tmp_path):
    entry = _b27(_typed(step10, tmp_path, "secondary_b27"))
    assert entry["result"] == SECONDARY_ONLY == "possible (T1K secondary call; confirm clinically)"
    assert entry["tier"] == "INCOMPLETE"
    assert "B*27:05" in entry["meaning"]


def test_b27_absent_from_both_keeps_negative():
    entry = _b27(_hla(["HLA-B*07:02", "HLA-B*44:02"], ["HLA-B*07:10"]))
    assert (entry["tier"], entry["result"]) == ("ABSENT", "HLA-B27 negative")


def test_b27_primary_keeps_todays_result():
    with_secondary = _b27(_hla(["HLA-B*27:05", "HLA-B*44:02"], ["HLA-B*27:02"]))
    without = _b27(_hla(["HLA-B*27:05", "HLA-B*44:02"]))
    assert with_secondary == without
    assert without["result"] == "HLA-B27 positive: B*27:05"


def test_b27_low_association_or_null_secondary_is_not_counted():
    assert _b27(_hla(["HLA-B*07:02", "HLA-B*44:02"], ["HLA-B*27:06,HLA-B*27:09"]))["tier"] == "ABSENT"
    assert _b27(_hla(["HLA-B*07:02", "HLA-B*44:02"], ["HLA-B*27:05N"]))["tier"] == "ABSENT"


def test_saved_result_without_secondary_reads_as_before():
    hla = _hla(["HLA-B*07:02", "HLA-B*44:02"])
    del hla["secondary"]
    assert hla_secondary(hla, "HLA-B") == set()
    assert _b27(hla)["result"] == "HLA-B27 negative"


def test_secondary_already_called_is_not_secondary_only():
    assert hla_secondary(_hla(["HLA-B*27:05", "HLA-B*44:02"], ["HLA-B*27:05"]), "HLA-B") == set()
