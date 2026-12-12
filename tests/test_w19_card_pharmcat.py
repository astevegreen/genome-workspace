"""W-19: Step 11 re-renders the medication card with a "PharmCAT" column from its cross-check.

Synthetic data only: sample_a, reference markers everywhere, made-up PharmCAT calls. PharmCAT itself never runs.
"""

from __future__ import annotations

import importlib.util
import subprocess
import sys
from pathlib import Path
from typing import Any

import pandas as pd
import pytest

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from lib.pgx import (  # noqa: E402
    PHARMCAT_ONLY_GENES,
    PHARMCAT_ONLY_NOT_RUN,
    interpret_pgx_profile,
    render_pgx_medication_card,
)
from lib.pharmcat import CARD_PHARMCAT_LABEL, STATUS_ORDER, card_pharmcat_labels  # noqa: E402

_spec = importlib.util.spec_from_file_location("step11_w19_under_test", SCRIPT_DIR / "11_pharmcat_crosscheck.py")
assert _spec and _spec.loader
step11 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(step11)

LABEL = "sample_a"
RUN_DATE = "2000-01-02"
HEADER = "| Status | Gene | Diplotype / Genotype | Predicted Phenotype | Key Affected Medications | CPIC Guidance Summary |"
RSIDS = (
    "rs4244285", "rs4986893", "rs28399504", "rs12248560", "rs4149056", "rs1799853", "rs1057910", "rs9923231",
    "rs2108622", "rs3918290", "rs55886062", "rs67376798", "rs75017182", "rs1800462", "rs1800460", "rs1142345",
    "rs116855232", "rs776746", "rs3745274", "rs4148323", "rs1803274", "rs1799807", "rs3892097",
)
# Header of PharmCAT's calls-only TSV (rows: _pc_tsv)
PC_HEADER = "Gene\tSource Diplotype\tPhenotype\tActivity Score\tMissing positions\n"


def _body(md: str) -> str:
    """The card from section 2 on: below the W-24c header (which names the PharmCAT version) and section 1b
    (F-08, genes only PharmCAT calls, which names PharmCAT by design; see _section_1b)."""
    return md[md.index("\n## 2. "):]


def _section_1b(md: str) -> dict[str, str]:
    """{gene: PharmCAT phenotype cell} from section 1b."""
    part = md.split("## 1b. ", 1)[1].split("## 2.", 1)[0]
    return {line.split("|")[1].strip().strip("*"): line.split("|")[2].strip()
            for line in part.splitlines() if line.startswith("| **")}


def _entries() -> list[dict[str, Any]]:
    """A realistic card: every marker reference, plus Cyrius CYP2D6, T1K HLA and an undecided UGT1A1 TA count."""
    markers = [{"rsid": rs, "status": "REF_CONFIRMED", "gt": "0/0 (REF)", "ab": None, "dp": 30} for rs in RSIDS]
    return interpret_pgx_profile(
        markers,
        cyrius_cyp2d6={"status": "OK", "genotype": "*1/*2", "filter": "PASS"},
        sex="F",
        hla={"status": "OK", "genotypes": {"HLA-A": ["HLA-A*02:01", "HLA-A*03:01"], "HLA-B": ["HLA-B*07:02"]},
             "qualities": {}},
        ugt1a1_ta={"status": "UNCERTAIN", "alleles": None, "spanning_fragments": 14, "counts": {6: 12, 7: 2}},
    )


def _write_card_like_step7(rep: Path, entries: list[dict[str, Any]]) -> str:
    """Exactly what scripts/07_deep_analysis.py writes for the card."""
    md = render_pgx_medication_card(LABEL, {"run_date": RUN_DATE, "clinvar_date": "x"}, entries)
    (rep / "pgx_medication_card.md").write_text(md, encoding="utf-8")
    pd.DataFrame(entries).to_csv(rep / "pgx_medication_card.tsv", sep="\t", index=False)
    return md


def _strip_pharmcat_column(md: str) -> str:
    """Drop the last cell of every section 2 table row (header, rule and gene rows), and put section 1b's phenotype
    cells back to their text before PharmCAT ran (tests check section 1b itself with _section_1b)."""
    out = []
    section = ""
    for line in md.splitlines(keepends=True):
        if line.startswith("## "):
            section = line.split(" ", 2)[1]
        if section == "2." and line.startswith("|") and (
            HEADER in line or line.startswith("|---") or line.startswith("| **")
        ):
            body = line.rstrip("\n")
            line = body[: body.rstrip(" |").rfind("|") + 1] + "\n"
        elif section == "1b." and line.startswith("| **"):
            cells = line.rstrip("\n").split("|")
            cells[2] = f" {PHARMCAT_ONLY_NOT_RUN} "
            line = "|".join(cells) + "\n"
        out.append(line)
    return "".join(out)


def _table_rows(md: str) -> dict[str, str]:
    """{gene: PharmCAT cell} from the section 2 table."""
    table = md.split("## 2. CPIC guideline genes (plus BCHE, which has no CPIC guideline)", 1)[1].split("## 3.", 1)[0]
    rows = {}
    for line in table.splitlines():
        if line.startswith("| **"):
            cells = [c.strip() for c in line.strip().strip("|").split("|")]
            rows[cells[1].strip("*")] = cells[-1]
    return rows


# --------------------------------------------------------------------------- label mapping


def test_every_card_status_maps_to_one_of_three_labels() -> None:
    assert set(CARD_PHARMCAT_LABEL) == set(STATUS_ORDER) - {"PHARMCAT_ONLY"}
    assert set(CARD_PHARMCAT_LABEL.values()) == {"agrees", "disagrees: see cross-check", "not called"}
    rows = [
        {"gene": "G1", "status": "AGREE"}, {"gene": "G2", "status": "DISAGREE"},
        {"gene": "G3", "status": "DIPLOTYPE_DIFFERS"}, {"gene": "G4", "status": "CARD_INCOMPLETE"},
        {"gene": "G5", "status": "PHARMCAT_NO_CALL"}, {"gene": "G6", "status": "CARD_ONLY"},
        {"gene": "G7", "status": "PHARMCAT_ONLY"},
    ]
    assert card_pharmcat_labels(rows) == {
        "G1": "agrees", "G2": "disagrees: see cross-check", "G3": "disagrees: see cross-check",
        "G4": "not called", "G5": "not called", "G6": "not called",
    }


def test_render_without_labels_is_unchanged_and_with_labels_adds_last_column() -> None:
    entries = _entries()
    plain = render_pgx_medication_card(LABEL, {"run_date": RUN_DATE}, entries)
    # the W-24c header names the PharmCAT version; the body below it must not mention PharmCAT
    assert "PharmCAT" not in _body(plain) and f"{HEADER}\n|---|---|---|---|---|---|\n" in plain
    flagged = render_pgx_medication_card(LABEL, {"run_date": RUN_DATE}, entries, pharmcat={"CYP2C19": "agrees"})
    assert f"{HEADER} PharmCAT |\n|---|---|---|---|---|---|---|\n" in flagged
    cells = _table_rows(flagged)
    assert cells["CYP2C19"] == "agrees"
    assert {g for g, c in cells.items() if c != "agrees"} == {e["gene"] for e in entries} - {"CYP2C19"}
    assert all(c in ("agrees", "not called") for c in cells.values())
    assert _strip_pharmcat_column(flagged) == plain
    # labels alone (no section 1b phenotypes) leave section 1b as it was before PharmCAT ran
    assert set(_section_1b(flagged).values()) == {PHARMCAT_ONLY_NOT_RUN}


# --------------------------------------------------------------------------- re-render fidelity


def test_refresh_reproduces_the_step7_card_apart_from_the_column(tmp_path: Path) -> None:
    entries = _entries()
    original = _write_card_like_step7(tmp_path, entries)
    tsv_before = (tmp_path / "pgx_medication_card.tsv").read_bytes()
    genes = [e["gene"] for e in entries]
    rows = [{"gene": g, "status": "AGREE"} for g in genes]
    rows[0]["status"] = "DISAGREE"

    assert step11.refresh_card(LABEL, tmp_path, rows)
    flagged = (tmp_path / "pgx_medication_card.md").read_text(encoding="utf-8")
    assert flagged != original and _strip_pharmcat_column(flagged) == original
    # section 1b: every gene "PharmCAT not run" on Step 7's card; PharmCAT ran without them here, so "not called"
    assert _section_1b(original) == dict.fromkeys(PHARMCAT_ONLY_GENES, PHARMCAT_ONLY_NOT_RUN)
    assert _section_1b(flagged) == dict.fromkeys(PHARMCAT_ONLY_GENES, "not called")
    assert f"**Generated:** {RUN_DATE} |" in flagged
    assert _table_rows(flagged)[genes[0]] == "disagrees: see cross-check"
    assert (tmp_path / "pgx_medication_card.tsv").read_bytes() == tsv_before

    # a second run reads its own output's Generated line; rows=None goes back to Step 7's card byte for byte
    assert step11.refresh_card(LABEL, tmp_path, rows)
    assert (tmp_path / "pgx_medication_card.md").read_text(encoding="utf-8") == flagged
    assert step11.refresh_card(LABEL, tmp_path, None)
    assert (tmp_path / "pgx_medication_card.md").read_text(encoding="utf-8") == original


def test_refresh_keeps_literal_none_and_na_text(tmp_path: Path) -> None:
    entries = [{"gene": "GENEA", "tier": "NORMAL", "diplotype": "NA", "phenotype": "Synthetic", "drugs": "Drug X",
                "guidance": "None"}]
    original = _write_card_like_step7(tmp_path, entries)
    assert step11.refresh_card(LABEL, tmp_path, None)
    assert (tmp_path / "pgx_medication_card.md").read_text(encoding="utf-8") == original


@pytest.mark.parametrize("damage", ["no_md", "no_generated_line", "tsv_lacks_column"])
def test_refresh_leaves_the_card_alone_when_inputs_are_not_recoverable(tmp_path: Path, damage: str, capsys) -> None:
    entries = _entries()
    _write_card_like_step7(tmp_path, entries)
    md_path, tsv_path = tmp_path / "pgx_medication_card.md", tmp_path / "pgx_medication_card.tsv"
    if damage == "no_md":
        md_path.unlink()
    elif damage == "no_generated_line":
        md_path.write_text("# hand-edited card\n", encoding="utf-8")
    else:
        pd.DataFrame(entries).drop(columns=["guidance"]).to_csv(tsv_path, sep="\t", index=False)
    before = md_path.read_bytes() if md_path.exists() else None
    assert not step11.refresh_card(LABEL, tmp_path, [{"gene": "CYP2C19", "status": "DISAGREE"}])
    assert (md_path.read_bytes() if md_path.exists() else None) == before
    assert "Medication card not updated" in capsys.readouterr().out


# --------------------------------------------------------------------------- Step 11 end to end


@pytest.fixture
def run11(tmp_path, monkeypatch):
    """Step 11 against a fabricated repo; PharmCAT's calls TSV comes from state["pc_tsv"]."""
    monkeypatch.setattr(step11, "REPO_ROOT", tmp_path)
    proc = tmp_path / "data" / "processed" / LABEL
    rep = tmp_path / "results" / "reports" / LABEL
    for name in ("snp_indel.genome.vcf.gz", "snp_indel.variants.norm.vcf.gz"):
        (proc / name).parent.mkdir(parents=True, exist_ok=True)
        (proc / name).write_bytes(b"x")
    rep.mkdir(parents=True)
    entries = _entries()
    state: dict[str, Any] = {"rep": rep, "entries": entries, "md": _write_card_like_step7(rep, entries),
                             "returncode": 0}
    positions = tmp_path / "tools" / "pharmcat_positions_9.9.9.vcf.bgz"
    positions.parent.mkdir(parents=True)
    positions.write_bytes(b"x")
    monkeypatch.setattr(step11, "find_pharmcat", lambda: ("/fake/pharmcat_pipeline", positions))

    def fake_input(variants, gvcf, pos, out, min_dp, male):
        out.write_bytes(b"x")
        return {"variant_records": 1, "reference_fills": 1}

    def fake_run(cmd, capture_output, text, cwd):
        out_dir = Path(cmd[cmd.index("-o") + 1])
        out_dir.mkdir(parents=True)
        if state["returncode"] == 0:
            (out_dir / f"{LABEL}.report.tsv").write_text(state["pc_tsv"], encoding="utf-8")
        return subprocess.CompletedProcess(cmd, state["returncode"], stdout="PharmCAT version: 9.9.9\n", stderr="")

    monkeypatch.setattr(step11, "write_pharmcat_input", fake_input)
    monkeypatch.setattr(step11, "describe_input_at", lambda vcf: "synthetic input")
    monkeypatch.setattr(step11.subprocess, "run", fake_run)
    return state


def _main(monkeypatch) -> int:
    monkeypatch.setattr(sys, "argv", ["step11", "--sample", LABEL])
    try:
        step11.main()
    except SystemExit as exc:
        return exc.code if isinstance(exc.code, int) else 1
    return 0


def _pc_tsv(entries: list[dict[str, Any]]) -> str:
    """CYP2C19 called with another phenotype class than the card (DISAGREE); SLCO1B1 called as the card has it."""
    card = {e["gene"]: e for e in entries}
    lines = [
        "CYP2C19\t*2/*2\tPoor Metabolizer\t\tno",
        f"SLCO1B1\t{card['SLCO1B1']['diplotype']}\t{card['SLCO1B1']['phenotype']}\t\tno",
        "GENEZ\t*1/*1\tNormal Metabolizer\t\tno",
    ]
    return PC_HEADER + "\n".join(lines) + "\n"


def test_step11_flags_a_disagreeing_gene_on_the_card(run11, monkeypatch) -> None:
    run11["pc_tsv"] = _pc_tsv(run11["entries"])
    tsv_before = (run11["rep"] / "pgx_medication_card.tsv").read_bytes()
    assert _main(monkeypatch) == 0

    status = dict(pd.read_csv(run11["rep"] / "pharmcat_crosscheck.tsv", sep="\t", dtype=str)[["gene", "status"]].values)
    assert status["CYP2C19"] == "DISAGREE" and status["SLCO1B1"] == "AGREE" and status["GENEZ"] == "PHARMCAT_ONLY"

    md = (run11["rep"] / "pgx_medication_card.md").read_text(encoding="utf-8")
    cells = _table_rows(md)
    assert cells["CYP2C19"] == "disagrees: see cross-check"
    assert cells["SLCO1B1"] == "agrees"
    assert cells["CYP2D6"] == "not called"  # on the card, absent from PharmCAT's output: CARD_ONLY
    assert "GENEZ" not in cells and "GENEZ" not in md  # PharmCAT-only genes are not added to the card
    assert _strip_pharmcat_column(md) == run11["md"]
    # PharmCAT's output named none of the section 1b genes, so after a successful run they read "not called"
    assert _section_1b(md) == dict.fromkeys(PHARMCAT_ONLY_GENES, "not called")
    assert (run11["rep"] / "pgx_medication_card.tsv").read_bytes() == tsv_before


def test_step11_skipped_leaves_the_card_without_the_column(run11, monkeypatch, capsys) -> None:
    monkeypatch.setattr(step11, "find_pharmcat", lambda: (None, None))
    assert _main(monkeypatch) == 0
    assert "PharmCAT not installed" in capsys.readouterr().out
    md = (run11["rep"] / "pgx_medication_card.md").read_text(encoding="utf-8")
    assert md == run11["md"] and "PharmCAT" not in _body(md)


def test_step11_failure_takes_an_earlier_column_off_the_card(run11, monkeypatch) -> None:
    run11["pc_tsv"] = _pc_tsv(run11["entries"])
    assert _main(monkeypatch) == 0
    assert "disagrees: see cross-check" in (run11["rep"] / "pgx_medication_card.md").read_text(encoding="utf-8")
    run11["returncode"] = 1  # the next run fails: its cross-check is set aside, so the card drops the column
    assert _main(monkeypatch) == 1
    assert (run11["rep"] / "pgx_medication_card.md").read_text(encoding="utf-8") == run11["md"]
    assert (run11["rep"] / "pharmcat_crosscheck.tsv.stale").exists()
