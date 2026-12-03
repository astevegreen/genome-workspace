"""Unit tests for Step 9 (scripts/09_polygenic_risk.py) on small synthetic scoring files and VCFs.

Every genotype, weight, position and population value here is made up; plink2 is replaced by fakes.
"""

from __future__ import annotations

import gzip
import importlib.util
import io
import json
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd
import pysam
import pytest

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))


def _load_prs_module():
    spec = importlib.util.spec_from_file_location("step09_polygenic_risk", SCRIPT_DIR / "09_polygenic_risk.py")
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


prs = _load_prs_module()

SYNTH_PANEL = [
    ("PGSA", "Trait A", "Cat One", "Both", "synthetic score A"),
    ("PGSB", "Trait B", "Cat Two", "Female", "synthetic score B"),
]


def _write_vcf(path: Path, body: list[str], contigs: tuple[str, ...] = ("1", "2")) -> Path:
    head = [
        "##fileformat=VCFv4.2",
        '##FILTER=<ID=PASS,Description="All filters passed">',
        '##FILTER=<ID=LowQual,Description="Low quality">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        *[f"##contig=<ID={c},length=100000>" for c in contigs],
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
    ]
    raw = path.with_suffix("")
    raw.write_text("\n".join(head + body) + "\n", encoding="utf-8")
    pysam.tabix_compress(str(raw), str(path), force=True)
    pysam.tabix_index(str(path), preset="vcf", force=True)
    return path


def _vcf_line(chrom: str, pos: int, ref: str, alt: str, gt: str, flt: str = "PASS") -> str:
    return f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t50\t{flt}\t.\tGT\t{gt}"


def _write_gz(path: Path, lines: list[str]) -> Path:
    with gzip.open(path, "wt", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    return path


def _population(scores: list[float]) -> dict:
    s = sorted(scores)
    mean = sum(s) / len(s)
    return {"n": len(s), "mean": mean, "sd": 1.0, "sorted_scores": s}


# --------------------------------------------------------------------------- weight orientation


@pytest.mark.parametrize(
    ("eff", "oth", "ref", "alt"),
    [("G", "A", "A", "G"), ("G", "", "A", "G"), ("A", "G", "A", "G"), ("A", "", "A", "G")],
)
def test_orient_weight_preserves_score_for_every_dosage(eff: str, oth: str, ref: str, alt: str) -> None:
    w = 0.37
    alt_w, offset = prs.orient_weight_to_alt(eff, oth, w, ref, alt)
    for alt_dosage in (0, 1, 2):
        eff_dosage = alt_dosage if eff == alt else 2 - alt_dosage
        assert eff_dosage * w == pytest.approx(offset + alt_dosage * alt_w)


def test_orient_weight_effect_alt_and_effect_ref() -> None:
    assert prs.orient_weight_to_alt("G", "A", 0.5, "A", "G") == (0.5, 0.0)
    assert prs.orient_weight_to_alt("A", "G", 0.5, "A", "G") == (-0.5, 1.0)


@pytest.mark.parametrize(
    ("eff", "oth"),
    [("C", "A"), ("G", "T"), ("A", "C"), ("T", "")],
)
def test_orient_weight_rejects_incompatible_alleles(eff: str, oth: str) -> None:
    assert prs.orient_weight_to_alt(eff, oth, 1.0, "A", "G") is None


# --------------------------------------------------------------------------- scoring-file streaming


def test_stream_pgs_filters_and_buckets_by_chromosome(tmp_path: Path) -> None:
    score = _write_gz(tmp_path / "PGSX_hmPOS_GRCh38.txt.gz", [
        "###PGS CATALOG SCORING FILE (synthetic)",
        "#genome_build=GRCh38",
        "rsID\tchr_name\tchr_position\teffect_allele\tother_allele\teffect_weight\thm_chr\thm_pos\thm_inferOtherAllele",
        "rs1\t1\t90\tg\ta\t0.25\t1\t100\t",          # kept; lower-case alleles upper-cased; hm_pos wins
        "rs2\t1\t190\tC\t\t-0.125\tchr1\t200\tT",    # other allele from hm_inferOtherAllele, chr prefix stripped
        "rs3\tX\t300\tA\tG\t0.3\tX\t300\t",          # not autosomal
        "rs4\t1\t400\tAT\tA\t0.3\t1\t400\t",         # indel effect allele
        "rs5\t1\t500\tA\tG\t0\t1\t500\t",            # zero weight
        "rs6\t1\t600\tA\tG\tnan\t1\t600\t",          # NaN weight
        "rs7\t1\t700\tA\tG\tabc\t1\t700\t",          # unparsable weight
        "rs8\t1\t\tA\tG\t0.3\t1\t\t",                # no position
        "rs9\t1\t900\tA\tGT\t0.3\t1\t900\tGT",       # indel other allele (also the inferred one)
        "rs10\t3\t1000\tT\tC\t1e-3\t3\t1000\t",      # second chromosome
        "short\trow",                                 # truncated row
    ])
    buckets: dict[str, io.StringIO] = defaultdict(io.StringIO)
    n = prs._stream_pgs_to_chrom_buckets(score, 4, buckets)
    assert n == 3
    assert buckets["1"].getvalue().splitlines() == ["100\t4\tG\tA\t0.25", "200\t4\tC\tT\t-0.125"]
    assert buckets["3"].getvalue().splitlines() == ["1000\t4\tT\tC\t0.001"]
    assert "X" not in buckets


def test_stream_pgs_skips_rows_whose_other_allele_is_an_indel(tmp_path: Path) -> None:
    score = _write_gz(tmp_path / "s.txt.gz", [
        "chr_name\tchr_position\teffect_allele\tother_allele\teffect_weight\thm_chr\thm_pos\thm_inferOtherAllele",
        "1\t900\tA\tGT\t0.3\t1\t900\t",
    ])
    assert prs._stream_pgs_to_chrom_buckets(score, 0, defaultdict(io.StringIO)) == 0


def test_stream_pgs_falls_back_to_unharmonized_columns(tmp_path: Path) -> None:
    score = _write_gz(tmp_path / "s.txt.gz", [
        "chr_name\tchr_position\teffect_allele\tother_allele\teffect_weight",
        "5\t123\tT\tC\t0.5",
    ])
    buckets: dict[str, io.StringIO] = defaultdict(io.StringIO)
    assert prs._stream_pgs_to_chrom_buckets(score, 0, buckets) == 1
    assert buckets["5"].getvalue() == "123\t0\tT\tC\t0.5\n"


def test_stream_pgs_missing_columns_and_empty_file(tmp_path: Path) -> None:
    bad = _write_gz(tmp_path / "bad.txt.gz", ["chr_name\tchr_position\teffect_allele", "1\t10\tA"])
    with pytest.raises(ValueError, match="Missing required PGS columns"):
        prs._stream_pgs_to_chrom_buckets(bad, 0, defaultdict(io.StringIO))
    empty = _write_gz(tmp_path / "empty.txt.gz", ["#only comments"])
    assert prs._stream_pgs_to_chrom_buckets(empty, 0, defaultdict(io.StringIO)) == 0


# --------------------------------------------------------------------------- 1000G sample table


def test_load_psam_superpops(tmp_path: Path) -> None:
    psam = tmp_path / "ref.psam"
    psam.write_text("#IID\tSEX\tSuperPop\tPopulation\nS1\t1\tEUR\tP1\nS2\t2\tAFR\tP2\nshort\n", encoding="utf-8")
    assert prs._load_psam_superpops(psam) == {"S1": "EUR", "S2": "AFR"}

    alt = tmp_path / "alt.psam"
    alt.write_text("#FID\tIID\tSuper_Pop\nF1\tS3\tEAS\n", encoding="utf-8")
    assert prs._load_psam_superpops(alt) == {"S3": "EAS"}

    missing = tmp_path / "missing.psam"
    missing.write_text("#IID\tSEX\nS1\t1\n", encoding="utf-8")
    with pytest.raises(ValueError, match="SuperPop column not found"):
        prs._load_psam_superpops(missing)


# --------------------------------------------------------------------------- percentile & tier


def test_compute_empirical_percentile() -> None:
    ref = [1.0, 2.0, 3.0, 4.0]
    assert prs.compute_empirical_percentile(0.0, ref) == 0.0
    assert prs.compute_empirical_percentile(10.0, ref) == 100.0
    assert prs.compute_empirical_percentile(2.5, ref) == 50.0
    assert prs.compute_empirical_percentile(2.0, ref) == 37.5  # mid-rank of a tie with one reference value
    assert prs.compute_empirical_percentile(2.0, [2.0, 2.0, 2.0, 2.0]) == 50.0
    assert prs.compute_empirical_percentile(1.23, []) == 50.0


@pytest.mark.parametrize(
    ("pct", "tier"),
    [
        (99.9, "High (>=95th)"),
        (95.0, "High (>=95th)"),
        (94.9, "Moderately Elevated (80th-94th)"),
        (80.0, "Moderately Elevated (80th-94th)"),
        (79.9, "Average (21st-79th)"),
        (20.1, "Average (21st-79th)"),
        (20.0, "Low (<=20th)"),
        (0.0, "Low (<=20th)"),
    ],
)
def test_risk_tier_boundaries(pct: float, tier: str) -> None:
    assert prs.risk_tier_from_percentile(pct) == tier


# --------------------------------------------------------------------------- personal scoring


def test_score_personal_wgs_sums_alt_dosages_plus_offset(tmp_path: Path) -> None:
    vcf = _write_vcf(tmp_path / "s.vcf.gz", [
        _vcf_line("1", 100, "A", "G", "0/1"),
        _vcf_line("1", 200, "C", "T", "1/1"),
        _vcf_line("1", 300, "G", "A", "1/1", flt="LowQual"),  # filtered: counts as no ALT
        _vcf_line("2", 500, "A", "G,C", "1/2"),              # multi-allelic: one copy of C
        _vcf_line("2", 600, "A", "AT", "1/1"),               # insertion: never matches a SNP
    ])
    combined = tmp_path / "combined.tsv"
    combined.write_text(
        "ID\tALT\tPGSA\tPGSB\n"
        "1:100:A:G\tG\t0.5\t0\n"
        "1:200:C:T\tT\t0.2\t-0.1\n"
        "1:300:G:A\tA\t1\t0\n"
        "1:400:T:C\tC\t0.3\t0\n"
        "2:500:A:C\tC\t0\t0.7\n"
        "2:600:A:T\tT\t9\t0\n",
        encoding="utf-8",
    )
    dists = {"scores": {"PGSA": {"ref_offset": 1.0}, "PGSB": {"ref_offset": -0.5}}}
    raw, hits = prs.score_personal_wgs(vcf, combined, dists)
    assert raw["PGSA"] == pytest.approx(1.0 + 0.5 * 1 + 0.2 * 2)
    assert raw["PGSB"] == pytest.approx(-0.5 - 0.1 * 2 + 0.7 * 1)
    assert hits == {"PGSA": 2, "PGSB": 2}


def test_score_personal_wgs_contig_absent_from_vcf(tmp_path: Path) -> None:
    vcf = _write_vcf(tmp_path / "s.vcf.gz", [_vcf_line("1", 100, "A", "G", "1/1")], contigs=("1",))
    combined = tmp_path / "combined.tsv"
    combined.write_text("ID\tALT\tPGSA\n1:100:A:G\tG\t0.5\n7:100:A:G\tG\t3\n", encoding="utf-8")
    raw, hits = prs.score_personal_wgs(vcf, combined, {"scores": {"PGSA": {"ref_offset": 0.25}}})
    assert raw == {"PGSA": pytest.approx(1.25)}
    assert hits == {"PGSA": 1}


# --------------------------------------------------------------------------- ancestry


def _aim_table(path: Path, rows: list[tuple[str, int, str, str, dict[str, float]]]) -> Path:
    recs = [{"id": f"{c}:{p}:{r}:{a}", "chrom": c, "pos": p, "ref": r, "alt": a, **afs} for c, p, r, a, afs in rows]
    pd.DataFrame(recs, columns=["id", "chrom", "pos", "ref", "alt", *prs.SUPERPOPS]).to_csv(path, sep="\t", index=False)
    return path


def test_estimate_superpopulation_picks_highest_likelihood(tmp_path: Path) -> None:
    eur_high = {"EUR": 0.9, "AFR": 0.1, "EAS": 0.1, "SAS": 0.1, "AMR": 0.1}
    positions = [100, 200, 300, 400, 500]
    vcf = _write_vcf(tmp_path / "s.vcf.gz", [_vcf_line("1", p, "A", "G", "1/1") for p in positions], contigs=("1",))
    aims = _aim_table(
        tmp_path / "aims.tsv",
        [("1", p, "A", "G", eur_high) for p in positions] + [("7", 100, "A", "G", eur_high)],  # contig 7 not in VCF
    )
    res = prs.estimate_superpopulation(vcf, aims)
    assert res["inferred_superpop"] == "EUR"
    assert res["n_markers"] == 5
    assert list(res["log_likelihoods"])[0] == "EUR"
    assert len(res["log_likelihoods"]) == 5


def test_estimate_superpopulation_absent_records_count_as_hom_ref(tmp_path: Path) -> None:
    afr_low = {"EUR": 0.9, "AFR": 0.02, "EAS": 0.9, "SAS": 0.9, "AMR": 0.9}
    vcf = _write_vcf(tmp_path / "s.vcf.gz", [_vcf_line("1", 50, "C", "T", "0/1")], contigs=("1",))
    aims = _aim_table(tmp_path / "aims.tsv", [("1", p, "A", "G", afr_low) for p in (100, 200, 300)])
    res = prs.estimate_superpopulation(vcf, aims)
    assert res["inferred_superpop"] == "AFR"
    assert res["n_markers"] == 3


def test_estimate_superpopulation_empty_marker_table(tmp_path: Path) -> None:
    aims = _aim_table(tmp_path / "aims.tsv", [])
    res = prs.estimate_superpopulation(tmp_path / "unused.vcf.gz", aims)
    assert res == {"inferred_superpop": "EUR", "n_markers": 0, "log_likelihoods": {}, "fallback": True}


# --------------------------------------------------------------------------- report rendering


def _row(**over) -> dict:
    row = {
        "category": "Cat One", "trait": "Trait A", "pgs_id": "PGSA", "n_matched_1000g": 1234, "match_pct": 61.7,
        "z_score": 0.5, "percentile": 50.0, "risk_tier": "Average (21st-79th)", "note": "synthetic",
    }
    row.update(over)
    return row


def test_render_prs_report_table_and_bolding() -> None:
    ancestry = {"inferred_superpop": "SAS", "n_markers": 42, "log_likelihoods": {"SAS": -10.0, "EUR": -1234.5}}
    md = prs.render_prs_report(
        "synthetic_sample",
        {"run_date": "2026-01-01"},
        ancestry,
        [_row(), _row(trait="Trait B", pgs_id="PGSB", percentile=96.0, z_score=-1.234, risk_tier="High (>=95th)")],
    )
    assert md.startswith("# Local Polygenic Risk Score (PRS) Report — Synthetic_Sample\n")
    assert "**Run Date:** 2026-01-01" in md
    assert "`SAS` (42 ancestry markers)" in md
    assert "| Cat One | Trait A | `PGSA` | 1,234 (61.7%) | +0.50 | 50.0% | Average (21st-79th) | synthetic |" in md
    assert "| **Trait B** | `PGSB` |" in md and "| -1.23 | **96.0%** | **High (>=95th)** |" in md
    assert "`SAS`=-10.0, `EUR`=-1,234.5" in md
    assert md.endswith("\n")


# --------------------------------------------------------------------------- end-to-end with patched paths


def _patch_paths(monkeypatch: pytest.MonkeyPatch, root: Path) -> Path:
    prs_dir = root / "data" / "reference" / "prs"
    monkeypatch.setattr(prs, "REPO_ROOT", root)
    monkeypatch.setattr(prs, "REFERENCE_DIR", root / "data" / "reference")
    monkeypatch.setattr(prs, "PRS_DIR", prs_dir)
    monkeypatch.setattr(prs, "KG_DIR", prs_dir / "1000g_hg38")
    monkeypatch.setattr(prs, "SCORES_DIR", prs_dir / "scores")
    monkeypatch.setattr(prs, "PREPARED_DIR", prs_dir / "prepared")
    monkeypatch.setattr(prs, "PGS_PANEL", SYNTH_PANEL)
    return prs_dir


def _synthetic_distributions() -> dict:
    ref = [float(x) for x in range(-10, 10)]  # 20 values
    pops = {sp: _population(ref) for sp in (*prs.SUPERPOPS, "ALL")}
    pops["AFR"] = _population([x + 100.0 for x in ref])
    return {
        "scores": {
            "PGSA": {"ref_offset": 1.0, "n_total_pgs": 10, "n_matched_1000g": 8, "populations": pops},
            "PGSB": {"ref_offset": 0.0, "n_total_pgs": 0, "n_matched_1000g": 0, "populations": pops},
        }
    }


def _setup_sample(root: Path, prs_dir: Path, label: str) -> None:
    prepared = prs_dir / "prepared"
    prepared.mkdir(parents=True)
    (prs_dir / "ref_distributions.json").write_text(json.dumps(_synthetic_distributions()), encoding="utf-8")
    (prepared / "combined_pgs_alt_scores.tsv").write_text(
        "ID\tALT\tPGSA\tPGSB\n1:100:A:G\tG\t4\t0\n1:200:C:T\tT\t0\t-3\n", encoding="utf-8"
    )
    eur = {"EUR": 0.9, "AFR": 0.1, "EAS": 0.1, "SAS": 0.1, "AMR": 0.1}
    _aim_table(prs_dir / "ancestry_afs.tsv", [("1", 100, "A", "G", eur)])
    proc = root / "data" / "processed" / label
    proc.mkdir(parents=True)
    _write_vcf(proc / "snp_indel.variants.norm.vcf.gz",
               [_vcf_line("1", 100, "A", "G", "1/1"), _vcf_line("1", 200, "C", "T", "0/1")], contigs=("1",))


def test_run_sample_prs_writes_tsv_json_and_report(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    prs_dir = _patch_paths(monkeypatch, tmp_path)
    _setup_sample(tmp_path, prs_dir, "synthetic")
    prs.run_sample_prs("synthetic")

    out = tmp_path / "results" / "reports" / "synthetic"
    data = json.loads((out / "polygenic_risk_scores.json").read_text(encoding="utf-8"))
    assert data["sample"] == "synthetic"
    assert data["ancestry"]["inferred_superpop"] == "EUR"
    rows = {r["pgs_id"]: r for r in data["scores"]}
    # PGSA: offset 1 + 2 * 4 = 9 -> above 19 of 20 EUR reference scores
    assert rows["PGSA"]["raw_score"] == pytest.approx(9.0)
    assert rows["PGSA"]["percentile"] == 97.5
    assert rows["PGSA"]["risk_tier"] == "High (>=95th)"
    assert rows["PGSA"]["z_score"] == pytest.approx(9.0 - (-0.5))
    assert rows["PGSA"]["match_pct"] == 80.0
    assert rows["PGSA"]["personal_nonref_snps"] == 1
    assert rows["PGSA"]["pct_AFR"] == 0.0
    assert rows["PGSA"]["note"] == "synthetic score A"
    # PGSB: 0 + 1 * -3 = -3 -> mid-rank 7.5 / 20; zero SNPs in the score must not divide by zero
    assert rows["PGSB"]["raw_score"] == pytest.approx(-3.0)
    assert rows["PGSB"]["percentile"] == 37.5
    assert rows["PGSB"]["match_pct"] == 0.0
    assert rows["PGSB"]["note"] == "[Female-relevant] synthetic score B"

    tsv = pd.read_csv(out / "polygenic_risk_scores.tsv", sep="\t")
    assert list(tsv["pgs_id"]) == ["PGSA", "PGSB"]
    assert {f"pct_{sp}" for sp in prs.SUPERPOPS} <= set(tsv.columns)
    md = (out / "polygenic_risk_report.md").read_text(encoding="utf-8")
    assert "**Trait A**" in md and "| Trait B |" in md


def test_run_sample_prs_superpop_override(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    prs_dir = _patch_paths(monkeypatch, tmp_path)
    _setup_sample(tmp_path, prs_dir, "synthetic")
    prs.run_sample_prs("synthetic", override_pop="afr")
    data = json.loads((tmp_path / "results" / "reports" / "synthetic" / "polygenic_risk_scores.json").read_text(encoding="utf-8"))
    assert data["ancestry"]["inferred_superpop"] == "AFR"
    rows = {r["pgs_id"]: r for r in data["scores"]}
    assert rows["PGSA"]["ref_superpop"] == "AFR"
    assert rows["PGSA"]["percentile"] == 0.0
    assert rows["PGSA"]["risk_tier"] == "Low (<=20th)"


def test_run_sample_prs_requires_built_reference(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    _patch_paths(monkeypatch, tmp_path)
    with pytest.raises(FileNotFoundError, match="setup_prs_references"):
        prs.run_sample_prs("synthetic")


# --------------------------------------------------------------------------- reference build with fake plink2


class _FakePopen:
    lines: list[str] = []

    def __init__(self, cmd, **_kw) -> None:
        assert "--zst-decompress" in cmd
        self.stdout = io.StringIO("".join(self.lines))
        self.returncode = 0

    def wait(self) -> int:
        return 0


def _arg(cmd: list[str], flag: str) -> str:
    return cmd[cmd.index(flag) + 1]


def test_build_reference_distributions_with_fake_plink2(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    prs_dir = _patch_paths(monkeypatch, tmp_path)
    kg, scores = prs_dir / "1000g_hg38", prs_dir / "scores"
    kg.mkdir(parents=True)
    scores.mkdir(parents=True)
    for name in ("all_hg38.pgen", "all_hg38_noannot.pvar.zst"):
        (kg / name).write_bytes(b"")
    samples = [(f"{sp}{i}", sp) for sp in prs.SUPERPOPS for i in (1, 2)]
    (kg / "hg38_corrected.psam").write_text(
        "#IID\tSEX\tSuperPop\n" + "".join(f"{iid}\t1\t{sp}\n" for iid, sp in samples), encoding="utf-8"
    )
    head = "rsID\tchr_name\tchr_position\teffect_allele\tother_allele\teffect_weight\thm_chr\thm_pos\thm_inferOtherAllele"
    _write_gz(scores / "PGSA_hmPOS_GRCh38.txt.gz", [
        head,
        "a1\t1\t100\tG\tA\t0.5\t1\t100\t",   # effect = ALT
        "a2\t1\t200\tC\tT\t0.2\t1\t200\t",   # effect = REF -> flipped, offset 0.4
        "a3\t1\t300\tG\tC\t1.0\t1\t300\t",   # alleles do not fit 1000G A/T
        "a4\t1\t100\tG\tA\t9.0\t1\t100\t",   # duplicate position for this score: first one kept
    ])
    _write_gz(scores / "PGSB_hmPOS_GRCh38.txt.gz", [
        head,
        "b1\t1\t100\tA\tG\t0.1\t1\t100\t",   # effect = REF -> flipped, offset 0.2
        "b2\t2\t500\tC\tA\t0.7\t2\t500\t",
    ])
    _FakePopen.lines = [
        "#CHROM\tPOS\tID\tREF\tALT\n",
        "1\t100\t.\tA\tG\n",
        "1\t200\t.\tC\tT\n",
        "1\t300\t.\tA\tT\n",
        "1\t400\t.\tA\tG\n",
        "2\t500\t.\tA\tC\n",
        "2\t600\t.\tAT\tA\n",
        "X\t100\t.\tA\tG\n",
    ]
    calls: list[list[str]] = []
    sums = {iid: float(i) for i, (iid, _sp) in enumerate(samples)}

    def fake_run(cmd, **_kw):
        calls.append(cmd)
        out = _arg(cmd, "--out")
        if "--score" in cmd:
            rows = "".join(f"{iid}\t2\t{v}\t{-v}\n" for iid, v in sums.items())
            Path(f"{out}.sscore").write_text("#IID\tALLELE_CT\tPGSA_SUM\tPGSB_SUM\n" + rows, encoding="utf-8")
        elif "--freq" in cmd:
            sp = Path(out).name.removeprefix("aim_af_")
            informative = 0.9 if sp == "EUR" else 0.1
            Path(f"{out}.afreq").write_text(
                f"#CHROM\tID\tREF\tALT\tALT_FREQS\tOBS_CT\n1\t1:100:A:G\tA\tG\t{informative}\t100\n"
                "2\t2:500:A:C\tA\tC\t0.5\t100\n",
                encoding="utf-8",
            )

    monkeypatch.setattr(prs, "_find_plink2", lambda: "plink2")
    monkeypatch.setattr(prs.subprocess, "Popen", _FakePopen)
    monkeypatch.setattr(prs.subprocess, "run", fake_run)
    prs.build_reference_distributions()

    prepared = prs_dir / "prepared"
    assert (prepared / "combined_pgs_alt_scores.tsv").read_text(encoding="utf-8").splitlines() == [
        "ID\tALT\tPGSA\tPGSB",
        "1:100:A:G\tG\t0.5\t-0.1",
        "1:200:C:T\tT\t-0.2\t0",
        "2:500:A:C\tC\t0\t0.7",
    ]
    assert (prepared / "combined_pgs_var_ids.txt").read_text(encoding="utf-8").split() == [
        "1:100:A:G", "1:200:C:T", "2:500:A:C",
    ]
    meta = json.loads((prepared / "build_meta.json").read_text(encoding="utf-8"))
    assert meta["pgs_totals"] == {"PGSA": 4, "PGSB": 2}
    assert meta["matched_counts"] == [2, 2]
    assert meta["ref_offsets"] == pytest.approx([0.4, 0.2])
    assert [r[0] for r in meta["aim_records"]] == ["1:100:A:G", "2:500:A:C"]  # one per 1.8 Mb per chromosome
    assert not (prepared / "_tmp_chrom_buckets").exists()

    dist = json.loads((prs_dir / "ref_distributions.json").read_text(encoding="utf-8"))
    assert dist["n_ref_samples_total"] == 10
    assert dist["superpop_counts"] == {sp: 2 for sp in prs.SUPERPOPS}
    a = dist["scores"]["PGSA"]
    assert a["ref_offset"] == pytest.approx(0.4)
    assert a["n_total_pgs"] == 4 and a["n_matched_1000g"] == 2
    eur = a["populations"]["EUR"]
    assert eur["sorted_scores"] == pytest.approx([0.4, 1.4])
    assert eur["mean"] == pytest.approx(0.9)
    assert a["populations"]["ALL"]["n"] == 10
    assert dist["scores"]["PGSB"]["populations"]["EUR"]["sorted_scores"] == pytest.approx([-0.8, 0.2])

    score_cmd = next(c for c in calls if "--score" in c)
    assert _arg(score_cmd, "--score-col-nums") == "3-4"
    assert "--remove" not in score_cmd  # no KING cutoff file in this fixture

    aims = pd.read_csv(prs_dir / "ancestry_afs.tsv", sep="\t")
    assert list(aims["id"]) == ["1:100:A:G"]  # 2:500 has the same AF everywhere: not informative
    assert aims.loc[0, "EUR"] == pytest.approx(0.9)
    assert not list(prepared.glob("keep_*.txt"))

    # A second run with the same inputs reuses everything already on disk and never decompresses the pvar again.
    def no_popen(*_a, **_k):
        raise AssertionError("pvar should not be re-streamed")

    monkeypatch.setattr(prs.subprocess, "Popen", no_popen)
    n_calls = len(calls)
    prs.build_reference_distributions()
    assert len(calls) == n_calls

    # Changed distributions only (or a file from before the hash was stored) are rebuilt without the pvar
    dist_path = prs_dir / "ref_distributions.json"
    dist_path.write_text(json.dumps({**dist, "build_hash": None}), encoding="utf-8")
    prs.build_reference_distributions()
    assert json.loads(dist_path.read_text(encoding="utf-8")) == dist

    # A changed input rebuilds everything, the score table included
    _write_gz(scores / "PGSB_hmPOS_GRCh38.txt.gz", [head, "b2\t2\t500\tC\tA\t0.75\t2\t500\t"])
    monkeypatch.setattr(prs.subprocess, "Popen", _FakePopen)
    prs.build_reference_distributions()
    assert "2:500:A:C\tC\t0\t0.75" in (prepared / "combined_pgs_alt_scores.tsv").read_text(encoding="utf-8")
    assert json.loads(dist_path.read_text(encoding="utf-8"))["build_hash"] != dist["build_hash"]


def test_build_keeps_two_allele_pairs_at_one_position(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    prs_dir = _patch_paths(monkeypatch, tmp_path)
    monkeypatch.setattr(prs, "PGS_PANEL", SYNTH_PANEL[:1])
    kg, scores = prs_dir / "1000g_hg38", prs_dir / "scores"
    kg.mkdir(parents=True)
    scores.mkdir(parents=True)
    for name in ("all_hg38.pgen", "all_hg38_noannot.pvar.zst"):
        (kg / name).write_bytes(b"")
    (kg / "hg38_corrected.psam").write_text("#IID\tSEX\tSuperPop\nS1\t1\tEUR\n", encoding="utf-8")
    _write_gz(scores / "PGSA_hmPOS_GRCh38.txt.gz", [
        "chr_name\tchr_position\teffect_allele\tother_allele\teffect_weight",
        "1\t100\tC\tA\t1.0",   # A>C is not in the panel
        "1\t100\tG\tA\t0.5",   # same position, other alleles: used to be dropped
        "1\t100\tA\tG\t9.0",   # the same pair the other way round: a duplicate
        "1\t100\tG\t\t7.0",    # no other allele: matches A>G too, but that score already has its weight
    ])
    monkeypatch.setattr(_FakePopen, "lines", ["1\t100\t.\tA\tG\n"])

    def stop(*_a, **_k):
        raise RuntimeError("stop after the score table")

    monkeypatch.setattr(prs, "_find_plink2", lambda: "plink2")
    monkeypatch.setattr(prs.subprocess, "Popen", _FakePopen)
    monkeypatch.setattr(prs.subprocess, "run", stop)
    (prs_dir / "ref_distributions.json").write_text("{}", encoding="utf-8")
    with pytest.raises(RuntimeError, match="stop after"):
        prs.build_reference_distributions()
    prepared = prs_dir / "prepared"
    assert (prepared / "combined_pgs_alt_scores.tsv").read_text(encoding="utf-8").splitlines()[1:] == ["1:100:A:G\tG\t0.5"]
    assert json.loads((prepared / "build_meta.json").read_text(encoding="utf-8"))["matched_counts"] == [1]
    # The old distributions don't outlive the table they were made from
    assert not (prs_dir / "ref_distributions.json").exists()


def test_ancestry_skips_markers_with_an_na_frequency_and_says_when_it_falls_back(tmp_path: Path) -> None:
    eur = {"EUR": 0.1, "AFR": 0.9, "EAS": 0.1, "SAS": float("nan"), "AMR": 0.1}
    aims = _aim_table(tmp_path / "aims.tsv", [("1", 100, "A", "G", eur)])
    vcf = _write_vcf(tmp_path / "s.vcf.gz", [_vcf_line("1", 100, "A", "G", "1/1")], contigs=("1",))
    res = prs.estimate_superpopulation(vcf, aims)
    assert (res["inferred_superpop"], res["n_markers"], res["fallback"]) == ("EUR", 0, True)
    md = prs.render_prs_report("s", {"run_date": "2026-01-01"}, res, [_row()])
    assert md.count("ancestry was not estimated") == 2


def test_build_reference_requires_1000g_files(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    _patch_paths(monkeypatch, tmp_path)
    monkeypatch.setattr(prs, "_find_plink2", lambda: "plink2")
    with pytest.raises(FileNotFoundError, match="Missing 1000G reference file"):
        prs.build_reference_distributions()


def test_find_plink2(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(prs, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(prs.shutil, "which", lambda _name: None)
    with pytest.raises(FileNotFoundError, match="plink2 not found"):
        prs._find_plink2()
    monkeypatch.setattr(prs.shutil, "which", lambda _name: "/usr/bin/plink2")
    assert prs._find_plink2() == "/usr/bin/plink2"
    local = tmp_path / ".venv-wsl" / "bin" / "plink2"
    local.parent.mkdir(parents=True)
    local.write_text("", encoding="utf-8")
    assert prs._find_plink2() == str(local)


# --------------------------------------------------------------------------- CLI


def test_main_requires_an_action(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(sys, "argv", ["09_polygenic_risk.py"])
    with pytest.raises(SystemExit):
        prs.main()


def test_main_dispatches_sample_and_superpop(monkeypatch: pytest.MonkeyPatch) -> None:
    seen: list[tuple] = []
    monkeypatch.setattr(prs, "run_sample_prs", lambda label, override_pop=None: seen.append((label, override_pop)))
    monkeypatch.setattr(prs, "build_reference_distributions", lambda: seen.append(("build",)))
    monkeypatch.setattr(sys, "argv", ["09_polygenic_risk.py", "--build-ref", "--sample", "synthetic", "--superpop", "eas"])
    prs.main()
    assert seen == [("build",), ("synthetic", "eas")]
