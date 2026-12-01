"""Audit tests for lib.pharmcat, lib.snapshot, lib.identity, lib.ugt1a1, lib.alignment and lib.pdf_render.

Synthetic data only. The strict xfail tests pin behaviour that affects what a report says or shows; they are left
for the owner to decide and must not be "fixed" here.
"""

from __future__ import annotations

import shlex
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pysam
import pytest

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from lib import identity, pdf_render  # noqa: E402
from lib.alignment import caller_cram_problem, cram_version, t1k_regions  # noqa: E402
from lib.identity import (  # noqa: E402
    _site_ok,
    bam_results_usable,
    coverage_ratios,
    genotype_bam_at_sites,
    render_identity_report,
)
from lib.pdf_render import escape_raw_html, markdown_to_html_body, normalize_markdown  # noqa: E402
from lib.pharmcat import (  # noqa: E402
    _fmt_score,
    _sample_contig,
    _vkorc1_alt_count,
    describe_input_at,
    parse_calls_only_tsv,
    parse_phenotype_json,
)
from lib.snapshot import diff_snapshots, find_previous_snapshot  # noqa: E402
from lib.ugt1a1 import call_ta_diplotype, ta_units  # noqa: E402


# =========================================================================== lib.pharmcat

@pytest.mark.parametrize(
    "value, expected",
    [(None, ""), ("", ""), ("n/a", ""), ("No Result", ""), (1, "1.0"), ("1.5", "1.5"), (0.25, "0.25"),
     ("≥3.0", "≥3.0"), ("inf", "inf"), (float("nan"), "nan")],
)
def test_fmt_score_formats_and_never_raises(value, expected):
    assert _fmt_score(value) == expected


def test_phenotype_json_survives_an_infinite_activity_score(tmp_path):
    p = tmp_path / "s.phenotype.json"
    p.write_text('{"geneReports": {"GENE1": {"callSource": "MATCHER", "recommendationDiplotypes": '
                 '[{"label": "*1/*2", "phenotypes": ["Normal Metabolizer"], "activityScore": "Infinity"}]}}}',
                 encoding="utf-8")
    assert parse_phenotype_json(p)["GENE1"]["Activity Score"] == "Infinity"


def test_parse_calls_only_tsv_skips_preamble_and_pads_short_rows(tmp_path):
    p = tmp_path / "calls.tsv"
    p.write_text("PharmCAT 9.9.9\n\n#Gene\tSource Diplotype\tPhenotype\tMissing positions\n"
                 "GENE1\t*1/*2\tNormal\n\tignored\n", encoding="utf-8")
    rows = parse_calls_only_tsv(p)
    assert list(rows) == ["GENE1"]
    assert rows["GENE1"]["Phenotype"] == "Normal" and rows["GENE1"]["Missing positions"] == ""


def test_parse_calls_only_tsv_without_header_is_empty(tmp_path):
    p = tmp_path / "calls.tsv"
    p.write_text("GENE1\t*1/*1\n", encoding="utf-8")
    assert parse_calls_only_tsv(p) == {}


@pytest.mark.parametrize(
    "chrom, contigs, expected",
    [("chr1", {"chr1"}, "chr1"), ("chr1", {"1"}, "1"), ("chrM", {"MT"}, "MT"), ("chrM", {"M"}, "M"),
     ("chrMT", {"chrM"}, "chrM"), ("chr5", {"1"}, None)],
)
def test_sample_contig_naming(chrom, contigs, expected):
    assert _sample_contig(chrom, contigs) == expected


def test_vkorc1_alt_count_both_formats():
    assert _vkorc1_alt_count("rs9923231 reference (C)/rs9923231 variant (T)", pharmcat=True) == 1
    assert _vkorc1_alt_count("rs9923231 variant (T)/rs9923231 variant (T)", pharmcat=True) == 2
    assert _vkorc1_alt_count("*1/*1", pharmcat=True) is None
    assert _vkorc1_alt_count("A/A (-1639 T/T fwd)", pharmcat=False) == 2
    assert _vkorc1_alt_count("G/G (-1639 C/C fwd)", pharmcat=False) == 0
    assert _vkorc1_alt_count(None, pharmcat=False) is None


def _indexed_vcf(tmp_path: Path, body: str, contig: str = "1") -> Path:
    raw = tmp_path / "in.vcf"
    raw.write_text(
        "##fileformat=VCFv4.2\n"
        f"##contig=<ID={contig},length=10000>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n" + body,
        encoding="utf-8",
    )
    out = tmp_path / "in.vcf.gz"
    pysam.tabix_compress(str(raw), str(out), force=True)
    pysam.tabix_index(str(out), preset="vcf", force=True)
    return out


def test_describe_input_at_variant_ref_and_missing(tmp_path):
    vcf = _indexed_vcf(tmp_path, "1\t100\t.\tC\tCAT\t.\tPASS\t.\tGT\t0/1\n1\t200\t.\tA\tG\t.\tPASS\t.\tGT\t0/0\n")
    assert describe_input_at(vcf, chrom="1", pos=100) == "a VCF variant call (0/1)"
    assert describe_input_at(vcf, chrom="1", pos=200) == "0/0 from a gVCF reference block"
    assert describe_input_at(vcf, chrom="1", pos=300) == "no call"
    assert describe_input_at(vcf, chrom="7", pos=100) == "no call"


@pytest.mark.xfail(strict=True, reason="report wording: a ./. record is described as a variant call; owner decides")
def test_describe_input_at_no_call_record_is_not_a_variant_call(tmp_path):
    vcf = _indexed_vcf(tmp_path, "1\t100\t.\tC\tCAT\t.\tPASS\t.\tGT\t./.\n")
    assert not describe_input_at(vcf, chrom="1", pos=100).startswith("a VCF variant call")


# =========================================================================== lib.snapshot

def test_find_previous_snapshot_compares_dates_not_text(tmp_path):
    # "20251120" is a valid ISO date to fromisoformat but sorts after "2025-12-01" as text
    for name in ("20251120.json", "2024-11-01.json", "2026-11-25.json"):
        (tmp_path / name).write_text("{}", encoding="utf-8")
    assert find_previous_snapshot(tmp_path, "2025-12-01").name == "20251120.json"
    assert find_previous_snapshot(tmp_path, "2025-01-01").name == "2024-11-01.json"


def _snap(variants):
    return {"variants": variants}


def test_diff_lof_and_dict_sections_added_removed_changed():
    old = {"variants": {}, "lof_rescues": {"v1": {"gene": "G1"}},
           "medication_card": {"G1": {"diplotype": "*1/*1", "phenotype": "N", "tier": "NORMAL"},
                               "G2": {"diplotype": "*1/*1", "phenotype": "N", "tier": "NORMAL"}}}
    new = {"variants": {}, "lof_rescues": {"v2": {"gene": "G2"}},
           "medication_card": {"G1": {"diplotype": "*1/*2", "phenotype": "N", "tier": "NORMAL"},
                               "G3": {"diplotype": "*1/*1", "phenotype": "N", "tier": "NORMAL"}}}
    rows = diff_snapshots(old, new)
    lof = {r["key"]: r["note"] for r in rows if r["section"] == "lof_rescue"}
    assert lof == {"v1": "no longer a candidate", "v2": "new candidate"}
    card = {r["key"]: r["note"] for r in rows if r["section"] == "medication_card"}
    assert card == {"G1": "changed: diplotype", "G2": "removed", "G3": "added"}


@pytest.mark.xfail(strict=True, reason="diff classification: same stars, new review text is called 'down'; owner decides")
def test_review_status_text_change_with_same_stars_is_not_a_downgrade():
    a = {"gene": "G", "class": "VUS", "stars": 1, "review_status": "criteria provided, single submitter"}
    b = {**a, "review_status": "criteria provided, conflicting interpretations"}
    rows = diff_snapshots(_snap({"k": a}), _snap({"k": b}))
    assert rows[0]["section"] == "review_status"
    assert rows[0]["direction"] != "down"


# =========================================================================== lib.identity

def _rec(gt=(0, 1), dp=30, gq=50, filters=("PASS",), ref="A", alts=("G",)):
    sample = {"GT": gt, "DP": dp, "GQ": gq}
    return SimpleNamespace(filter={f: None for f in filters}, ref=ref, alts=alts, samples=[sample])


def test_site_ok_accepts_missing_gq_and_rejects_missing_dp():
    assert _site_ok(_rec())
    assert _site_ok(_rec(gq=None))
    assert not _site_ok(_rec(dp=None))
    assert not _site_ok(_rec(gt=(0, 0)))
    assert not _site_ok(_rec(filters=("LowQual",)))
    assert not _site_ok(_rec(alts=("GT",)))


def test_genotype_bam_at_sites_quotes_paths_for_the_shell(tmp_path, monkeypatch):
    seen = {}

    def fake_run(cmd, **kw):
        seen["cmd"] = cmd
        return subprocess.CompletedProcess(cmd, 1, "", "boom")

    monkeypatch.setattr(identity.subprocess, "run", fake_run)
    odd = tmp_path / "it's here"
    with pytest.raises(RuntimeError, match="boom"):
        genotype_bam_at_sites(odd / "s.bam", odd / "ref.fa", [{"chrom": "1", "pos": 5}], tmp_path / "w",
                              has_chr=True, bcftools="/opt/my tools/bcftools")
    script = seen["cmd"][-1]
    assert shlex.quote(str(odd / "s.bam")) in script and shlex.quote(str(odd / "ref.fa")) in script
    assert script.startswith(shlex.quote("/opt/my tools/bcftools") + " mpileup")
    words = shlex.split(script)  # the shell would split it the same way: no stray quote
    assert str(odd / "s.bam") in words and "|" in words
    assert (tmp_path / "w" / "identity_sites.tsv").read_text(encoding="utf-8") == "chr1\t5\n"


def test_render_identity_report_not_checked_and_extra_rows():
    md = render_identity_report("t", {"status": "WARN", "summary": "s",
                                      "bam_check": {"status": "NOT_CHECKED", "reason": "no BAM"},
                                      "sex_check": {"declared": "F"}})
    assert "| BAM vs VCF genotypes | NOT CHECKED | no BAM |" in md
    assert "| Declared sex (`samples.tsv`) | F | |" in md
    md = render_identity_report("t", {"status": "PASS", "summary": "s", "sample_id": "S1",
                                      "bam_check": {"status": "MATCH", "matching": 1000, "compared": 1001,
                                                    "discordance": 0.001, "carried_over": True,
                                                    "other_samples": [{"label": "u", "status": "MISMATCH",
                                                                       "discordance": 0.4, "compared": 900}],
                                                    "read_group_samples": ["X1"], "read_group_matches": False},
                                      "sex_check": {}})
    assert "carried over" in md and "| BAM vs u's VCF | **MISMATCH** |" in md
    assert "| BAM read-group sample | differs | `X1` vs sample_id `S1`" in md
    assert "| Declared sex (`samples.tsv`) | — | |" in md


@pytest.mark.xfail(strict=True, reason="gating: an unreadable identity QC file is treated as 'no QC', so BAM results "
                                       "still reach the reports; owner decides")
def test_corrupt_identity_qc_blocks_bam_results(tmp_path):
    (tmp_path / identity.QC_JSON).write_text("{not json", encoding="utf-8")
    assert bam_results_usable(tmp_path) is False


@pytest.mark.xfail(strict=True, reason="sex inference input: a missing chrY contig reads as 0x depth; owner decides")
def test_coverage_ratio_without_chry_contig_is_unknown():
    stats = [(str(i), 1000, 100) for i in range(1, 23)] + [("X", 1000, 100)]
    assert coverage_ratios(stats)["y_ratio"] is None


# =========================================================================== lib.ugt1a1

def test_ta_units_edge_cases():
    left, right = "GGTTTTTGCC", "AAGTAGGAG"
    assert ta_units(left + right) == "noncanonical"  # nothing between the anchors
    assert ta_units(right + left) is None  # right anchor only before the left one
    assert ta_units(left + "AT" * 7 + right) == 6


def test_call_ta_diplotype_ignores_zero_counts_and_string_keys():
    call = call_ta_diplotype({"6": 12, "7": 0, "9": "0"})
    assert call["spanning_fragments"] == 12 and call["status"] == "OK" and call["alleles"] == [6, 6]


# =========================================================================== lib.alignment

def test_cram_version_short_and_non_cram_files(tmp_path):
    short = tmp_path / "a.cram"
    short.write_bytes(b"CRA")
    assert cram_version(short) is None
    assert cram_version(tmp_path / "missing.cram") is None
    assert caller_cram_problem(tmp_path / "x.bam") is None
    assert "does not start with a CRAM header" in caller_cram_problem(short)


def test_t1k_regions_clips_to_contig_and_skips_unknown_contigs(tmp_path):
    coord = tmp_path / "coord.fa"
    coord.write_text(">G1*01 6 100 900\nA\n>G2*01 6 950 1500\nA\n>G3*01 chr9 1 2\nA\n>bad line\n", encoding="utf-8")
    regions = t1k_regions(coord, [("6", 1200), ("1", 10), ("HLA-A*01:01", 3000)], pad=100)
    assert regions == [("6", 0, 1200), ("HLA-A*01:01", 0, 3000)]


# =========================================================================== lib.pdf_render

def test_escape_raw_html_outside_code_only():
    assert escape_raw_html("ALT <DEL> in data/<label>/") == "ALT &lt;DEL> in data/&lt;label>/"
    assert escape_raw_html("depth <0.1 and a <= b") == "depth <0.1 and a <= b"
    assert escape_raw_html("`<DEL>` and <DUP>") == "`<DEL>` and &lt;DUP>"
    assert escape_raw_html("odd ` <x>") == "odd ` &lt;x>"


def test_tag_like_text_survives_into_html():
    body = markdown_to_html_body("Symbolic ALT <DEL> under results/<label>/\n\n| a | b |\n|---|---|\n| <NON_REF> | 1 |\n")
    assert "&lt;DEL&gt;" in body and "&lt;label&gt;" in body and "&lt;NON_REF&gt;" in body
    assert "<DEL>" not in body and "<NON_REF>" not in body


def test_fenced_code_is_not_double_escaped():
    body = markdown_to_html_body("```\n<DEL> *1\n```\n")
    assert "&lt;DEL&gt; *1" in body and "&amp;lt;" not in body
    assert normalize_markdown("```\n<DEL>\n```").splitlines()[1] == "<DEL>"


@pytest.mark.parametrize(
    "win_path, expected",
    [("C:\\Reports\\My Folder\\a#1.html", "file:///C:/Reports/My%20Folder/a%231.html"),
     ("\\\\wsl.localhost\\Ubuntu\\home\\u\\a.html", "file://wsl.localhost/Ubuntu/home/u/a.html")],
)
def test_file_url_for_windows_browser_is_encoded(monkeypatch, win_path, expected):
    monkeypatch.setattr(pdf_render.shutil, "which", lambda name: "/usr/bin/wslpath")
    monkeypatch.setattr(pdf_render.subprocess, "run",
                        lambda cmd, **kw: subprocess.CompletedProcess(cmd, 0, win_path + "\n", ""))
    assert pdf_render._file_url(Path("/x/a.html"), "/mnt/c/Chrome/chrome.exe") == expected
