"""Step 8 couple lists (F-06, owner decision D-7): the male partner's X-linked hits are listed, the 25% list keeps
only recessive (AR, AD/AR, UNKNOWN) genes, and the no-BAM note asks for *FMR1* only for the female partner.

Labels are generic (sample_a = male partner, partner_b = female partner); every gene, position and call below is
synthetic, and the annotation service is faked.
"""

from __future__ import annotations

import gzip
import importlib.util
import json
import sys
from pathlib import Path
from typing import Any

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


step8 = _load_script_module("08_couple_carrier_screen.py", "step8_f06_under_test")

MALE, FEMALE = "sample_a", "partner_b"
MALE_NOTE = ("X-linked variant in the male partner (hemizygous): passed to all daughters, none of the sons. "
             "Confirm clinically.")
OTHER_HEADING = ("### Both partners carry a variant in this gene (dominant, X-linked or mitochondrial: "
                 "not a 25% recessive risk)")
HEADING_2A = "### 2a. Shared SNV/Indel or SNV/Indel + Exonic SV Matches"
HEADING_4D = "### 4d. Male Partner X-Linked SNV/Indels (Sample_A) (Non-Artifact ClinVar P/LP or Strong Conflicting)"

_HEADER = [
    "##fileformat=VCFv4.2",
    '##FILTER=<ID=PASS,Description="All filters passed">',
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
    '##INFO=<ID=MinDP,Number=1,Type=Integer,Description="Min DP">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
]
_CONTIGS = {"1": 10_000_000, "X": 160_000_000, "Y": 60_000_000, "MT": 16_569}
_X_CALLS = ["X\t10000000\t.\tA\tG\t99\tPASS\t.\tGT\t0/1", "X\t20000000\t.\tA\tG\t99\tPASS\t.\tGT\t1/1"]
_BLOCK = ["1\t1001\t.\tA\t.\t.\tPASS\tEND=9000;MinDP=30\tGT:DP\t0/0:30"]

# Synthetic gene -> (contig, position, inheritance mode); every autosomal gene has a CDS entry
GENES = {
    "GENEAR": ("1", 1050, "AR"),
    "GENEADAR": ("1", 2050, "AD/AR"),
    "GENEUNK": ("1", 3050, "UNKNOWN"),
    "GENEAD": ("1", 4050, "AD"),
    "GENEXL": ("X", 50_000_000, "XL"),
    "GENEMT": ("MT", 3000, "MT"),
}


def _write_vcf(path: Path, body: list[str]) -> None:
    order = {c: i for i, c in enumerate(_CONTIGS)}
    body = sorted(body, key=lambda ln: (order[ln.split("\t")[0]], int(ln.split("\t")[1])))
    head = list(_HEADER) + [f"##contig=<ID={c},length={n}>" for c, n in _CONTIGS.items()]
    head.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample")
    path.parent.mkdir(parents=True, exist_ok=True)
    raw = path.with_suffix("")
    raw.write_text("\n".join(head + body) + "\n", encoding="utf-8")
    pysam.tabix_compress(str(raw), str(path), force=True)
    pysam.tabix_index(str(path), preset="vcf", force=True)


def _hit(gene: str, pos: int | None = None, chrom: str | None = None, moi: str | None = None) -> dict[str, Any]:
    g_chrom, g_pos, g_moi = GENES.get(gene, ("X", 0, "XL"))
    chrom, pos, moi = chrom or g_chrom, pos or g_pos, moi or g_moi
    return {
        "variant_id": f"{chrom}-{pos}-A-G", "gene": gene, "chrom": chrom, "pos": pos, "rsid": ".", "moi": moi,
        "clnsig": "Pathogenic", "clnsigconf": "", "clinvar_stars": 2, "artifact_flag": "OK",
        "artifact_reason": "", "gt": "0/1", "qc_tier": "HIGH", "dp": 30, "gq": 99, "ab": 0.5,
        "mq": 60, "gnomad_af": None, "gnomad_status": "absent", "clndn": "synthetic_condition",
        "acmg_sf": False,
    }


class FakeApi:
    def query_ensembl_vep_batch(self, inputs):
        return {}

    def query_gnomad_variant(self, variant_id: str) -> dict[str, Any]:
        return {"gnomad_af": None, "gnomad_status": "absent"}

    def save(self) -> None:
        pass


def _setup(root: Path, male_hits: list[dict[str, Any]], fem_hits: list[dict[str, Any]]) -> None:
    ref = root / "data" / "reference"
    ref.mkdir(parents=True)
    with gzip.open(ref / "gencode.v46.cds.nochr.bed.gz", "wt", encoding="utf-8") as f:
        for gene, (chrom, pos, _) in GENES.items():
            if chrom == "1":
                f.write(f"1\t{pos - 50}\t{pos + 50}\t{gene}\n")
    for lbl, hits in ((MALE, male_hits), (FEMALE, fem_hits)):
        proc = root / "data" / "processed" / lbl
        _write_vcf(proc / "snp_indel.variants.norm.vcf.gz", _X_CALLS)
        _write_vcf(proc / "snp_indel.genome.vcf.gz", _BLOCK)
        rep = root / "results" / "reports" / lbl
        rep.mkdir(parents=True)
        pd.DataFrame([]).to_csv(rep / "cnv_sv_exonic_clinical.tsv", sep="\t", index=False)
        pd.DataFrame([
            {"category": "clinical", "gene": "APOE", "rsid": r, "locus": "19:1 T>C", "description": "apoe",
             "gt": "0/0 (REF)", "dp": 30, "status": "x"}
            for r in ("rs429358", "rs7412")
        ]).to_csv(rep / "targeted_markers.tsv", sep="\t", index=False)
        (rep / "carrier_screen_enriched.json").write_text(
            json.dumps({"buckets": {"carrier_ar_xl": hits}}), encoding="utf-8")


def _run(monkeypatch: pytest.MonkeyPatch, root: Path, *extra: str) -> tuple[str, str]:
    monkeypatch.setattr(step8, "REPO_ROOT", root)
    monkeypatch.setattr(step8, "REFERENCE_DIR", root / "data" / "reference")
    monkeypatch.setattr(step8, "CachedAnnotationClient", lambda *a, **k: FakeApi())
    monkeypatch.setattr(sys, "argv", ["08", "--male", MALE, "--female", FEMALE, *extra])
    step8.main()
    couple = root / "results" / "reports" / "couple"
    return ((couple / "couple_carrier_screening_report.md").read_text(encoding="utf-8"),
            (couple / "plain_language_summary.md").read_text(encoding="utf-8"))


def _section(md: str, heading: str) -> list[str]:
    """Lines under `heading` up to the next heading."""
    lines = md.splitlines()
    start = lines.index(heading) + 1
    end = next((i for i in range(start, len(lines)) if lines[i].startswith("#")), len(lines))
    return lines[start:end]


# ---------------------------------------------------------------------------
# (a) the male partner's X-linked hit
# ---------------------------------------------------------------------------

def test_male_x_linked_hit_is_listed_with_the_note(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    _setup(tmp_path, [_hit("GENEXL")], [])
    for extra in ((), ("--from-existing-json",)):  # the re-render keeps the list
        report, summary = _run(monkeypatch, tmp_path, *extra)
        sec = _section(report, HEADING_4D)
        assert f"_{MALE_NOTE}_" in sec
        assert any("**GENEXL**" in ln and "`X-50000000-A-G`" in ln for ln in sec)
        # Not a maternal hit, and not in the 25% list
        assert not any("GENEXL" in ln for ln in _section(report, "### 4a. Maternal X-Linked SNV/Indels "
                                                                    "(Non-Artifact ClinVar P/LP or Strong Conflicting)"))
        assert not any("GENEXL" in ln for ln in _section(report, HEADING_2A))
        (row,) = [ln for ln in summary.splitlines() if "Male Partner X-Linked Variants (Sample_A)" in ln]
        # F-04: the count names gene, partner and condition
        assert "**1 SNV** (*GENEXL*, Sample_A: synthetic condition)" in row and MALE_NOTE in row
        assert "very reassuring" not in summary


def test_female_x_linked_hit_is_unchanged(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    _setup(tmp_path, [], [_hit("GENEXL")])
    report, summary = _run(monkeypatch, tmp_path)
    assert any("**GENEXL**" in ln for ln in _section(
        report, "### 4a. Maternal X-Linked SNV/Indels (Non-Artifact ClinVar P/LP or Strong Conflicting)"))
    assert _section(report, HEADING_4D) == ["_None identified._", ""]
    assert MALE_NOTE not in report and MALE_NOTE not in summary
    assert "Male Partner X-Linked" not in summary
    assert "**1 SNV / 0 exonic SV**" in summary


def test_male_pseudoautosomal_hit_is_not_called_hemizygous() -> None:
    par = _hit("GENEPAR", pos=1_000_000)  # inside PAR1
    assert step8.male_x_linked_hits([par, _hit("GENEXL"), _hit("GENEAR")]) == [_hit("GENEXL")]


# Item 21: a chrX hit inside a pseudoautosomal region is diploid in both sexes, so it is checked in the
# partner like an autosomal hit; other chrX hits are not
HEADING_3 = "## 3. Reciprocal Partner-Gene Audit & Rare/Novel Coding Variant Rescue"
PAR1_POS, PAR2_POS = 1_000_000, 155_800_000


def _rescue_rows(report: str) -> list[str]:
    return [ln for ln in _section(report, HEADING_3) if ln.startswith("| **")]


def _add_par_gene(root: Path) -> None:
    with gzip.open(root / "data" / "reference" / "gencode.v46.cds.nochr.bed.gz", "at", encoding="utf-8") as f:
        f.write(f"X\t{PAR1_POS - 50}\t{PAR1_POS + 50}\tGENEPAR\n")


def test_partner_check_pairs_take_pseudoautosomal_hits_from_either_partner() -> None:
    m_par1 = _hit("GENEPAR", pos=PAR1_POS, moi="AR")
    f_par2 = _hit("GENEPAR2", pos=PAR2_POS, moi="AR")
    pairs = step8.partner_check_pairs(
        [m_par1, _hit("GENEXL"), _hit("GENEAR"), _hit("GENEMT")], [f_par2, _hit("GENEXL")], MALE, FEMALE
    )
    assert pairs == [(MALE, FEMALE, m_par1), (MALE, FEMALE, _hit("GENEAR")), (FEMALE, MALE, f_par2)]


def test_par_edges_and_variant_id_fallback() -> None:
    for (a, b) in step8.GRCH38_X_PARS:
        assert step8.in_x_par(_hit("G", pos=a)) and step8.in_x_par(_hit("G", pos=b))
        assert not step8.in_x_par(_hit("G", pos=a - 1)) and not step8.in_x_par(_hit("G", pos=b + 1))
    no_pos = {**_hit("G", pos=PAR1_POS), "pos": None}
    assert step8.in_x_par(no_pos)
    assert not step8.in_x_par(_hit("G", pos=PAR1_POS, chrom="1"))


def test_male_pseudoautosomal_hit_is_checked_in_the_partner(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    _setup(tmp_path, [_hit("GENEPAR", pos=PAR1_POS, moi="AR")], [])
    _add_par_gene(tmp_path)
    report, _ = _run(monkeypatch, tmp_path)
    (row,) = _rescue_rows(report)
    assert "**Sample_A** | **GENEPAR** | AR |" in row and "`X-1000000-A-G`" in row
    assert "| Partner_B |" in row and "Not checked" not in row
    # Still not called hemizygous
    assert _section(report, HEADING_4D) == ["_None identified._", ""]


def test_female_pseudoautosomal_hit_is_checked_in_the_male(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    _setup(tmp_path, [], [_hit("GENEPAR", pos=PAR1_POS, moi="AR")])
    _add_par_gene(tmp_path)
    report, _ = _run(monkeypatch, tmp_path)
    (row,) = _rescue_rows(report)
    assert "**Partner_B** | **GENEPAR** | AR |" in row and "| Sample_A |" in row


def test_non_par_x_hits_are_still_not_checked_in_the_partner(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _setup(tmp_path, [_hit("GENEXL")], [_hit("GENEXL", pos=60_000_000)])
    report, _ = _run(monkeypatch, tmp_path)
    assert _rescue_rows(report) == []
    assert any("**GENEXL**" in ln for ln in _section(report, HEADING_4D))


# ---------------------------------------------------------------------------
# (b) the 25% list keeps AR, AD/AR and UNKNOWN; AD, XL and MT move to their own list
# ---------------------------------------------------------------------------

def test_shared_genes_split_by_inheritance(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    hits = [_hit(g) for g in GENES]
    _setup(tmp_path, hits, [dict(h, variant_id=h["variant_id"].replace("-A-G", "-C-T")) for h in hits])
    for extra in ((), ("--from-existing-json",)):
        report, summary = _run(monkeypatch, tmp_path, *extra)
        rec = "\n".join(_section(report, HEADING_2A))
        for gene in ("GENEAR", "GENEADAR", "GENEUNK"):
            assert f"**`{gene}`**" in rec
        for gene in ("GENEAD", "GENEXL", "GENEMT"):
            assert f"`{gene}`" not in rec
        other = _section(report, OTHER_HEADING)
        assert [ln.split("**")[1] for ln in other if ln.startswith("- ")] == ["`GENEAD`", "`GENEMT`", "`GENEXL`"]
        assert any(ln.startswith("- **`GENEXL`** (XL):") for ln in other)

        assert "1. **Shared Recessive Disease Genes (25% Offspring Risk):** **3** shared" in summary
        both = "Sample_A and Partner_B: synthetic condition"
        assert ("Both partners carry a variant in this gene (dominant, X-linked or mitochondrial: not a 25% "
                f"recessive risk): *GENEAD*, {both}; *GENEMT*, {both}; *GENEXL*, {both}.") in summary
        assert "| **Shared Autosomal Recessive Genes (SNV/Indel)** | **3 shared gene(s)** |" in summary

    # The JSON keeps every shared gene, as before
    payload = json.loads((tmp_path / "results/reports/couple/couple_carrier_screen.json").read_text(encoding="utf-8"))
    assert len(payload["shared_clinical_matches"]) == 6


def test_no_other_list_when_all_shared_genes_are_recessive(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    _setup(tmp_path, [_hit("GENEAR")], [_hit("GENEAR", pos=1060)])
    report, summary = _run(monkeypatch, tmp_path)
    assert "**`GENEAR`**" in "\n".join(_section(report, HEADING_2A))
    assert OTHER_HEADING not in report and "not a 25% recessive risk" not in summary


def test_split_keeps_a_gene_with_any_recessive_mode() -> None:
    def match(gene: str, *mois: str) -> dict[str, Any]:
        return {"gene": gene, f"{MALE}_snv": [{"moi": mois[0]}], f"{FEMALE}_snv": [{"moi": m} for m in mois[1:]],
                f"{MALE}_sv": [], f"{FEMALE}_sv": []}

    rec, other = step8.split_shared_by_moi(
        [match("G1", "AD", "AR"), match("G2", "AD", "AD"), match("G3", "UNKNOWN"), match("G4", "XL", "MT")],
        MALE, FEMALE,
    )
    assert [m["gene"] for m in rec] == ["G1", "G3"]
    assert [m["gene"] for m in other] == ["G2", "G4"]


# ---------------------------------------------------------------------------
# (c) the no-BAM note by sex
# ---------------------------------------------------------------------------

_BAM = {"smn": {"status": "OK", "smn1_cn": 2, "smn2_cn": 2, "is_carrier": False, "interpretation": "typical",
                "g27134tg": 0}}
_REF_META = {"run_date": "2026-01-01", "clinvar_date": "x", "gencc_date": "x", "acmg_sf_version": "x",
             "gencode_release": "x"}


def _summary(**overrides: Any) -> str:
    tm = pd.DataFrame([
        {"category": "clinical", "gene": "APOE", "rsid": r, "locus": "19:1 T>C", "description": "apoe",
         f"gt_{MALE}": "0/0 (REF)", f"dp_{MALE}": 30, f"gt_{FEMALE}": "0/0 (REF)", f"dp_{FEMALE}": 30}
        for r in ("rs429358", "rs7412")
    ])
    kwargs: dict[str, Any] = dict(
        male_lbl=MALE, fem_lbl=FEMALE, ref_meta=_REF_META, shared_snv_matches=[], shared_sv_only=[],
        partner_rescue_rows=[], maternal_x_snv=[], maternal_x_sv=[], maternal_mt_snv=[], ad_acmg_hits=[],
        novel_acmg_lofs=[], filtered_artifacts=[], tm_merged=tm,
    )
    kwargs.update(overrides)
    return step8.render_plain_language_summary(**kwargs)


def test_female_partner_without_bam_needs_smn1_and_fmr1() -> None:
    note = ("**Partner_B** has no BAM results, so still needs the *SMN1* test and, as the female partner, "
            "the *FMR1* test.")
    assert _summary(male_bam=_BAM).count(note) == 2


def test_male_partner_without_bam_needs_smn1_only() -> None:
    md = _summary(fem_bam=_BAM)
    assert md.count("**Sample_A** has no BAM results, so still needs the *SMN1* test.") == 2
    assert "as the female partner" not in md


def test_no_note_when_both_or_neither_have_bam() -> None:
    assert "has no BAM results, so" not in _summary(male_bam=_BAM, fem_bam=_BAM)
    assert "has no BAM results, so" not in _summary()


def test_technical_report_note_is_sex_aware(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    _setup(tmp_path, [], [])
    monkeypatch.setattr(step8, "_load_bam_summary", lambda rep: _BAM if rep.name == FEMALE else None)
    report, _ = _run(monkeypatch, tmp_path)
    assert "- **Sample_A** has no BAM results, so still needs the *SMN1* test." in report.splitlines()
