"""W-35: GENCODE 50 CDS BED, with a fallback to the GENCODE 46 BED until a `--refresh` builds the new one.

All data is synthetic. The setup_references.sh tests run the script in a temporary tree with stub tools (see
test_setup_references.py); nothing is downloaded.
"""
from __future__ import annotations

import gzip
import re
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from lib import genomics  # noqa: E402
from lib.constants import (  # noqa: E402
    GENCODE_CDS_BED_NAME,
    GENCODE_FALLBACK_RELEASE,
    GENCODE_RELEASE,
    gencode_cds_bed_name,
)
from lib.genomics import get_reference_metadata, load_gencode_cds, resolve_gencode_cds  # noqa: E402
from test_setup_references import _gencc_body, _run, tree  # noqa: E402,F401  (tree is a fixture)

NEW_BED = "gencode.v50.cds.nochr.bed.gz"
OLD_BED = "gencode.v46.cds.nochr.bed.gz"


def _bed(path: Path, gene: str) -> Path:
    with gzip.open(path, "wt", encoding="utf-8") as f:
        f.write(f"1\t1000\t1100\t{gene}\n")
    return path


@pytest.fixture(autouse=True)
def _fresh_note_state(monkeypatch):
    monkeypatch.setattr(genomics, "_GENCODE_FALLBACK_NOTED", set())


# ---------------------------------------------------------------- one constant

def test_one_constant_names_release_and_bed():
    assert (GENCODE_RELEASE, GENCODE_FALLBACK_RELEASE) == ("50", "46")
    assert GENCODE_CDS_BED_NAME == NEW_BED == gencode_cds_bed_name()
    assert gencode_cds_bed_name(GENCODE_FALLBACK_RELEASE) == OLD_BED


def test_setup_references_builds_the_same_releases_as_the_python_constant():
    text = (REPO / "scripts" / "setup_references.sh").read_text(encoding="utf-8")
    assert re.search(r'^GENCODE_RELEASE="(\d+)"$', text, re.M).group(1) == GENCODE_RELEASE
    assert re.search(r'^GENCODE_FALLBACK_RELEASE="(\d+)"$', text, re.M).group(1) == GENCODE_FALLBACK_RELEASE
    assert "release_${GENCODE_RELEASE}/gencode.v${GENCODE_RELEASE}.basic.annotation.gtf.gz" in text


def test_no_step_hard_codes_a_gencode_release():
    for name in ("04_carrier_screen.py", "05_annotate_candidates.py", "07_deep_analysis.py", "lib/genomics.py"):
        text = (REPO / "scripts" / name).read_text(encoding="utf-8")
        assert not re.search(r"gencode\.v\d+|GENCODE v\d+|\"v4\d\"", text), name


# ---------------------------------------------------------------- resolve_gencode_cds

def test_v50_bed_is_used_when_built(tmp_path, capsys):
    _bed(tmp_path / OLD_BED, "OLDGENE")
    _bed(tmp_path / NEW_BED, "NEWGENE")
    assert resolve_gencode_cds(tmp_path) == (tmp_path / NEW_BED, "v50")
    assert get_reference_metadata(tmp_path)["gencode_release"] == "v50"
    _, by_gene = load_gencode_cds(resolve_gencode_cds(tmp_path)[0])
    assert set(by_gene) == {"NEWGENE"}
    assert "[GENCODE]" not in capsys.readouterr().out


def test_falls_back_to_v46_with_one_note(tmp_path, capsys):
    _bed(tmp_path / OLD_BED, "OLDGENE")
    assert resolve_gencode_cds(tmp_path) == (tmp_path / OLD_BED, "v46")
    assert resolve_gencode_cds(tmp_path) == (tmp_path / OLD_BED, "v46")
    out = capsys.readouterr().out
    assert out.count("[GENCODE]") == 1
    assert "GENCODE v50 CDS BED is not built yet" in out and "uses GENCODE v46" in out
    assert get_reference_metadata(tmp_path)["gencode_release"] == "v46"


def test_metadata_lookup_is_quiet(tmp_path, capsys):
    _bed(tmp_path / OLD_BED, "OLDGENE")
    assert get_reference_metadata(tmp_path)["gencode_release"] == "v46"
    assert resolve_gencode_cds(tmp_path, quiet=True)[1] == "v46"
    assert capsys.readouterr().out == ""


def test_neither_bed_points_at_v50(tmp_path):
    assert resolve_gencode_cds(tmp_path) == (tmp_path / NEW_BED, "v50")


# ---------------------------------------------------------------- reports name the release used

def test_step7_report_heading_names_the_release_in_use():
    text = (REPO / "scripts" / "07_deep_analysis.py").read_text(encoding="utf-8")
    assert "## 1. Coding-Exon (GENCODE {ref_meta['gencode_release']} CDS) CNV & SV Clinical Overlaps" in text
    text5 = (REPO / "scripts" / "05_annotate_candidates.py").read_text(encoding="utf-8")
    assert "for GENCODE {ref_meta['gencode_release']} coding-exon (CDS) filtered CNV/SV results" in text5


# ---------------------------------------------------------------- setup_references.sh

def _swap_to_v46(ref: Path) -> None:
    for p in ref.glob("gencode.v50*"):
        p.unlink()
    for name in (OLD_BED, OLD_BED + ".tbi"):
        (ref / name).write_text("old", encoding="utf-8")


def test_setup_without_refresh_keeps_the_v46_bed(tree):  # noqa: F811
    _swap_to_v46(tree["ref"])
    _gencc_body(tree, "gene_symbol\tclassification_title\tmoi_title\n")
    proc = _run(tree)
    assert proc.returncode == 0, proc.stderr
    assert "GENCODE v46 CDS BED kept until a --refresh builds v50" in proc.stdout
    assert not list(tree["ref"].glob("gencode.v50*"))
    assert (tree["ref"] / OLD_BED).read_text(encoding="utf-8") == "old"


def test_setup_with_refresh_builds_the_v50_bed(tree):  # noqa: F811
    _swap_to_v46(tree["ref"])
    _gencc_body(tree, "gene_symbol\tclassification_title\tmoi_title\n")
    gtf_rows = (
        "##description: synthetic\n"
        'chr1\tTEST\tCDS\t1001\t1100\t.\t+\t0\tgene_id "G1"; gene_name "SYNGENE";\n'
        'chr1\tTEST\texon\t1001\t1200\t.\t+\t.\tgene_id "G1"; gene_name "SYNGENE";\n'
    )
    with gzip.open(tree["ref"] / "gencode.v50.basic.annotation.gtf.gz", "wt", encoding="utf-8") as f:
        f.write(gtf_rows)
    proc = _run(tree, "--refresh")
    assert proc.returncode == 0, proc.stderr + proc.stdout
    # The bgzip stub is `cat`, so the built BED is plain text
    assert (tree["ref"] / NEW_BED).read_text(encoding="utf-8") == "1\t1000\t1100\tSYNGENE\n"
    assert (tree["ref"] / (NEW_BED + ".tbi")).exists()
    assert (tree["ref"] / OLD_BED).read_text(encoding="utf-8") == "old"  # never deleted


def test_setup_with_no_bed_fetches_the_v50_gtf(tree):  # noqa: F811
    for p in tree["ref"].glob("gencode.*"):
        p.unlink()
    _gencc_body(tree, "not a gzip file\n")  # the stub curl copies this, so the GTF download fails its gzip check
    proc = _run(tree)
    assert proc.returncode != 0
    url = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/gencode.v50.basic.annotation.gtf.gz"
    assert url in proc.stderr


# ---------------------------------------------------------------- Step 8 (couple screen)

@pytest.mark.parametrize("release", ["46", "50"])
def test_step8_reads_the_resolved_bed_and_names_its_release(tmp_path, monkeypatch, release):
    import test_couple_carrier_screen as t8

    t8._setup_fresh_run(tmp_path)
    ref = tmp_path / "data" / "reference"
    if release == "50":  # only the new BED is built
        (ref / OLD_BED).rename(ref / NEW_BED)
    api = t8.FakeApi(vep={"1-1080-C-T": {"impact": "MODERATE", "consequence": "missense_variant", "hgvsp": "p.Syn1X"},
                          "1-1050-A-G": {"impact": "LOW", "consequence": "synonymous_variant"}})
    monkeypatch.setattr(t8.step8, "REPO_ROOT", tmp_path)
    from lib import versions
    monkeypatch.setattr(versions, "REPO_ROOT", tmp_path)  # the header's Data line reads the same reference folder
    monkeypatch.setattr(t8.step8, "REFERENCE_DIR", ref)
    monkeypatch.setattr(t8.step8, "CachedAnnotationClient", lambda *a, **k: api)
    monkeypatch.setattr(sys, "argv", ["08", "--male", "sampleA", "--female", "sampleB"])
    t8.step8.main()

    out = tmp_path / "results" / "reports" / "couple"
    payload = t8.json.loads((out / "couple_carrier_screen.json").read_text(encoding="utf-8"))
    assert payload["reference_metadata"]["gencode_release"] == f"v{release}"
    assert payload["partner_rescue"]  # the CDS BED was found and read
    text = "\n".join(p.read_text(encoding="utf-8") for p in out.glob("*.md"))
    assert f"in all GENCODE v{release} CDS exons" in text
    other = "46" if release == "50" else "50"
    assert f"GENCODE v{other}" not in text
