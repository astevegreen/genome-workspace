"""scripts/setup_references.sh: GenCC header check and atomic custom clinical VCF (W-32a).

The script runs in a temporary tree with stub curl/bcftools/tabix on PATH (bash, via WSL on Windows); nothing is
downloaded and all data is synthetic.
"""
import os
import shutil
import subprocess
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parent.parent / "scripts" / "setup_references.sh"

STUBS = {
    # GenCC URL: copies $GENCC_BODY (a path) to the -o file. ClinVar URLs: a tiny body with its matching md5
    "curl": """#!/usr/bin/env bash
out=""; prev=""
for a in "$@"; do [[ "${prev}" == -o ]] && out="${a}"; prev="${a}"; done
url="${@: -1}"
if [[ "${url}" == *clinvar*.md5 ]]; then echo "x" | md5sum | sed 's/-$/clinvar.vcf.gz/' > "${out}"
elif [[ "${url}" == *clinvar* ]]; then echo "x" > "${out}"
else cp "${GENCC_BODY}" "${out}"; fi
""",
    # index -s lists contigs, index -n counts; norm writes its -o file, then fails when FAKE_NORM_FAIL is set
    "bcftools": """#!/usr/bin/env bash
case "$1" in
  index) [[ "$2" == -s ]] && echo "1 100" || echo 5 ;;
  norm)
    out=""; prev=""
    for a in "$@"; do [[ "${prev}" == -o ]] && out="${a}"; prev="${a}"; done
    echo normalized | gzip -c > "${out}"
    [[ -n "${FAKE_NORM_FAIL:-}" ]] && exit 7
    exit 0 ;;
  *) exit 0 ;;
esac
""",
    "bgzip": """#!/usr/bin/env bash
cat
""",
    "tabix": """#!/usr/bin/env bash
echo idx > "${@: -1}.tbi"
""",
}

GOOD_HEADER = "gene_symbol\tclassification_title\tmoi_title\tsubmitter_title\n"


@pytest.fixture
def tree(tmp_path):
    root = tmp_path / "repo"
    (root / "scripts").mkdir(parents=True)
    (root / "config").mkdir()
    shutil.copy(SCRIPT, root / "scripts" / "setup_references.sh")
    bindir = tmp_path / "stub_bin"
    bindir.mkdir()
    for name, body in STUBS.items():
        (bindir / name).write_text(body, encoding="utf-8", newline="\n")
        (bindir / name).chmod(0o755)
    ref = root / "data" / "reference"
    ref.mkdir(parents=True)
    for name in ("GRCh38.primary_assembly.fa.bgz", "GRCh38.primary_assembly.fa.bgz.fai",
                 "gencode.v50.basic.annotation.gtf.gz", "gencode.v50.cds.nochr.bed.gz",
                 "gencode.v50.cds.nochr.bed.gz.tbi", "gencode.v50.genes.nochr.bed.gz",
                 "gencode.v50.genes.nochr.bed.gz.tbi", "clinvar_GRCh38.vcf.gz", "clinvar_GRCh38.vcf.gz.tbi",
                 "clinvar_GRCh38.norm.vcf.gz", "clinvar_GRCh38.norm.vcf.gz.tbi",
                 "clinvar_clinical.norm.vcf.gz", "clinvar_clinical.norm.vcf.gz.tbi"):
        (ref / name).write_text("old", encoding="utf-8")
    env = dict(os.environ, PATH=f"{bindir}{os.pathsep}{os.environ['PATH']}")
    return {"root": root, "ref": ref, "env": env, "tmp": tmp_path}


def _run(tree, *args):
    return subprocess.run(["bash", str(tree["root"] / "scripts" / "setup_references.sh"), *args],
                          capture_output=True, text=True, env=tree["env"], cwd=tree["root"])


def _gencc_body(tree, text):
    body = tree["tmp"] / "gencc_body.tsv"
    body.write_text(text, encoding="utf-8", newline="")
    tree["env"]["GENCC_BODY"] = str(body)


def test_script_syntax_is_clean():
    assert subprocess.run(["bash", "-n", str(SCRIPT)]).returncode == 0


def test_gencc_with_expected_header_is_installed(tree):
    _gencc_body(tree, GOOD_HEADER + "GENE1\tDefinitive\tAutosomal recessive\tsub\n")
    proc = _run(tree)
    assert proc.returncode == 0, proc.stderr
    assert (tree["ref"] / "gencc_submissions.tsv").read_text(encoding="utf-8").startswith("gene_symbol")


def test_gencc_header_with_bom_and_quotes_is_accepted(tree):
    _gencc_body(tree, '﻿"gene_symbol"\t"classification_title"\t"moi_title"\r\nGENE1\tStrong\tx\n')
    assert _run(tree).returncode == 0


@pytest.mark.parametrize("text", [
    "<!DOCTYPE html><html><body>Error</body></html>\n",
    "gene_symbol\tclassification_title\nGENE1\tStrong\n",          # moi_title missing
    "gene_symbol_x\tclassification_title\tmoi_title\nG\tS\tm\n",   # near-miss name
])
def test_bad_gencc_header_fails_loudly_and_installs_nothing(tree, text):
    _gencc_body(tree, text)
    proc = _run(tree)
    assert proc.returncode != 0
    assert "GenCC" in proc.stderr and "rejected" in proc.stderr
    assert not (tree["ref"] / "gencc_submissions.tsv").exists()
    assert not list(tree["ref"].glob("*.part"))


def test_bad_gencc_refresh_keeps_the_existing_good_file(tree):
    good = tree["ref"] / "gencc_submissions.tsv"
    good.write_text(GOOD_HEADER, encoding="utf-8")
    _gencc_body(tree, "<html>oops</html>\n")
    proc = _run(tree, "--refresh")
    assert proc.returncode != 0 and "GenCC" in proc.stderr
    assert good.read_text(encoding="utf-8") == GOOD_HEADER


@pytest.fixture
def custom(tree):
    _gencc_body(tree, GOOD_HEADER)
    vcf = tree["tmp"] / "custom_in.vcf.gz"
    vcf.write_text("synthetic", encoding="utf-8")
    (tree["root"] / "config" / "paths.env").write_text(f'CUSTOM_CLINICAL_VCF="{vcf.as_posix()}"\n', encoding="utf-8")
    return tree


def test_custom_clinical_vcf_is_moved_into_place_with_its_index(custom):
    proc = _run(custom)
    assert proc.returncode == 0, proc.stderr
    ref = custom["ref"]
    assert (ref / "custom_clinical.norm.vcf.gz").stat().st_size > 0
    assert (ref / "custom_clinical.norm.vcf.gz.tbi").exists()
    assert not list(ref.glob("custom_clinical*tmp*"))


def test_failed_custom_normalization_leaves_no_file_under_the_final_name(custom):
    custom["env"]["FAKE_NORM_FAIL"] = "1"
    proc = _run(custom)
    assert proc.returncode != 0
    ref = custom["ref"]
    assert not (ref / "custom_clinical.norm.vcf.gz").exists()
    assert not (ref / "custom_clinical.norm.vcf.gz.tbi").exists()
    assert not list(ref.glob("custom_clinical*tmp*"))


def test_failed_custom_normalization_keeps_the_previous_good_file(custom):
    ref = custom["ref"]
    (ref / "custom_clinical.norm.vcf.gz").write_text("previous", encoding="utf-8")
    custom["env"]["FAKE_NORM_FAIL"] = "1"
    assert _run(custom).returncode != 0
    assert (ref / "custom_clinical.norm.vcf.gz").read_text(encoding="utf-8") == "previous"


def _gtf_row(chrom, feature, start, end, gene):
    return f'{chrom}\tHAVANA\t{feature}\t{start}\t{end}\t.\t+\t.\tgene_id "G1"; gene_name "{gene}";\n'


def test_gene_bounds_bed_is_built_from_the_gtf_with_utrs(tree):
    """The gene-bounds BED (W-12 follow-up) spans whole `gene` features; the CDS BED only coding exons."""
    import gzip

    _gencc_body(tree, GOOD_HEADER)
    ref = tree["ref"]
    for name in ("gencode.v50.cds.nochr.bed.gz", "gencode.v50.cds.nochr.bed.gz.tbi",
                 "gencode.v50.genes.nochr.bed.gz", "gencode.v50.genes.nochr.bed.gz.tbi"):
        (ref / name).unlink()
    with gzip.open(ref / "gencode.v50.basic.annotation.gtf.gz", "wt", encoding="utf-8") as f:
        f.write("##description: synthetic\n")
        f.write(_gtf_row("chr1", "gene", 1001, 9500, "GENESV"))
        f.write(_gtf_row("chr1", "UTR", 1001, 4000, "GENESV"))
        f.write(_gtf_row("chr1", "CDS", 4001, 4500, "GENESV"))
        f.write(_gtf_row("chr1", "CDS", 8801, 9000, "GENESV"))
        f.write(_gtf_row("chrM", "gene", 1, 70, "GENEMT"))
        f.write(_gtf_row("chrUn_KI270302v1", "gene", 1, 500, "GENEUN"))  # non-primary contig: left out
    proc = _run(tree)
    assert proc.returncode == 0, proc.stderr
    # the bgzip stub is `cat`, so both BEDs are plain text here
    genes = (ref / "gencode.v50.genes.nochr.bed.gz").read_text(encoding="utf-8").splitlines()
    assert genes == ["1\t1000\t9500\tGENESV", "MT\t0\t70\tGENEMT"]
    cds = (ref / "gencode.v50.cds.nochr.bed.gz").read_text(encoding="utf-8").splitlines()
    assert cds == ["1\t4000\t4500\tGENESV", "1\t8800\t9000\tGENESV"]
    assert (ref / "gencode.v50.genes.nochr.bed.gz.tbi").exists() and not list(ref.glob("*.part"))
