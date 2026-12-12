"""W-31: Step 11 sets the old cross-check aside on early return; the positions file is picked by version."""

from __future__ import annotations

import importlib.util
from pathlib import Path

SCRIPT = Path(__file__).resolve().parent.parent / "scripts" / "11_pharmcat_crosscheck.py"
spec = importlib.util.spec_from_file_location("w31_step11", SCRIPT)
assert spec and spec.loader
step11 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(step11)


def _old_output(rep: Path) -> None:
    rep.mkdir(parents=True)
    (rep / "pharmcat_crosscheck.tsv").write_text("gene\nGENEX\n", encoding="utf-8")
    (rep / "pharmcat_crosscheck.md").write_text("old\n", encoding="utf-8")
    (rep / "pharmcat").mkdir()


def _run(monkeypatch, root: Path) -> None:
    monkeypatch.setattr(step11, "REPO_ROOT", root)
    monkeypatch.setattr(step11.sys, "argv", ["11", "--sample", "sample_a"])
    step11.main()


def _assert_set_aside(rep: Path) -> None:
    for name in ("pharmcat_crosscheck.tsv", "pharmcat_crosscheck.md", "pharmcat"):
        assert not (rep / name).exists()
        assert (rep / f"{name}.stale").exists()


def test_not_installed_sets_old_crosscheck_aside(tmp_path, monkeypatch):
    rep = tmp_path / "results" / "reports" / "sample_a"
    _old_output(rep)
    monkeypatch.setattr(step11, "find_pharmcat", lambda: (None, None))
    _run(monkeypatch, tmp_path)
    _assert_set_aside(rep)


def test_missing_inputs_sets_old_crosscheck_aside(tmp_path, monkeypatch):
    rep = tmp_path / "results" / "reports" / "sample_a"
    _old_output(rep)
    monkeypatch.setattr(step11, "find_pharmcat", lambda: ("/fake/pharmcat_pipeline", tmp_path / "pos.vcf.bgz"))
    _run(monkeypatch, tmp_path)
    _assert_set_aside(rep)


def test_early_return_without_old_output_creates_nothing(tmp_path, monkeypatch):
    monkeypatch.setattr(step11, "find_pharmcat", lambda: (None, None))
    _run(monkeypatch, tmp_path)
    assert not (tmp_path / "results").exists()


def test_positions_file_picked_by_version_number(tmp_path, monkeypatch):
    exe = tmp_path / "bin" / "pharmcat_pipeline"
    exe.parent.mkdir()
    exe.write_text("", encoding="utf-8")
    pc = tmp_path / "tools" / "pharmcat"
    pc.mkdir(parents=True)
    for v in ("3.9.0", "3.10.0", "3.2.1"):
        (pc / f"pharmcat_positions_{v}.vcf.bgz").write_text("", encoding="utf-8")
    (pc / "pharmcat_positions_9.9.9.uniallelic.vcf.bgz").write_text("", encoding="utf-8")
    monkeypatch.setattr(step11.shutil, "which", lambda name: str(exe))
    monkeypatch.setenv("WGS_TOOLS_DIR", str(tmp_path / "tools"))
    _, positions = step11.find_pharmcat()
    assert positions is not None and positions.name == "pharmcat_positions_3.10.0.vcf.bgz"
