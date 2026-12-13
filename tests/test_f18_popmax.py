"""F-18: Step 5's popmax counts only gnomAD's non-bottlenecked groups, and old cached popmax is not reused.

All gnomAD API answers here are made up.
"""

from __future__ import annotations

import datetime
import json
import sys
from pathlib import Path
from typing import Any

import pytest

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import lib.api_client as api_client  # noqa: E402
from lib.api_client import GNOMAD_POPMAX_GROUPS, CachedAnnotationClient  # noqa: E402

VID = "1-1000-C-T"


class _Resp:
    def __init__(self, status: int, payload: Any = None) -> None:
        self.status_code = status
        self._payload = payload

    def json(self) -> Any:
        return self._payload


@pytest.fixture
def fake_post(monkeypatch: pytest.MonkeyPatch):
    """Install a requests.post that replays queued responses; returns the list of calls made."""

    def install(responses: list[Any]) -> list[dict]:
        queue = list(responses)
        calls: list[dict] = []

        def post(url, json=None, **_kw):
            calls.append({"url": url, "json": json})
            if not queue:
                raise AssertionError("unexpected HTTP call")
            item = queue.pop(0)
            if isinstance(item, Exception):
                raise item
            return item

        monkeypatch.setattr(api_client.requests, "post", post)
        return calls

    monkeypatch.setattr(api_client.time, "sleep", lambda _s: None)
    return install


def _client(tmp_path: Path) -> CachedAnnotationClient:
    return CachedAnnotationClient(tmp_path / "api_cache.json", sleep_sec=0, refresh=False)


def _payload(exome_groups: list[dict], genome_groups: list[dict] | None = None) -> dict:
    return {"data": {"variant": {
        "variant_id": VID,
        "exome": {"ac": 40, "an": 20000, "homozygote_count": 0, "populations": exome_groups},
        "genome": {"ac": 10, "an": 5000, "homozygote_count": 0, "populations": genome_groups or []},
    }}}


def test_allowlist_is_gnomad_grpmax_groups() -> None:
    assert GNOMAD_POPMAX_GROUPS == {"afr", "amr", "eas", "nfe", "sas"}


@pytest.mark.parametrize("founder", ["asj", "fin", "ami", "mid", "remaining", "oth"])
def test_founder_group_frequency_is_not_popmax(tmp_path: Path, fake_post, founder: str) -> None:
    # The excluded group has by far the highest frequency; popmax must come from the allowed groups instead.
    fake_post([_Resp(200, _payload([
        {"id": founder, "ac": 30, "an": 1000},
        {"id": "nfe", "ac": 6, "an": 3000},
        {"id": "afr", "ac": 1, "an": 1000},
    ]))])
    res = _client(tmp_path).query_gnomad_variant(VID)
    assert res["gnomad_status"] == "ok"
    assert res["gnomad_af"] == round(50 / 25000, 6)  # the overall AF still counts every sample
    assert res["gnomad_popmax_pop"] == "nfe"
    assert res["gnomad_popmax_af"] == round(6 / 3000, 6)


def test_sex_split_and_sub_groups_are_ignored(tmp_path: Path, fake_post) -> None:
    fake_post([_Resp(200, _payload(
        [
            {"id": "XX", "ac": 30, "an": 1000},
            {"id": "XY", "ac": 30, "an": 1000},
            {"id": "afr_XX", "ac": 30, "an": 1000},
            {"id": "nfe_swe", "ac": 30, "an": 1000},
            {"id": "eas_jpn", "ac": 30, "an": 1000},
            {"id": "sas", "ac": 2, "an": 1000},
        ],
        [{"id": "sas", "ac": 1, "an": 500}, {"id": "amr", "ac": 1, "an": 2000}],
    ))])
    res = _client(tmp_path).query_gnomad_variant(VID)
    # exome and genome counts of the same group are pooled: sas 3/1500
    assert res["gnomad_popmax_pop"] == "sas"
    assert res["gnomad_popmax_af"] == round(3 / 1500, 6)


def test_only_excluded_groups_leaves_popmax_empty(tmp_path: Path, fake_post) -> None:
    fake_post([_Resp(200, _payload([
        {"id": "fin", "ac": 30, "an": 1000},
        {"id": "asj", "ac": 10, "an": 1000},
        {"id": "XX", "ac": 20, "an": 1000},
    ]))])
    res = _client(tmp_path).query_gnomad_variant(VID)
    assert res["gnomad_status"] == "ok"
    assert res["gnomad_popmax_af"] is None and res["gnomad_popmax_pop"] == ""


def test_allowed_group_below_an_100_is_still_skipped(tmp_path: Path, fake_post) -> None:
    fake_post([_Resp(200, _payload([
        {"id": "eas", "ac": 5, "an": 99},
        {"id": "nfe", "ac": 1, "an": 1000},
    ]))])
    res = _client(tmp_path).query_gnomad_variant(VID)
    assert res["gnomad_popmax_pop"] == "nfe"


def _write_old_cache(path: Path, entries: dict) -> None:
    now = datetime.datetime.now(datetime.timezone.utc).isoformat()
    payloads = {"_meta": {"created_at": now, "updated_at": now}, "gnomad_variants": entries,
                "gnomad_genes": {"GENEA": {"gene_name": "a"}}, "ensembl_vep": {}}
    path.write_text(json.dumps(payloads), encoding="utf-8")


def _old_ok_entry() -> dict:
    # Written before F-18: popmax from a bottlenecked group, and no schema key
    return {"gnomad_af": 0.002, "gnomad_popmax_af": 0.03, "gnomad_popmax_pop": "fin", "gnomad_hom": 0,
            "gnomad_source": "exome+genome", "gnomad_status": "ok"}


def test_old_cached_entry_is_queried_again_and_rewritten(tmp_path: Path, fake_post) -> None:
    cache = tmp_path / "api_cache.json"
    _write_old_cache(cache, {VID: _old_ok_entry()})
    calls = fake_post([_Resp(200, _payload([
        {"id": "fin", "ac": 30, "an": 1000},
        {"id": "nfe", "ac": 6, "an": 3000},
    ]))])
    client = _client(tmp_path)
    res = client.query_gnomad_variant(VID)
    assert len(calls) == 1
    assert res["gnomad_popmax_pop"] == "nfe"
    assert "cache_schema" not in res  # the marker stays inside the cache

    # Served from cache afterwards, in this run and the next
    assert client.query_gnomad_variant(VID) == res
    client.save()
    saved = json.loads(cache.read_text(encoding="utf-8"))
    assert saved["gnomad_variants"][VID]["gnomad_popmax_pop"] == "nfe"
    assert saved["gnomad_genes"] == {"GENEA": {"gene_name": "a"}}  # the rest of the cache is kept
    assert _client(tmp_path).query_gnomad_variant(VID) == res
    assert len(calls) == 1


def test_old_absent_entry_is_still_reused(tmp_path: Path, fake_post) -> None:
    absent = {"gnomad_af": None, "gnomad_popmax_af": None, "gnomad_popmax_pop": "", "gnomad_hom": None,
              "gnomad_source": "", "gnomad_status": "absent"}
    _write_old_cache(tmp_path / "api_cache.json", {VID: absent})
    calls = fake_post([])
    assert _client(tmp_path).query_gnomad_variant(VID) == absent
    assert calls == []


def test_old_entry_offline_keeps_af_and_drops_popmax(tmp_path: Path, fake_post) -> None:
    cache = tmp_path / "api_cache.json"
    _write_old_cache(cache, {VID: _old_ok_entry()})
    fake_post([_Resp(400)])
    client = _client(tmp_path)
    res = client.query_gnomad_variant(VID)
    assert res["gnomad_status"] == "ok"
    assert res["gnomad_af"] == 0.002 and res["gnomad_hom"] == 0
    assert res["gnomad_popmax_af"] is None and res["gnomad_popmax_pop"] == ""
    # The old entry stays as it was, so a later online run queries it again
    assert "cache_schema" not in client._cache["gnomad_variants"][VID]
