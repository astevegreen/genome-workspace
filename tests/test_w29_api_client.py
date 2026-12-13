"""W-29: API client fails fast, caches only real answers, and saves its cache safely.

Synthetic data only; the HTTP layer is a fake, so nothing here touches the network.
"""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path
from typing import Any

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import lib.api_client as api_client  # noqa: E402
from lib.api_client import (  # noqa: E402
    BREAKER_THRESHOLD,
    GNOMAD_VARIANT_CACHE_SCHEMA,
    CachedAnnotationClient,
)


class _Resp:
    def __init__(self, status: int = 200, payload: Any = None, bad_json: bool = False) -> None:
        self.status_code = status
        self._payload = payload
        self._bad_json = bad_json

    def json(self) -> Any:
        if self._bad_json:
            raise ValueError("not json")
        return self._payload


class _Http:
    """Replays queued responses per call kind; once a queue is empty, `default` answers every further call."""

    def __init__(self, post: list[Any], get: list[Any], default: Any) -> None:
        self.post_q = list(post)
        self.get_q = list(get)
        self.default = default
        self.posts: list[dict] = []
        self.gets: list[str] = []

    def _next(self, q: list[Any]) -> Any:
        item = q.pop(0) if q else self.default
        if item is None:
            raise AssertionError("unexpected HTTP call")
        if isinstance(item, Exception):
            raise item
        return item

    def post(self, url, json=None, **_kw):
        self.posts.append({"url": url, "json": json})
        return self._next(self.post_q)

    def get(self, url, **_kw):
        self.gets.append(url)
        return self._next(self.get_q)

    def vep_posts(self) -> list[dict]:
        return [p for p in self.posts if "vep" in p["url"]]

    def gnomad_posts(self) -> list[dict]:
        return [p for p in self.posts if "gnomad" in p["url"]]


@pytest.fixture
def http(monkeypatch: pytest.MonkeyPatch):
    def install(post: list[Any] | None = None, get: list[Any] | None = None, default: Any = None) -> _Http:
        fake = _Http(post or [], get or [], default)
        monkeypatch.setattr(api_client.requests, "post", fake.post)
        monkeypatch.setattr(api_client.requests, "get", fake.get)
        monkeypatch.setattr(api_client.time, "sleep", lambda _s: None)
        return fake

    return install


def _client(tmp_path: Path, **kw: Any) -> CachedAnnotationClient:
    kw.setdefault("refresh", False)
    return CachedAnnotationClient(tmp_path / "cache" / "api.json", sleep_sec=0, **kw)


def _ok_variant() -> dict:
    return {"data": {"variant": {"variant_id": "1-100-A-G",
                                 "exome": {"ac": 4, "an": 1000, "homozygote_count": 0, "populations": []},
                                 "genome": None}}}


def _vep_item(vid: str, gene: str = "GENEA") -> dict:
    return {"id": vid, "transcript_consequences": [
        {"gene_symbol": gene, "canonical": 1, "impact": "HIGH", "consequence_terms": ["stop_gained"]}]}


def _vep_input(n: int) -> list[tuple[str, str, str, int, str, str]]:
    return [(f"v{i}", "GENEA", "1", 1000 + i, "A", "G") for i in range(n)]


# =========================================================================== ROB-8: circuit breaker


def test_gnomad_outage_trips_after_five_failures_and_skips_the_rest(tmp_path: Path, http, capsys) -> None:
    assert BREAKER_THRESHOLD == 5
    fake = http(default=ConnectionError("offline"))
    client = _client(tmp_path)
    results = [client.query_gnomad_variant(f"1-{i}-A-G") for i in range(20)]
    # 4 tries for the first call, the 5th failure is the first try of the second call, which then stops
    assert len(fake.posts) == 5
    assert all(r["gnomad_status"] == "api_error" and r["gnomad_af"] is None for r in results)
    assert client._cache["gnomad_variants"] == {} and client._dirty is False  # nothing cached as "absent"
    out = capsys.readouterr().out
    assert out.count("[api] gnomAD") == 1  # one console line, not one per call
    assert "not checked" in out and "absent" in out


def test_throttling_503_trips_the_breaker_too(tmp_path: Path, http) -> None:
    fake = http(default=_Resp(429))
    client = _client(tmp_path)
    for i in range(10):
        assert client.query_gnomad_variant(f"1-{i}-A-G")["gnomad_status"] == "api_error"
    assert len(fake.posts) == 5


def test_a_success_in_between_resets_the_failure_count(tmp_path: Path, http) -> None:
    fails = [_Resp(503)] * 4
    # a call that fails 4 times, one that answers, another 4 failures, one answer: never 5 in a row
    fake = http(post=fails + [_Resp(200, _ok_variant())] + fails + [_Resp(200, _ok_variant())])
    client = _client(tmp_path)
    assert client.query_gnomad_variant("1-1-A-G")["gnomad_status"] == "api_error"
    assert client.query_gnomad_variant("1-2-A-G")["gnomad_status"] == "ok"
    assert client.query_gnomad_variant("1-3-A-G")["gnomad_status"] == "api_error"
    assert client.query_gnomad_variant("1-4-A-G")["gnomad_status"] == "ok"
    assert len(fake.posts) == 10
    assert not client._tripped


def test_a_definitive_4xx_counts_as_the_service_being_up(tmp_path: Path, http) -> None:
    fake = http(post=[_Resp(503)] * 4 + [_Resp(400)] + [_Resp(503)] * 4, default=_Resp(503))
    client = _client(tmp_path)
    client.query_gnomad_variant("1-1-A-G")  # 4 failures
    client.query_gnomad_variant("1-2-A-G")  # a 400 answer resets the count
    client.query_gnomad_variant("1-3-A-G")  # 4 more failures: still under 5
    assert "gnomad" not in client._tripped
    assert len(fake.posts) == 9


def test_breaker_is_per_service(tmp_path: Path, http) -> None:
    fake = http(default=_Resp(503), get=[_Resp(200, {"id": "ENSG000009", "description": "gene z [Source:HGNC]"})] * 3)
    client = _client(tmp_path)
    for i in range(6):
        client.query_gnomad_variant(f"1-{i}-A-G")
    assert client._tripped == {"gnomad"}
    # gnomAD is skipped, but Ensembl is still asked
    res = client.query_gnomad_gene("GENEZ")
    assert res["gene_name"] == "gene z"
    assert len(fake.gets) == 1
    assert len(fake.gnomad_posts()) == 5  # no gene POST went to the skipped service


def test_ensembl_outage_trips_for_vep_and_lookup_together(tmp_path: Path, http, capsys) -> None:
    fake = http(default=ConnectionError("offline"))
    client = _client(tmp_path)
    res = client.query_ensembl_vep_batch(_vep_input(250))  # 3 batches
    assert {r["vep_status"] for r in res.values()} == {"api_error"} and len(res) == 250
    # batch 1 makes 4 tries; the first try of batch 2 is the 5th failure and opens the breaker; batch 3 is skipped
    assert len(fake.vep_posts()) == 5
    client.query_gnomad_gene("GENEA")  # gnomAD is still up in this run (it errors too, but is counted apart)
    assert capsys.readouterr().out.count("[api] Ensembl") == 1
    assert client._cache["ensembl_vep"] == {}


def test_breaker_can_be_turned_off(tmp_path: Path, http) -> None:
    fake = http(default=_Resp(503))
    client = _client(tmp_path, breaker_after=0)
    for i in range(3):
        client.query_gnomad_variant(f"1-{i}-A-G")
    assert len(fake.posts) == 12


def test_a_tripped_variant_with_an_older_cached_ok_entry_keeps_that_entry(tmp_path: Path, http) -> None:
    http(default=_Resp(503))
    client = _client(tmp_path)
    client._cache["gnomad_variants"]["1-9-A-G"] = {
        "gnomad_af": 0.002, "gnomad_popmax_af": 0.5, "gnomad_popmax_pop": "fin", "gnomad_hom": 0,
        "gnomad_source": "exome", "gnomad_status": "ok"}  # an older entry without a schema
    for i in range(6):
        client.query_gnomad_variant(f"1-{i}-A-G")
    res = client.query_gnomad_variant("1-9-A-G")
    assert res["gnomad_status"] == "ok" and res["gnomad_af"] == 0.002 and res["gnomad_popmax_af"] is None


# =========================================================================== ROB-9: only real answers are cached


@pytest.mark.parametrize("reply", [
    _Resp(200, {"message": "Down for maintenance"}),                              # no data at all
    _Resp(200, {"data": None}),                                                   # data null, no error
    _Resp(200, {"data": {}}),                                                     # data without a variant key
    _Resp(200, ["maintenance"]),                                                  # not a JSON object
    _Resp(200, {"errors": [{"message": "Service not found"}], "data": None}),    # "not found", but not the variant
    _Resp(200, {"errors": [{"message": "Page not found"}], "data": {"variant": None}}),
    _Resp(200, {"errors": [{"message": "Variant not found in dataset"}], "data": None}),  # longer text: not exact
    _Resp(200, {"errors": [{"message": "Variant not found"}, {"message": "Timeout"}], "data": None}),
    _Resp(200, bad_json=True),
])
def test_non_answers_are_not_cached_as_absent(tmp_path: Path, http, reply: _Resp) -> None:
    http(post=[reply])
    client = _client(tmp_path)
    res = client.query_gnomad_variant("1-5-C-T")
    assert res["gnomad_status"] == "api_error"
    assert client._cache["gnomad_variants"] == {} and client._dirty is False


def test_exact_variant_not_found_is_still_cached_as_absent(tmp_path: Path, http) -> None:
    fake = http(post=[_Resp(200, {"errors": [{"message": "Variant not found"}], "data": None})])
    client = _client(tmp_path)
    assert client.query_gnomad_variant("1-5-C-T")["gnomad_status"] == "absent"
    assert client._cache["gnomad_variants"]["1-5-C-T"]["gnomad_status"] == "absent"
    assert client.query_gnomad_variant("1-5-C-T")["gnomad_status"] == "absent"  # served from the cache
    assert len(fake.posts) == 1


def test_variant_not_found_match_ignores_case_and_edge_spaces_only(tmp_path: Path, http) -> None:
    http(post=[_Resp(200, {"errors": [{"message": " variant NOT found "}], "data": None})])
    assert _client(tmp_path).query_gnomad_variant("1-5-C-T")["gnomad_status"] == "absent"


def test_null_variant_without_errors_is_still_an_answer(tmp_path: Path, http) -> None:
    http(post=[_Resp(200, {"data": {"variant": None}})])
    client = _client(tmp_path)
    assert client.query_gnomad_variant("1-5-C-T")["gnomad_status"] == "absent"
    assert "1-5-C-T" in client._cache["gnomad_variants"]


def test_a_maintenance_reply_counts_toward_the_breaker(tmp_path: Path, http) -> None:
    fake = http(default=_Resp(200, {"message": "Down for maintenance"}))
    client = _client(tmp_path)
    for i in range(9):
        assert client.query_gnomad_variant(f"1-{i}-A-G")["gnomad_status"] == "api_error"
    assert len(fake.posts) == 5 and client._cache["gnomad_variants"] == {}


def test_graphql_error_replies_mean_the_service_is_up_and_never_trip_the_breaker(tmp_path: Path, http) -> None:
    reject = _Resp(200, {"errors": [{"message": "Invalid variant ID"}], "data": None})
    fake = http(default=reject)
    client = _client(tmp_path)
    for i in range(12):
        assert client.query_gnomad_variant(f"1-{i}-A-G")["gnomad_status"] == "api_error"
    assert len(fake.posts) == 12  # one try each: not retried, and gnomAD is never skipped
    assert not client._tripped and client._cache["gnomad_variants"] == {} and client._dirty is False


def test_graphql_errors_in_between_reset_the_failure_count(tmp_path: Path, http) -> None:
    reject = _Resp(200, {"errors": [{"message": "Syntax error"}], "data": None})
    fake = http(post=[_Resp(503)] * 4 + [reject] + [_Resp(503)] * 4)
    client = _client(tmp_path)
    for i in range(3):
        client.query_gnomad_variant(f"1-{i}-A-G")
    assert not client._tripped and len(fake.posts) == 9


@pytest.mark.parametrize("page", [
    _Resp(200, bad_json=True),                    # an HTML maintenance page
    _Resp(200, ["maintenance"]),
    _Resp(200, "Down for maintenance"),
    _Resp(200, {"message": "Down for maintenance"}),  # an object, but neither data nor errors
])
def test_five_maintenance_pages_in_a_row_trip_the_breaker(tmp_path: Path, http, capsys, page: _Resp) -> None:
    fake = http(default=page)
    client = _client(tmp_path)
    for i in range(9):
        assert client.query_gnomad_variant(f"1-{i}-A-G")["gnomad_status"] == "api_error"
    assert len(fake.posts) == 5 and client._tripped == {"gnomad"}
    assert capsys.readouterr().out.count("[api] gnomAD") == 1


def test_gene_graphql_error_is_not_retried_and_does_not_count(tmp_path: Path, http) -> None:
    reject = _Resp(200, {"errors": [{"message": "Internal server error"}], "data": None})
    fake = http(post=[reject] * 10, get=[_Resp(404)] * 10)
    client = _client(tmp_path)
    for i in range(10):
        assert client.query_gnomad_gene(f"GENE{i}")["gene_name"] == ""
    assert len(fake.gnomad_posts()) == 10 and not client._tripped
    assert client._cache["gnomad_genes"] == {}


@pytest.mark.parametrize("data", [None, {"gene": None}])
def test_exact_gene_not_found_is_a_real_answer(tmp_path: Path, http, data: Any) -> None:
    fake = http(post=[_Resp(200, {"errors": [{"message": " Gene NOT found "}], "data": data})],
                get=[_Resp(404)])
    client = _client(tmp_path)
    assert client.query_gnomad_gene("NOSUCH") == {"gene_name": "", "ensembl_id": "", "pLI": None, "LOEUF": None}
    assert len(fake.posts) == 1  # not retried
    assert "NOSUCH" in client._cache["gnomad_genes"]  # gnomAD answered, so the empty entry is a real answer
    assert client.query_gnomad_gene("NOSUCH")["gene_name"] == "" and len(fake.posts) == 1


def test_gene_not_found_with_another_error_is_not_cached(tmp_path: Path, http) -> None:
    http(post=[_Resp(200, {"errors": [{"message": "Gene not found"}, {"message": "Timeout"}], "data": None})],
         get=[_Resp(404)])
    client = _client(tmp_path)
    client.query_gnomad_gene("NOSUCH")
    assert client._cache["gnomad_genes"] == {}


def test_vep_error_object_means_the_service_is_up(tmp_path: Path, http) -> None:
    fake = http(default=_Resp(200, {"error": "Too many variants"}))
    client = _client(tmp_path)
    for _ in range(8):
        res = client.query_ensembl_vep_batch(_vep_input(1))
        assert res["v0"]["vep_status"] == "api_error"
    assert len(fake.vep_posts()) == 8 and not client._tripped and client._cache["ensembl_vep"] == {}


def test_vep_non_object_maintenance_replies_trip_the_breaker(tmp_path: Path, http) -> None:
    fake = http(default=_Resp(200, bad_json=True))
    client = _client(tmp_path)
    for _ in range(8):
        client.query_ensembl_vep_batch(_vep_input(1))
    assert len(fake.vep_posts()) == 5 and client._tripped == {"ensembl"}


def test_gene_maintenance_reply_is_not_cached(tmp_path: Path, http) -> None:
    http(post=[_Resp(200, {"data": None})] * 3, get=[_Resp(200, {"message": "maintenance"})] * 3)
    client = _client(tmp_path)
    assert client.query_gnomad_gene("GENEA")["gene_name"] == ""
    assert client._cache["gnomad_genes"] == {} and client._dirty is False


def test_gene_found_only_by_the_ensembl_fallback_is_not_cached_while_gnomad_is_down(tmp_path: Path, http) -> None:
    http(post=[_Resp(503)] * 3, get=[_Resp(200, {"id": "ENSG000009", "description": "gene a [Source:HGNC]"})])
    client = _client(tmp_path)
    res = client.query_gnomad_gene("GENEA")
    assert res["gene_name"] == "gene a" and res["pLI"] is None
    assert client._cache["gnomad_genes"] == {}  # no constraint data was ever seen: ask again next run


def test_gene_gnomad_answer_is_cached(tmp_path: Path, http) -> None:
    gene = {"data": {"gene": {"gene_id": "ENSG000001", "name": "gene a",
                              "gnomad_constraint": {"pLI": 0.5, "oe_lof_upper": 0.4}}}}
    http(post=[_Resp(200, gene)])
    client = _client(tmp_path)
    assert client.query_gnomad_gene("GENEA")["pLI"] == 0.5
    assert client._cache["gnomad_genes"]["GENEA"]["gene_name"] == "gene a"


def test_f18_schema_logic_is_untouched(tmp_path: Path, http) -> None:
    fake = http(post=[_Resp(200, _ok_variant())])
    client = _client(tmp_path)
    client._cache["gnomad_variants"]["1-100-A-G"] = {"gnomad_af": 0.9, "gnomad_status": "ok"}  # no cache_schema
    res = client.query_gnomad_variant("1-100-A-G")
    assert res["gnomad_status"] == "ok" and res["gnomad_af"] == 0.004
    assert client._cache["gnomad_variants"]["1-100-A-G"]["cache_schema"] == GNOMAD_VARIANT_CACHE_SCHEMA
    assert "cache_schema" not in res
    assert len(fake.posts) == 1
    client.query_gnomad_variant("1-100-A-G")  # current schema: reused
    assert len(fake.posts) == 1


# =========================================================================== S0308-8: variant missing from VEP reply


def test_variant_missing_from_a_200_vep_reply_is_not_checked_and_not_cached(tmp_path: Path, http) -> None:
    fake = http(post=[_Resp(200, [_vep_item("v0")]), _Resp(200, [_vep_item("v1"), _vep_item("v2")])])
    client = _client(tmp_path)
    res = client.query_ensembl_vep_batch(_vep_input(3))
    assert res["v0"]["vep_status"] == "ok" and res["v0"]["impact"] == "HIGH"
    assert res["v1"] == {"impact": "", "consequence": "", "hgvsc": "", "hgvsp": "", "vep_status": "api_error"}
    assert res["v2"]["vep_status"] == "api_error"
    assert set(client._cache["ensembl_vep"]) == {"v0|GENEA"}
    # The next run asks again for the two missing ones only
    res = client.query_ensembl_vep_batch(_vep_input(3))
    assert res["v0"]["vep_status"] == "ok" and res["v1"]["vep_status"] == "ok" and res["v2"]["vep_status"] == "ok"
    assert len(fake.vep_posts()) == 2
    assert fake.vep_posts()[1]["json"]["variants"] == ["1 1001 v1 A G . . .", "1 1002 v2 A G . . ."]


def test_vep_variant_with_no_consequence_in_its_gene_is_still_a_real_ok_answer(tmp_path: Path, http) -> None:
    http(post=[_Resp(200, [{"id": "v0", "transcript_consequences": []}])])
    client = _client(tmp_path)
    res = client.query_ensembl_vep_batch(_vep_input(1))
    assert res["v0"]["vep_status"] == "ok" and res["v0"]["impact"] == ""
    assert "v0|GENEA" in client._cache["ensembl_vep"]


@pytest.mark.parametrize("body", [{"error": "maintenance"}, "maintenance", ["not an object"], None])
def test_vep_non_list_reply_is_not_cached(tmp_path: Path, http, body: Any) -> None:
    http(post=[_Resp(200, body)])
    client = _client(tmp_path)
    res = client.query_ensembl_vep_batch(_vep_input(2))
    assert {r["vep_status"] for r in res.values()} == {"api_error"}
    assert client._cache["ensembl_vep"] == {} and client._dirty is False


def test_vep_reply_item_with_a_foreign_id_is_ignored(tmp_path: Path, http) -> None:
    http(post=[_Resp(200, [_vep_item("v0"), _vep_item("zz")])])
    client = _client(tmp_path)
    res = client.query_ensembl_vep_batch(_vep_input(1))
    assert set(res) == {"v0"} and set(client._cache["ensembl_vep"]) == {"v0|GENEA"}


# =========================================================================== ROB-10 / CODE-10: cache save and load


def test_save_writes_through_a_per_process_temp_and_os_replace(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    client = _client(tmp_path)
    client._cache["gnomad_genes"]["GENEA"] = {"gene_name": "a"}
    client._dirty = True
    seen: list[tuple[str, str]] = []
    real_replace = os.replace

    def spy(src, dst):
        seen.append((Path(src).name, Path(dst).name))
        return real_replace(src, dst)

    monkeypatch.setattr(api_client.os, "replace", spy)
    client.save()
    assert seen == [(f"api.json.{os.getpid()}.tmp", "api.json")]
    cache_dir = tmp_path / "cache"
    assert sorted(p.name for p in cache_dir.iterdir()) == ["api.json"]  # no temp file left behind
    assert json.loads((cache_dir / "api.json").read_text(encoding="utf-8"))["gnomad_genes"]["GENEA"]
    assert client._dirty is False


def test_a_failed_save_keeps_the_old_cache_and_leaves_no_temp_file(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    first = _client(tmp_path)
    first._cache["gnomad_genes"]["GENEA"] = {"gene_name": "a"}
    first._dirty = True
    first.save()

    second = _client(tmp_path)
    second._cache["gnomad_genes"]["GENEB"] = {"gene_name": "b"}
    second._dirty = True

    def boom(_src, _dst):
        raise OSError("disk full")

    monkeypatch.setattr(api_client.os, "replace", boom)
    with pytest.raises(OSError):
        second.save()
    cache_dir = tmp_path / "cache"
    assert sorted(p.name for p in cache_dir.iterdir()) == ["api.json"]
    assert set(json.loads((cache_dir / "api.json").read_text(encoding="utf-8"))["gnomad_genes"]) == {"GENEA"}
    assert second._dirty is True  # a later save in a finally block can try again


def test_save_in_a_finally_block_keeps_what_was_cached_before_a_crash(tmp_path: Path, http) -> None:
    http(post=[_Resp(200, _ok_variant())])
    client = _client(tmp_path)
    with pytest.raises(RuntimeError):
        try:
            client.query_gnomad_variant("1-100-A-G")
            raise RuntimeError("a later step crashed")
        finally:
            client.save()
    assert "1-100-A-G" in _client(tmp_path)._cache["gnomad_variants"]


@pytest.mark.parametrize("text", ["{not json", "[1, 2]", "", "\"a string\""])
def test_a_corrupt_cache_is_logged_and_backed_up_not_silently_dropped(tmp_path: Path, capsys, text: str) -> None:
    cache = tmp_path / "cache" / "api.json"
    cache.parent.mkdir()
    cache.write_text(text, encoding="utf-8")
    client = _client(tmp_path)
    assert client._cache["gnomad_variants"] == {} and client._dirty is False
    backups = [p for p in cache.parent.iterdir() if p.name.startswith("api.json.corrupt-")]
    assert len(backups) == 1
    assert backups[0].read_text(encoding="utf-8") == text  # the bytes are kept for inspection
    assert not cache.exists()
    out = capsys.readouterr().out
    assert "corrupt" in out and backups[0].name in out


def test_non_utf8_cache_is_backed_up_too(tmp_path: Path, capsys) -> None:
    cache = tmp_path / "cache" / "api.json"
    cache.parent.mkdir()
    cache.write_bytes(b"\xff\xfe\x00garbage")
    _client(tmp_path)
    backups = [p for p in cache.parent.iterdir() if p.name.startswith("api.json.corrupt-")]
    assert len(backups) == 1 and backups[0].read_bytes() == b"\xff\xfe\x00garbage"
    assert "corrupt" in capsys.readouterr().out


def test_two_corrupt_caches_in_one_second_do_not_overwrite_each_other_s_backup(tmp_path: Path) -> None:
    cache = tmp_path / "cache" / "api.json"
    cache.parent.mkdir()
    for text in ("{first", "{second"):
        cache.write_text(text, encoding="utf-8")
        _client(tmp_path)
    contents = sorted(p.read_text(encoding="utf-8") for p in cache.parent.iterdir())
    assert contents == ["{first", "{second"]


def test_a_good_cache_is_not_touched_by_the_corruption_check(tmp_path: Path, capsys) -> None:
    first = _client(tmp_path)
    first._cache["gnomad_genes"]["GENEA"] = {"gene_name": "a"}
    first._dirty = True
    first.save()
    again = _client(tmp_path)
    assert again._cache["gnomad_genes"]["GENEA"] == {"gene_name": "a"}
    assert [p.name for p in (tmp_path / "cache").iterdir()] == ["api.json"]
    assert capsys.readouterr().out == ""
