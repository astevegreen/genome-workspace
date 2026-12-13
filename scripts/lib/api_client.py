"""Cached external API clients for gnomAD v4 and Ensembl REST (gene lookup & VEP)."""

from __future__ import annotations

import datetime
import json
import os
import shutil
import time
from pathlib import Path
from typing import Any, Callable

import requests

GNOMAD_API = "https://gnomad.broadinstitute.org/api"
ENSEMBL_API = "https://rest.ensembl.org"
ENSEMBL_VEP_URL = f"{ENSEMBL_API}/vep/human/region"

GNOMAD_VARIANT_QUERY = """
query VariantInfo($variantId: String!, $datasetId: DatasetId!) {
  variant(variantId: $variantId, dataset: $datasetId) {
    variant_id
    exome {
      ac
      an
      af
      homozygote_count
      populations {
        id
        ac
        an
      }
    }
    genome {
      ac
      an
      af
      homozygote_count
      populations {
        id
        ac
        an
      }
    }
  }
}
"""

# Popmax counts only gnomAD's non-bottlenecked top-level groups, as gnomAD's own grpmax does. It leaves out
# ami, asj, fin, mid and remaining (oth in older releases): a founder frequency there must not read as the
# variant's highest group frequency. An allowlist also drops the XX/XY strata, sex-split groups such as afr_XX,
# sub-groups such as nfe_swe, and any group ID gnomAD adds later.
GNOMAD_POPMAX_GROUPS = frozenset({"afr", "amr", "eas", "nfe", "sas"})

# Each cached "ok" gnomAD variant entry carries this schema under _SCHEMA_KEY. The cache keeps the computed popmax,
# not the per-group counts, so an entry without the current schema is queried again rather than reused.
# 2: popmax over GNOMAD_POPMAX_GROUPS (F-18); entries written before it have no key.
GNOMAD_VARIANT_CACHE_SCHEMA = 2
_SCHEMA_KEY = "cache_schema"

GNOMAD_GENE_QUERY = """
query GeneConstraint($geneSymbol: String!, $referenceGenome: ReferenceGenomeId!) {
  gene(gene_symbol: $geneSymbol, reference_genome: $referenceGenome) {
    symbol
    gene_id
    name
    gnomad_constraint {
      pLI
      oe_lof_upper
      oe_mis_upper
    }
  }
}
"""


# HTTP statuses worth another try; any other non-200 status is a definitive answer from the service.
_RETRYABLE_STATUSES = (429, 500, 502, 503, 504)

# Circuit breaker: after this many consecutive failed requests to one service (gnomAD, Ensembl), the rest of its
# calls this run are skipped. One gnomAD or VEP call already makes 4 tries with backoff, so 5 in a row means one whole
# call failed and the next one confirmed it, while a single 503 followed by a success never trips it. 0 turns it off.
BREAKER_THRESHOLD = 5
_SERVICE_LABELS = {"gnomad": "gnomAD", "ensembl": "Ensembl"}

# The one error text gnomAD sends for a variant it does not hold; matched whole, never as a substring.
GNOMAD_NOT_FOUND_MESSAGE = "variant not found"
GNOMAD_GENE_NOT_FOUND_MESSAGE = "gene not found"


class _Rejected(Exception):
    """A parser's signal: the service answered with a JSON error of its own. Not an outage, not retried, not cached."""


def _backoff(attempt: int, attempts: int) -> None:
    """Sleep before the next retry; never after the final attempt, when nothing follows."""
    if attempt < attempts - 1:
        time.sleep(1.5 * (2 ** attempt))


class CachedAnnotationClient:
    """Disk-backed JSON cache for gnomAD v4 & Ensembl API lookups with TTL, retries and a circuit breaker.

    Only real answers are cached. An outage, a throttle, a maintenance page or a skipped call comes back as
    "api_error" and is never written to the cache, so a later run asks again.
    """

    def __init__(
        self,
        cache_path: Path,
        sleep_sec: float = 0.35,
        max_age_days: int = 365,
        refresh: bool | None = None,
        breaker_after: int = BREAKER_THRESHOLD,
    ) -> None:
        self.cache_path = cache_path
        self.sleep_sec = sleep_sec
        self._dirty = False
        self._breaker_after = breaker_after
        self._failures: dict[str, int] = {}
        self._tripped: set[str] = set()
        now_iso = datetime.datetime.now(datetime.timezone.utc).isoformat()
        self._cache: dict[str, Any] = {
            "_meta": {"created_at": now_iso, "updated_at": now_iso},
            "gnomad_variants": {},
            "gnomad_genes": {},
            "ensembl_vep": {},
        }
        force_refresh = (
            refresh
            if refresh is not None
            else os.environ.get("REFRESH_API_CACHE", "").strip() in ("1", "true", "yes")
        )
        if not force_refresh and cache_path.exists():
            loaded = self._read_cache_file()
            if loaded is not None:
                meta = loaded.get("_meta") if isinstance(loaded.get("_meta"), dict) else {}
                created_str = meta.get("created_at")
                expired = False
                if created_str and max_age_days > 0:
                    try:
                        created_dt = datetime.datetime.fromisoformat(created_str)
                        if created_dt.tzinfo is None:
                            created_dt = created_dt.replace(tzinfo=datetime.timezone.utc)
                        age_days = (datetime.datetime.now(datetime.timezone.utc) - created_dt).days
                        if age_days >= max_age_days:
                            expired = True
                    except Exception:
                        pass
                if not expired:
                    if created_str:
                        self._cache["_meta"] = meta
                    else:
                        # Without created_at the cache would never expire: keep the fresh _meta
                        # (clock starts now) and mark dirty so save() records it
                        self._dirty = True
                    for k in ("gnomad_variants", "gnomad_genes", "ensembl_vep"):
                        if isinstance(loaded.get(k), dict):
                            self._cache[k] = loaded[k]
                else:
                    self._dirty = True
        elif force_refresh:
            self._dirty = True

    def _read_cache_file(self) -> dict[str, Any] | None:
        """Read the cache file. A corrupt one is logged and moved to `<name>.corrupt-<timestamp>`, never ignored."""
        try:
            text = self.cache_path.read_text(encoding="utf-8")
        except OSError as exc:
            print(f"[api] cannot read the API cache {self.cache_path.name} ({exc}); starting with an empty cache.")
            return None
        except UnicodeDecodeError:
            return self._quarantine_corrupt_cache("it is not valid UTF-8 text")
        try:
            loaded = json.loads(text)
        except ValueError as exc:
            return self._quarantine_corrupt_cache(f"it is not valid JSON ({exc})")
        if not isinstance(loaded, dict):
            return self._quarantine_corrupt_cache("its top level is not a JSON object")
        return loaded

    def _quarantine_corrupt_cache(self, reason: str) -> None:
        stamp = datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%SZ")
        backup = self.cache_path.with_name(f"{self.cache_path.name}.corrupt-{stamp}")
        n = 1
        while backup.exists():
            backup = self.cache_path.with_name(f"{self.cache_path.name}.corrupt-{stamp}-{n}")
            n += 1
        try:
            shutil.move(str(self.cache_path), str(backup))
            where = f"saved as {backup.name}"
        except OSError as exc:
            where = f"and could not be backed up ({exc})"
        print(
            f"[api] the API cache {self.cache_path.name} is corrupt: {reason}. "
            f"It was {where}; starting with an empty cache, so every lookup is asked again."
        )
        return None

    def save(self) -> None:
        """Write the cache atomically: a per-process temp file, then os.replace. Call it from a finally block."""
        if not self._dirty:
            return
        self._cache["_meta"]["updated_at"] = datetime.datetime.now(datetime.timezone.utc).isoformat()
        self.cache_path.parent.mkdir(parents=True, exist_ok=True)
        tmp = self.cache_path.with_name(f"{self.cache_path.name}.{os.getpid()}.tmp")
        try:
            tmp.write_text(json.dumps(self._cache, indent=2), encoding="utf-8")
            os.replace(tmp, self.cache_path)
        except BaseException:
            tmp.unlink(missing_ok=True)
            raise
        self._dirty = False

    # ------------------------------------------------------------------ circuit breaker and request loop

    def _note_failure(self, service: str) -> None:
        """Count one failed request; after `breaker_after` in a row, skip the rest of the service's calls."""
        n = self._failures.get(service, 0) + 1
        self._failures[service] = n
        if self._breaker_after > 0 and n >= self._breaker_after and service not in self._tripped:
            self._tripped.add(service)
            label = _SERVICE_LABELS.get(service, service)
            print(
                f"[api] {label}: {n} requests in a row failed (offline, throttled or down). "
                f"Skipping the remaining {label} calls this run; they read \"not checked\", never \"absent\", "
                f"and nothing is cached for them."
            )

    def _note_answer(self, service: str) -> None:
        self._failures[service] = 0

    def _call(
        self,
        service: str,
        send: Callable[[], Any],
        *,
        attempts: int,
        throttle: float,
        parse: Callable[[Any], Any],
        retry_unusable: bool = True,
    ) -> Any:
        """Send with retry/backoff and return `parse(response)` for the first usable 200, else None.

        `parse` raises for a 200 that is not a usable answer. Only these count as failures for the breaker: a transport
        error, a retryable status, and a 200 whose body is not a JSON object (a maintenance page). A parser that
        raises `_Rejected` saw a JSON error from the service itself: the service is up, so the call returns None
        at once without a retry and without counting. A definitive non-retryable status (e.g. 400, 404) is the
        same. None also comes back when the breaker has skipped the service.
        """
        if service in self._tripped:
            return None
        for attempt in range(attempts):
            try:
                resp = send()
                time.sleep(throttle)
            except Exception:
                resp = None
            if resp is not None and resp.status_code == 200:
                try:
                    value = parse(resp)
                except _Rejected:
                    self._note_answer(service)
                    return None
                except Exception:
                    value = None
                if value is not None:
                    self._note_answer(service)
                    return value
                self._note_failure(service)
                if not retry_unusable:
                    return None
            elif resp is not None and resp.status_code not in _RETRYABLE_STATUSES:
                self._note_answer(service)
                return None
            else:
                self._note_failure(service)
            if service in self._tripped:
                return None
            _backoff(attempt, attempts)
        return None

    def query_gnomad_variant(self, variant_id: str) -> dict[str, Any]:
        """Fetch gnomAD v4 AF, popmax (over GNOMAD_POPMAX_GROUPS), and homozygote count with explicit status."""
        if variant_id.startswith("MT-"):
            return {
                "gnomad_af": None,
                "gnomad_popmax_af": None,
                "gnomad_popmax_pop": "",
                "gnomad_hom": None,
                "gnomad_source": "",
                "gnomad_status": "not_applicable",
            }
        cached = self._cache["gnomad_variants"].get(variant_id)
        if cached and (
            cached.get("gnomad_status") == "absent"  # no popmax in it, so any schema will do
            or (cached.get("gnomad_status") == "ok" and cached.get(_SCHEMA_KEY) == GNOMAD_VARIANT_CACHE_SCHEMA)
        ):
            return {k: v for k, v in cached.items() if k != _SCHEMA_KEY}

        out = self._fetch_gnomad_variant(variant_id)
        if out["gnomad_status"] == "api_error" and cached and cached.get("gnomad_status") == "ok":
            # An older-schema entry still holds a good AF and homozygote count; only its popmax used other groups.
            # Offline, keep those rather than turn a cached answer into an API error, and leave popmax unknown.
            stale = {k: v for k, v in cached.items() if k != _SCHEMA_KEY}
            stale.update(gnomad_popmax_af=None, gnomad_popmax_pop="")
            return stale
        return out

    def _fetch_gnomad_variant(self, variant_id: str) -> dict[str, Any]:
        """Query gnomAD for one variant and cache an "ok" or "absent" answer; "api_error" is not cached.

        "absent" is cached only for a real answer: the exact "Variant not found" error, or a reply that carries
        `data.variant: null`. A maintenance page, a garbled body or any other error text is "api_error".
        """
        out: dict[str, Any] = {
            "gnomad_af": None,
            "gnomad_popmax_af": None,
            "gnomad_popmax_pop": "",
            "gnomad_hom": None,
            "gnomad_source": "",
            "gnomad_status": "api_error",
        }
        variables = {"variantId": variant_id, "datasetId": "gnomad_r4"}
        answer = self._call(
            "gnomad",
            lambda: requests.post(
                GNOMAD_API, json={"query": GNOMAD_VARIANT_QUERY, "variables": variables}, timeout=20
            ),
            attempts=4,
            throttle=self.sleep_sec,
            parse=_parse_gnomad_variant_reply,
            retry_unusable=False,
        )
        if answer is None:
            return out  # no usable answer (or the service is skipped): "not checked", nothing cached
        try:
            data = answer["variant"]
            if not data:
                # gnomAD answered, and does not hold this variant
                out["gnomad_status"] = "absent"
                self._cache["gnomad_variants"][variant_id] = dict(out)
                self._dirty = True
                return out

            ex = data.get("exome")
            ge = data.get("genome")
            ac_tot = (ex["ac"] if ex else 0) + (ge["ac"] if ge else 0)
            an_tot = (ex["an"] if ex else 0) + (ge["an"] if ge else 0)
            # A null homozygote_count used to raise TypeError and turn a good AF into api_error;
            # report the count as unknown (None) instead
            homs = [b.get("homozygote_count", 0) for b in (ex, ge) if b]
            hom_tot = None if any(h is None for h in homs) else sum(homs)
            if an_tot > 0:
                out["gnomad_af"] = round(ac_tot / an_tot, 6)
                out["gnomad_hom"] = hom_tot
                out["gnomad_source"] = "+".join(
                    s for s, obj in (("exome", ex), ("genome", ge)) if obj
                )
                out["gnomad_status"] = "ok"
            else:
                out["gnomad_status"] = "absent"

            pop_ac: dict[str, int] = {}
            pop_an: dict[str, int] = {}
            for block in (ex, ge):
                if not block:
                    continue
                for p in block.get("populations") or []:
                    pid = p.get("id") or ""
                    if pid not in GNOMAD_POPMAX_GROUPS:
                        continue
                    pop_ac[pid] = pop_ac.get(pid, 0) + (p.get("ac") or 0)
                    pop_an[pid] = pop_an.get(pid, 0) + (p.get("an") or 0)
            best_af = -1.0
            best_pop = ""
            for pid, an in pop_an.items():
                if an >= 100:
                    af = pop_ac[pid] / an
                    if af > best_af:
                        best_af = af
                        best_pop = pid
            if best_af >= 0:
                out["gnomad_popmax_af"] = round(best_af, 6)
                out["gnomad_popmax_pop"] = best_pop

            self._cache["gnomad_variants"][variant_id] = {**out, _SCHEMA_KEY: GNOMAD_VARIANT_CACHE_SCHEMA}
            self._dirty = True
        except Exception:
            pass
        return out

    def query_gnomad_gene(self, gene_symbol: str) -> dict[str, Any]:
        """Fetch gnomAD gene constraint (pLI/LOEUF) with retry/backoff & Ensembl REST fallback."""
        out: dict[str, Any] = {"gene_name": "", "ensembl_id": "", "pLI": None, "LOEUF": None}
        if not gene_symbol:
            return out
        cached = self._cache["gnomad_genes"].get(gene_symbol)
        if cached:
            return dict(cached)

        gnomad_reply = self._call(
            "gnomad",
            lambda: requests.post(
                GNOMAD_API,
                json={
                    "query": GNOMAD_GENE_QUERY,
                    "variables": {"geneSymbol": gene_symbol, "referenceGenome": "GRCh38"},
                },
                timeout=15,
            ),
            attempts=3,
            throttle=self.sleep_sec,
            parse=_parse_gnomad_gene_reply,
        )
        # Only a parsed answer counts: a garbled or maintenance 200 must not get an empty entry cached
        gnomad_answered = gnomad_reply is not None
        g = gnomad_reply["gene"] if gnomad_reply else None
        if g:
            out["gene_name"] = g.get("name") or ""
            out["ensembl_id"] = g.get("gene_id") or ""
            c = g.get("gnomad_constraint") or {}
            if c.get("pLI") is not None:
                out["pLI"] = round(float(c["pLI"]), 3)
            if c.get("oe_lof_upper") is not None:
                out["LOEUF"] = round(float(c["oe_lof_upper"]), 3)

        if not out["gene_name"]:
            j = self._call(
                "ensembl",
                lambda: requests.get(
                    f"{ENSEMBL_API}/lookup/symbol/homo_sapiens/{gene_symbol}",
                    headers={"Accept": "application/json"},
                    timeout=10,
                ),
                attempts=3,
                throttle=self.sleep_sec,
                parse=_parse_ensembl_lookup_reply,
            )
            if j is not None:
                out["gene_name"] = (j.get("description") or "").split(" [Source:")[0]
                out["ensembl_id"] = j.get("id") or out["ensembl_id"]

        # A fallback answer from Ensembl alone has no constraint scores: cache it only when gnomAD answered too,
        # so a gnomAD outage does not freeze "no constraint data" for the cache's whole lifetime
        if gnomad_answered:
            self._cache["gnomad_genes"][gene_symbol] = dict(out)
            self._dirty = True
        return out

    def query_ensembl_vep_batch(
        self,
        variants: list[tuple[str, str, str, int, str, str]],
    ) -> dict[str, dict[str, Any]]:
        """
        Batch-annotate variants via Ensembl VEP POST /vep/human/region with retry/backoff.
        Input tuples: (variant_id, target_gene, chrom, pos, ref, alt).
        Returns {variant_id: {impact, consequence, hgvsc, hgvsp, vep_status}}.
        """
        results: dict[str, dict[str, Any]] = {}
        to_fetch: list[tuple[str, str, str]] = []  # (vid, target_gene, vep_line)

        for vid, gene, chrom, pos, ref, alt in variants:
            cache_key = f"{vid}|{gene}"
            cached = self._cache["ensembl_vep"].get(cache_key)
            if cached is not None and cached.get("vep_status", "ok") == "ok":
                entry = dict(cached)
                entry.setdefault("vep_status", "ok")
                results[vid] = entry
            else:
                to_fetch.append((vid, gene, f"{chrom} {pos} {vid} {ref} {alt} . . ."))

        gene_by_vid = {vid: gene for vid, gene, _ in to_fetch}
        for i in range(0, len(to_fetch), 100):
            batch = to_fetch[i : i + 100]
            vep_lines = [x[2] for x in batch]
            items = self._call(
                "ensembl",
                lambda: requests.post(
                    ENSEMBL_VEP_URL,
                    headers={"Content-Type": "application/json", "Accept": "application/json"},
                    json={"variants": vep_lines, "canonical": 1, "hgvs": 1},
                    timeout=35,
                ),
                attempts=4,
                throttle=0.25,
                parse=_parse_vep_reply,
                retry_unusable=False,
            )
            if items is None:
                for vid, _, _ in batch:
                    results[vid] = _vep_not_checked()
                continue

            try:
                # Build into locals first: a reply that breaks half way must leave no partial cache entries
                batch_results: dict[str, dict[str, Any]] = {}
                for item in items:
                    vid = item.get("id", "")
                    if vid not in gene_by_vid:
                        continue
                    target_gene = gene_by_vid[vid]
                    best_tc = None
                    for tc in item.get("transcript_consequences") or []:
                        if tc.get("gene_symbol") == target_gene and tc.get("canonical") == 1:
                            best_tc = tc
                            break
                    if best_tc is None:
                        for tc in item.get("transcript_consequences") or []:
                            if tc.get("gene_symbol") == target_gene:
                                best_tc = tc
                                break
                    batch_results[vid] = (
                        {
                            "impact": best_tc.get("impact", ""),
                            "consequence": ",".join(best_tc.get("consequence_terms") or []),
                            "hgvsc": best_tc.get("hgvsc", ""),
                            "hgvsp": best_tc.get("hgvsp", ""),
                            "vep_status": "ok",
                        }
                        if best_tc
                        else {
                            "impact": "",
                            "consequence": "",
                            "hgvsc": "",
                            "hgvsp": "",
                            "vep_status": "ok",
                        }
                    )
            except Exception:
                for vid, _, _ in batch:
                    results[vid] = _vep_not_checked()
                continue

            for vid, gene, _ in batch:
                info = batch_results.get(vid)
                if info is None:
                    # VEP answered but left this variant out: not checked, and not cached as "no impact"
                    results[vid] = _vep_not_checked()
                else:
                    results[vid] = info
                    self._cache["ensembl_vep"][f"{vid}|{gene}"] = dict(info)
                    self._dirty = True
        return results


def _vep_not_checked() -> dict[str, Any]:
    """The VEP entry for a variant that got no usable answer. Callers read "api_error" as not assessed."""
    return {"impact": "", "consequence": "", "hgvsc": "", "hgvsp": "", "vep_status": "api_error"}


def _json_object(resp: Any) -> dict[str, Any]:
    payload = resp.json()
    if not isinstance(payload, dict):
        raise ValueError("reply is not a JSON object")
    return payload


def _all_messages_are(errors: Any, expected: str) -> bool:
    """True when every GraphQL error message is exactly `expected` (case and edge spaces ignored)."""
    messages = [str(e.get("message", "")).strip().lower() if isinstance(e, dict) else "" for e in errors]
    return bool(messages) and all(m == expected for m in messages)


def _parse_gnomad_variant_reply(resp: Any) -> dict[str, Any]:
    """Return {"variant": <dict or None>} for a real gnomAD answer.

    Real answers: a `data` object that has a `variant` key (null when gnomAD holds no such variant), or the
    errors-only reply whose every message is exactly "Variant not found". Raises `_Rejected` for any other
    GraphQL `errors` reply (the service is up; it just refused this variant) and ValueError for a body that is
    not a JSON object or has neither errors nor data.variant (a maintenance page).
    """
    payload = _json_object(resp)
    data = payload.get("data")
    variant = data.get("variant") if isinstance(data, dict) else None
    errors = payload.get("errors")
    if errors:
        if variant:
            return {"variant": variant}
        if _all_messages_are(errors, GNOMAD_NOT_FOUND_MESSAGE):
            return {"variant": None}
        raise _Rejected("gnomAD returned an error that is not 'Variant not found'")
    if isinstance(data, dict) and "variant" in data:
        return {"variant": variant}
    raise ValueError("gnomAD reply has no data.variant")


def _parse_gnomad_gene_reply(resp: Any) -> dict[str, Any]:
    """Return {"gene": <dict or None>} for a real answer; the exact "Gene not found" error means gene None."""
    payload = _json_object(resp)
    data = payload.get("data")
    errors = payload.get("errors")
    if isinstance(data, dict) and data.get("gene"):
        return {"gene": data["gene"]}
    if errors:
        if _all_messages_are(errors, GNOMAD_GENE_NOT_FOUND_MESSAGE):
            return {"gene": None}
        raise _Rejected("gnomAD returned an error that is not 'Gene not found'")
    if isinstance(data, dict) and "gene" in data:
        return {"gene": None}
    raise ValueError("gnomAD gene reply has no data.gene")


def _parse_ensembl_lookup_reply(resp: Any) -> dict[str, Any]:
    j = _json_object(resp)
    if not j.get("id"):
        raise ValueError("Ensembl lookup reply has no id")
    return j


def _parse_vep_reply(resp: Any) -> list[dict[str, Any]]:
    items = resp.json()
    if isinstance(items, dict) and items.get("error"):
        raise _Rejected("Ensembl returned an error object")  # the service answered; it refused this batch
    if not isinstance(items, list) or not all(isinstance(i, dict) for i in items):
        raise ValueError("VEP reply is not a list of objects")
    return items


def format_af(af: float | None, status: str | None = None) -> str:
    """Format allele frequency while never confusing API errors / unqueried with 'absent'."""
    if status == "api_error":
        return "API error"
    if status == "not_applicable":
        return "N/A (MT)"
    if af is None:
        if status == "absent":
            return "absent"
        return "not queried"
    if af == 0:
        return "0"
    if af < 0.0001:
        return f"{af:.2e}"
    return f"{af:.4%}"
