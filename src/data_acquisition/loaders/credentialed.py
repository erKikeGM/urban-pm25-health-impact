"""Credentialed sources: Copernicus ADS and CDS retrieval jobs and the OpenAQ v3 API.

Keys are read from the environment only (``--env-file`` loads them into the process
environment; never from a repository file). They travel only in request headers and are
never logged or written to provenance; server messages are passed through ``scrub``
before they reach an outcome. A missing key yields status ``credential_missing``, which
does not fail the run.
"""
from __future__ import annotations

import calendar
import csv
import dataclasses
import datetime as dt
import json
import math
import urllib.parse
from collections import deque
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable, Iterator, Optional

from .base import Loader, Outcome, Target, scrub, sha256_file
from .http import HostBusy, Response, RobotsDisallowed, SizeCapExceeded


def snap_area(bbox: tuple[float, float, float, float], step: float) -> list[float]:
    """Copernicus ``area`` [N, W, S, E] grown outward to multiples of ``step`` degrees.

    Needed because the EAC4 costing call rejected the raw London bbox with "request area
    contains no grid points" on its 0.75 degree grid (2026-10-14).
    """
    west, south, east, north = bbox
    return [round(math.ceil(north / step) * step, 4), round(math.floor(west / step) * step, 4),
            round(math.floor(south / step) * step, 4), round(math.ceil(east / step) * step, 4)]


# Header read from the official client, ecmwf-datastores-client 0.5.3 (the library behind
# cdsapi 0.7), ecmwf/datastores/client.py ``_get_headers``, on 2026-10-14.
COPERNICUS_TOKEN_HEADER = "PRIVATE-TOKEN"
POLL_FIRST_S, POLL_MAX_S = 30.0, 120.0  # wait before each status request, growing by half each time
JOB_RUNNING = ("accepted", "running")
JOB_ENDED_BADLY = ("failed", "rejected", "dismissed", "deleted")


@dataclass
class JobTarget(Target):
    """A Copernicus retrieval: POST ``data`` to ``url``, poll the job, download its asset."""

    dataset_page: str = ""


class JobEnded(Exception):
    """Carries the outcome of a retrieval job that produced no file."""

    def __init__(self, outcome: Outcome) -> None:
        super().__init__(outcome.status)
        self.outcome = outcome


def link_href(doc: dict[str, Any], rel: str) -> str:
    return next((str(x["href"]) for x in doc.get("links", []) if x.get("rel") == rel and x.get("href")), "")


def error_message(resp: Response) -> str:
    """``title`` and ``detail`` of an OGC API error document, else the start of the body."""
    try:
        doc = json.loads(resp.body)
    except ValueError:
        return resp.body[:300].decode("utf-8", errors="replace")
    if not isinstance(doc, dict):
        return str(doc)[:300]
    return " ".join(str(doc[k]) for k in ("title", "detail") if doc.get(k)) or json.dumps(doc)[:300]


class CopernicusStoreLoader(Loader):
    """ADS or CDS dataset: catalogue record, an anonymous costing call, then one retrieval
    job per period when the token is set.

    Catalogue and costing answered without a token on 2026-10-14; submitting a request
    (``.../processes/<id>/execution``) returned 401 without one.
    """

    url_env = key_env = dataset = default_api = register_url = variable = resolution = ""
    grid_step = 0.1

    def api(self) -> str:
        return (self.env(self.url_env) or self.default_api).rstrip("/")

    def periods(self) -> list[Any]:
        raise NotImplementedError

    def period_label(self, period: Any) -> str:
        raise NotImplementedError

    def request_body(self, period: Any) -> dict:
        raise NotImplementedError

    def dataset_page(self) -> str:
        site = self.api().removesuffix("/api")
        # The anchor is the one named in the live 403 refusal (2026-10-14).
        return f"{site}/datasets/{self.dataset}?tab=download#manage-licences"

    def job_filename(self, period: Any) -> str:
        body = self.request_body(period)
        area = "_".join(f"{v:g}" for v in body["area"])
        ext = ".zip" if body["data_format"].endswith("zip") or body.get("download_format") == "zip" else ".nc"
        return f"{self.dataset}_{self.variable}_area{area}_{self.period_label(period)}{ext}"

    def costing_filename(self, year: str) -> str:
        return f"{self.dataset}_costing_{self.ctx.city.city_id}_{year}.json"

    def plan(self) -> list[str]:
        first = self.periods()[0]
        return [f"GET {self.api()}/catalogue/v1/collections/{self.dataset}",
                f"POST {self.api()}/retrieve/v1/processes/{self.dataset}/costing "
                f"(area {snap_area(self.ctx.city.bbox, self.grid_step)})",
                f"retrieval needs {self.key_env} (header {COPERNICUS_TOKEN_HEADER}); one job per period, "
                f"{len(self.periods())} job(s): {', '.join(self.period_label(p) for p in self.periods())}",
                f"first file: {self.job_filename(first)}",
                f"the licence must be accepted once at {self.dataset_page()}"]

    def resolve(self) -> list[Target | Outcome]:
        api, periods = self.api(), self.periods()
        year = self.period_label(periods[0])[:4]
        body = json.dumps({"inputs": self.request_body(periods[0])}).encode()
        process = f"{api}/retrieve/v1/processes/{self.dataset}"
        items: list[Target | Outcome] = [
            Target(url=f"{api}/catalogue/v1/collections/{self.dataset}", filename=f"{self.dataset}_catalogue.json",
                   landing_url=self.row["source_url"], head_ok=False),  # HEAD answered 405 on 2026-10-14
            Target(url=f"{process}/costing", filename=self.costing_filename(year),
                   method="POST", data=body, headers={"Content-Type": "application/json"},
                   landing_url=self.row["source_url"], years=year, note="read-only costing query"),
        ]
        key = self.env(self.key_env)
        if not key:
            items.append(Outcome("_retrieve", f"{process}/execution", "credential_missing",
                                 note=f"{self.key_env} not set; register at {self.register_url} and accept the "
                                      "dataset licence in the web UI"))
            return items
        headers = {"Content-Type": "application/json", COPERNICUS_TOKEN_HEADER: key}
        for period in periods:
            items.append(JobTarget(
                url=f"{process}/execution", filename=self.job_filename(period), method="POST",
                data=json.dumps({"inputs": self.request_body(period)}).encode(), headers=headers,
                landing_url=self.row["source_url"], resolution=self.resolution, years=self.period_label(period),
                head_ok=False, note="retrieval job", dataset_page=self.dataset_page()))
        return items

    def _probe_one(self, t: Target) -> Outcome:
        if isinstance(t, JobTarget):
            return Outcome(t.filename, t.url, "not_probed", note="a probe never submits a retrieval job; use --fetch")
        return super()._probe_one(t)

    def _download(self, t: Target, dest: Path) -> Outcome:
        if not isinstance(t, JobTarget):
            return super()._download(t, dest)
        session = self.ctx.session
        started = session.clock()
        try:
            job_id, status_doc = self._submit(t)
            status_doc = self._wait(t, job_id, status_doc, started)
            asset = self._asset(t, job_id, status_doc)
        except JobEnded as end:
            return end.outcome
        except HostBusy:
            raise
        except RobotsDisallowed as err:
            return Outcome(t.filename, t.url, "skipped_robots", error=str(err), note=t.note)
        except SizeCapExceeded as err:
            return Outcome(t.filename, t.url, "skipped_size", error=str(err), note="rerun with --allow-large")
        except Exception as err:
            return Outcome(t.filename, t.url, "failed", error=f"{type(err).__name__}: {self._scrub(str(err))}")
        href = urllib.parse.urljoin(self._monitor(job_id, status_doc), str(asset["href"]))
        size = int(asset["file:size"]) if str(asset.get("file:size", "")).isdigit() else None
        note = f"job {job_id} succeeded after {session.clock() - started:.0f} s; asset {asset.get('type', '')}"
        if size is not None and size > session.remaining():
            return Outcome(t.filename, href, "skipped_size", bytes=size,
                           note=f"{note}; asset of {size} bytes exceeds remaining budget {session.remaining()}; "
                                "rerun with --allow-large")
        # The asset is fetched without the token, as the official client does (no headers on download).
        out = super()._download(Target(url=href, filename=t.filename, note=note), dest)
        if out.status == "ok" and size is not None and out.bytes != size:
            dest.unlink(missing_ok=True)
            return Outcome(t.filename, out.url, "failed", out.http_status, content_type=out.content_type,
                           error=f"asset is {out.bytes} bytes, results document said {size}", note=note)
        return out

    def _write_provenance(self, t: Target, out: Outcome, fetched_at: str) -> None:
        if isinstance(t, JobTarget) and out.url != t.url:
            t = dataclasses.replace(t, method="GET")  # the outcome is of a poll or the asset download
        super()._write_provenance(t, out, fetched_at)

    def _scrub(self, text: str) -> str:
        return scrub(text, [self.env(self.key_env)])

    def _token_headers(self, t: JobTarget) -> dict[str, str]:
        return {COPERNICUS_TOKEN_HEADER: t.headers[COPERNICUS_TOKEN_HEADER]}

    def _failed(self, t: JobTarget, resp: Response, step: str) -> JobEnded:
        return JobEnded(Outcome(t.filename, t.url, "failed", resp.status,
                                error=f"HTTP {resp.status} at {step}: {self._scrub(error_message(resp))}"))

    def _submit(self, t: JobTarget) -> tuple[str, dict[str, Any]]:
        resp = self.ctx.session.request("POST", t.url, t.headers, t.data)
        if resp.status == 403 and "licen" in resp.body.decode("utf-8", errors="replace").lower():
            raise JobEnded(Outcome(t.filename, t.url, "licence_required", resp.status,
                                   error=self._scrub(error_message(resp)),
                                   note=f"log in and accept the licence at {t.dataset_page}, then rerun"))
        if resp.status not in (200, 201):
            raise self._failed(t, resp, "submission")
        doc = json.loads(resp.body)
        return str(doc.get("jobID", "")), doc

    def _monitor(self, job_id: str, doc: dict[str, Any]) -> str:
        return (link_href(doc, "monitor") or link_href(doc, "self")
                or f"{self.api()}/retrieve/v1/jobs/{job_id}")

    def _wait(self, t: JobTarget, job_id: str, doc: dict[str, Any], started: float) -> dict[str, Any]:
        """Poll until the job leaves ``accepted``/``running``; first wait 30 s, then 1.5 times longer, at most 120 s."""
        session, delay, monitor = self.ctx.session, POLL_FIRST_S, self._monitor(job_id, doc)
        doc = {"status": "accepted", **doc}  # a submission reply without a status is still queued
        while doc.get("status") in JOB_RUNNING:
            waited = session.clock() - started
            if waited + delay > self.ctx.job_timeout_s:
                raise JobEnded(Outcome(t.filename, monitor, "failed",
                                       error=f"job {job_id} still {doc.get('status')} after {waited:.0f} s "
                                             f"(timeout {self.ctx.job_timeout_s:.0f} s)",
                                       note="rerun later; the store usually serves a repeated request from cache"))
            session.sleep(delay)
            delay = min(delay * 1.5, POLL_MAX_S)
            resp = session.request("GET", monitor, self._token_headers(t))
            if resp.status != 200:
                raise self._failed(t, resp, f"status of job {job_id}")
            doc = json.loads(resp.body)
        if doc.get("status") == "successful":
            return doc
        detail = ""
        if doc.get("status") in JOB_ENDED_BADLY:
            results = session.request("GET", link_href(doc, "results") or f"{monitor}/results", self._token_headers(t))
            detail = f": {self._scrub(error_message(results))}"
        raise JobEnded(Outcome(t.filename, monitor, "failed",
                               error=f"job {job_id} ended {doc.get('status')!r}{detail}",
                               note=f"after {session.clock() - started:.0f} s"))

    def _asset(self, t: JobTarget, job_id: str, doc: dict[str, Any]) -> dict[str, Any]:
        url = link_href(doc, "results") or f"{self._monitor(job_id, doc)}/results"
        resp = self.ctx.session.request("GET", url, self._token_headers(t))
        if resp.status != 200:
            raise self._failed(t, resp, f"results of job {job_id}")
        return dict(json.loads(resp.body)["asset"]["value"])


def months_touched(start: dt.date, end: dt.date) -> list[tuple[int, int]]:
    """(year, month) pairs touched by the window [start, end)."""
    last = end - dt.timedelta(days=1)
    return [(y, m) for y in range(start.year, last.year + 1) for m in range(1, 13)
            if (y, m) >= (start.year, start.month) and (y, m) <= (last.year, last.month)]


class CamsEac4Loader(CopernicusStoreLoader):
    """CAMS EAC4 reanalysis PM2.5 (ADS): one retrieval job per year on the 0.75 degree grid."""

    source_id = "cams_eac4_reanalysis"
    url_env, key_env = "ADS_API_URL", "ADS_API_KEY"
    env_vars = (url_env, key_env)
    dataset = "cams-global-reanalysis-eac4"
    default_api = "https://ads.atmosphere.copernicus.eu/api"
    register_url = "https://ads.atmosphere.copernicus.eu/how-to-api"
    variable, resolution = "particulate_matter_2.5um", "0.75 degree, 3-hourly"
    grid_step = 0.75

    def periods(self) -> list[int]:
        return self.years([2020])

    def period_label(self, period: int) -> str:
        return str(period)

    def request_body(self, period: int) -> dict:
        return {"variable": [self.variable], "date": [f"{period}-01-01/{period}-12-31"],
                "time": [f"{h:02d}:00" for h in range(0, 24, 3)], "data_format": "netcdf_zip",
                "area": snap_area(self.ctx.city.bbox, self.grid_step)}


class CamsEuropeAirQualityLoader(CopernicusStoreLoader):
    """CAMS European air quality reanalysis PM2.5 (ADS): one retrieval job per month on the 0.1 degree grid."""

    source_id = "cams_europe_air_quality_reanalyses"
    url_env, key_env = "ADS_API_URL", "ADS_API_KEY"
    env_vars = (url_env, key_env)
    dataset = "cams-europe-air-quality-reanalyses"
    default_api = "https://ads.atmosphere.copernicus.eu/api"
    register_url = "https://ads.atmosphere.copernicus.eu/how-to-api"
    variable, resolution = "particulate_matter_2.5um", "0.1 degree, hourly"
    model, level = "ensemble", "0"
    last_validated_year = 2024  # later years are served as interim_reanalysis

    def periods(self) -> list[tuple[int, int]]:
        # One month per request keeps each file small and resumable; the form allows at most 10 per request.
        if self.ctx.start and self.ctx.end:
            return months_touched(self.ctx.start, self.ctx.end)
        return [(2020, 1)]

    def period_label(self, period: tuple[int, int]) -> str:
        return f"{period[0]}-{period[1]:02d}"

    def reanalysis_type(self, year: int) -> str:
        return "validated_reanalysis" if year <= self.last_validated_year else "interim_reanalysis"

    def request_body(self, period: tuple[int, int]) -> dict:
        year, month = period
        # The form has no ``area`` key: each file holds the whole European domain, cropped after download.
        return {"variable": [self.variable], "model": [self.model], "level": [self.level],
                "type": [self.reanalysis_type(year)], "year": [str(year)], "month": [f"{month:02d}"],
                "data_format": "netcdf_zip"}

    def job_filename(self, period: tuple[int, int]) -> str:
        body = self.request_body(period)
        return (f"{self.dataset}_{self.variable}_{self.model}_{body['type'][0]}_"
                f"{self.period_label(period)}.zip")

    def costing_filename(self, year: str) -> str:
        return f"{self.dataset}_costing_{year}.json"  # the request has no area, so no city

    def plan(self) -> list[str]:
        periods = self.periods()
        return [f"GET {self.api()}/catalogue/v1/collections/{self.dataset}",
                f"POST {self.api()}/retrieve/v1/processes/{self.dataset}/costing (no area key: whole domain)",
                f"retrieval needs {self.key_env} (header {COPERNICUS_TOKEN_HEADER}); one job per month, "
                f"{len(periods)} job(s): {', '.join(self.period_label(p) for p in periods)}",
                f"first file: {self.job_filename(periods[0])}",
                f"the licence must be accepted once at {self.dataset_page()}"]


class Era5LandLoader(CopernicusStoreLoader):
    """ERA5-Land hourly 2 m temperature (CDS): one retrieval job per month on the 0.1 degree grid."""

    source_id = "copernicus_era5_land"
    url_env, key_env = "CDSAPI_URL", "CDSAPI_KEY"
    env_vars = (url_env, key_env)
    dataset = "reanalysis-era5-land"
    default_api = "https://cds.climate.copernicus.eu/api"
    register_url = "https://cds.climate.copernicus.eu/how-to-api"
    variable, resolution = "2m_temperature", "0.1 degree, hourly"
    grid_step = 0.1

    def periods(self) -> list[tuple[int, int]]:
        # One month per request: a full hourly year cost 17,856 against a limit of 12,000 (2026-10-14).
        if self.ctx.start and self.ctx.end:
            return months_touched(self.ctx.start, self.ctx.end)
        return [(2020, 1)]

    def period_label(self, period: tuple[int, int]) -> str:
        return f"{period[0]}-{period[1]:02d}"

    def request_body(self, period: tuple[int, int]) -> dict:
        year, month = period
        days = calendar.monthrange(year, month)[1]
        return {"variable": [self.variable], "year": [str(year)], "month": [f"{month:02d}"],
                "day": [f"{d:02d}" for d in range(1, days + 1)], "time": [f"{h:02d}:00" for h in range(24)],
                "data_format": "netcdf", "download_format": "unarchived",
                "area": snap_area(self.ctx.city.bbox, self.grid_step)}


OPENAQ_API = "https://api.openaq.org/v3"
OPENAQ_ARCHIVE = "https://openaq-data-archive.s3.amazonaws.com"
OPENAQ_KEY_HEADER = "X-API-Key"  # OpenAPI securitySchemes.APIKeyHeader, read 2026-10-14
OPENAQ_PAGE_LIMIT = 1000  # maximum page size per docs.openaq.org/using-the-api/pagination (2026-10-14)
# Half the free tier (60 per minute, 2,000 per hour), project policy of 2026-10-14.
OPENAQ_LIMITS = ((60.0, 30), (3600.0, 1000))
OPENAQ_PER_MINUTE, OPENAQ_PER_HOUR = OPENAQ_LIMITS[0][1], OPENAQ_LIMITS[1][1]
OPENAQ_METADATA_MAX_AGE = dt.timedelta(hours=24)  # locations and sensors responses are reused this long


def openaq_archive_listing(location_id: int | None = None, year: int | None = None,
                           month: int | None = None, max_keys: int = 1000) -> str:
    """Anonymous S3 ListObjectsV2 URL for records/csv.gz/locationid=<id>/year=<yyyy>/month=<mm>/."""
    prefix = "records/csv.gz/"
    if location_id is not None:
        prefix += f"locationid={location_id}/"
        if year is not None:
            prefix += f"year={year}/"
            if month is not None:
                prefix += f"month={month:02d}/"
    params = {"list-type": "2", "prefix": prefix, "max-keys": str(max_keys)}
    if location_id is None:
        params["delimiter"] = "/"
    return f"{OPENAQ_ARCHIVE}/?{urllib.parse.urlencode(params)}"


def valid_cache_responses(responses: Any) -> bool:
    """A dict of URL to ``{"doc": <dict>}`` or ``{"error": <str>}``."""
    return isinstance(responses, dict) and all(
        isinstance(v, dict) and (isinstance(v.get("doc"), dict) or isinstance(v.get("error"), str))
        for v in responses.values())


class RateLimiter:
    """Client-side sliding windows (default 30 per minute and 1,000 per hour), plus the
    ``x-ratelimit-remaining`` and ``x-ratelimit-reset`` headers when the server sends them."""

    def __init__(self, clock: Callable[[], float], sleep: Callable[[float], None],
                 windows: tuple[tuple[float, int], ...] = OPENAQ_LIMITS) -> None:
        self.clock, self.sleep, self.windows = clock, sleep, windows
        self.stamps: deque[float] = deque()

    def wait(self) -> None:
        longest = max(span for span, _ in self.windows)
        for span, cap in self.windows:
            while True:
                now = self.clock()
                while self.stamps and self.stamps[0] <= now - longest:
                    self.stamps.popleft()
                recent = [s for s in self.stamps if s > now - span]
                if len(recent) < cap:
                    break
                self.sleep(recent[0] + span - now)
        self.stamps.append(self.clock())

    def observe(self, headers: dict[str, str]) -> None:
        remaining, reset = headers.get("x-ratelimit-remaining", ""), headers.get("x-ratelimit-reset", "")
        if remaining == "0" and reset.isdigit():
            self.sleep(float(reset))


@dataclass
class PayloadTarget(Target):
    """A file whose bytes were gathered during resolution (no request at fetch time)."""

    payload: bytes = b""


@dataclass
class SensorDaysTarget(Target):
    """Daily aggregates of one sensor over the window, paged, written as one CSV."""

    sensor_id: int = 0
    location_id: int = 0


def flatten(row: dict[str, Any], prefix: str = "") -> dict[str, Any]:
    """Nested JSON keys joined with underscores; lists kept as JSON text."""
    out: dict[str, Any] = {}
    for key, value in row.items():
        name = f"{prefix}{key}"
        if isinstance(value, dict):
            out.update(flatten(value, name + "_"))
        else:
            out[name] = json.dumps(value) if isinstance(value, list) else value
    return out


def overlap_days(first: Optional[str], last: Optional[str], start: dt.date, end: dt.date) -> int:
    """Days of [start, end) between a location's first and last measurement (UTC dates)."""
    lo = max(start, dt.date.fromisoformat(first[:10])) if first else start
    hi = min(end, dt.date.fromisoformat(last[:10]) + dt.timedelta(days=1)) if last else end
    return max((hi - lo).days, 0)


class OpenAqLoader(Loader):
    """OpenAQ v3 PM2.5: locations in the city bbox, their PM2.5 sensors, then daily
    aggregates per sensor (``/v3/sensors/{id}/days``). Needs OPENAQ_API_KEY
    (unauthenticated /v3/locations returned 401 on 2026-10-14). Without a key the loader
    lists the public S3 archive root, which answered anonymously on 2026-10-14.
    """

    source_id = "openaq_measurements"
    env_vars = ("OPENAQ_API_KEY",)
    page_limit = OPENAQ_PAGE_LIMIT

    def __init__(self, row: dict[str, str], ctx: Any) -> None:
        super().__init__(row, ctx)
        self.limiter = RateLimiter(ctx.session.clock, ctx.session.sleep)
        self.requests_made = 0
        self.metadata_fetched_at = ""

    def window(self) -> tuple[dt.date, dt.date]:
        if self.ctx.start and self.ctx.end:
            return self.ctx.start, self.ctx.end
        year = dt.date.today().year - 1  # default: the previous calendar year
        return dt.date(year, 1, 1), dt.date(year + 1, 1, 1)

    def locations_url(self, page: Optional[int] = None) -> str:
        w, s, e, n = self.ctx.city.bbox
        params = {"bbox": f"{w},{s},{e},{n}"}
        if page is not None:
            params.update(limit=str(self.page_limit), page=str(page))
        return f"{OPENAQ_API}/locations?{urllib.parse.urlencode(params, safe=',')}"

    def plan(self) -> list[str]:
        start, end = self.window()
        return [f"GET {openaq_archive_listing(max_keys=5)} (anonymous)",
                f"API (needs OPENAQ_API_KEY, header {OPENAQ_KEY_HEADER}): {self.locations_url()} paged by "
                f"{self.page_limit}, {OPENAQ_API}/locations/<id>/sensors for each location with a pm25 sensor, "
                f"keep pm25 sensors with data in the window, then {OPENAQ_API}/sensors/<id>/days "
                f"for {start} to {end} (end exclusive), paged; at most {OPENAQ_PER_MINUTE} requests per minute "
                f"and {OPENAQ_PER_HOUR:,} per hour; locations and sensors are cached for 24 hours in "
                f"{self._cache_path().parent.relative_to(self.ctx.root)}/ (--refresh-metadata bypasses it)"]

    def dry_run(self) -> list[str]:
        lines = super().dry_run()
        if not self.env("OPENAQ_API_KEY"):
            return lines + ["  request count: needs OPENAQ_API_KEY (computed from the metadata calls)"]
        try:
            lines.append("  " + self._metadata()[2])
        except HostBusy:
            raise
        except Exception as err:
            lines.append(f"  request count unavailable: {type(err).__name__}: {self._scrub(str(err))}")
        lines[0] = (f"[{self.source_id}] dry run: no request sent (metadata cache reused), nothing downloaded"
                    if self.requests_made == 0 else
                    f"[{self.source_id}] dry run: API metadata requests only (cached for the fetch), nothing downloaded")
        return lines

    def resolve(self) -> list[Target | Outcome]:
        items: list[Target | Outcome] = [
            Target(url=openaq_archive_listing(max_keys=5), filename="openaq_archive_root_listing.xml",
                   landing_url=self.row["documentation_url"], note="anonymous S3 listing (reachability)")]
        key = self.env("OPENAQ_API_KEY")
        if not key:
            items.append(Outcome("_api", self.locations_url(), "credential_missing",
                                 note="OPENAQ_API_KEY not set; register at https://explore.openaq.org/register"))
            return items
        locations, active, plan = self._metadata()
        start, end = self.window()
        meta = {"retrieved_at": self.metadata_fetched_at,
                "bbox": list(self.ctx.city.bbox), "window": [start.isoformat(), end.isoformat()],
                "pm25_sensors_with_data_in_window": active, "locations": locations}
        city = self.ctx.city.city_id
        items.append(Outcome("_request_plan", self.locations_url(), "planned", note=plan))
        items.append(PayloadTarget(url=self.locations_url(), filename=f"openaq_locations_{city}.json",
                                   payload=(json.dumps(meta, indent=1) + "\n").encode(), head_ok=False,
                                   landing_url=self.row["documentation_url"], note="locations and PM2.5 sensors"))
        chosen = active if self.ctx.max_sensors is None else active[:self.ctx.max_sensors]
        for s in chosen:
            items.append(SensorDaysTarget(
                url=self._days_url(s["sensor_id"], 1), filename=f"openaq_sensor_{s['sensor_id']}_pm25_days_"
                f"{start:%Y%m%d}_{end:%Y%m%d}.csv", headers={OPENAQ_KEY_HEADER: key}, head_ok=False,
                landing_url=self.row["documentation_url"], resolution="daily", years=f"{start}/{end}",
                sensor_id=s["sensor_id"], location_id=s["location_id"], note=f"location {s['location_name']}"))
        return items

    # ---- API calls --------------------------------------------------------------------
    def _scrub(self, text: str) -> str:
        return scrub(text, [self.env("OPENAQ_API_KEY")])

    def _attempt(self) -> None:
        """Runs before every physical request, Session retries included."""
        self.limiter.wait()
        self.requests_made += 1

    def _get(self, url: str) -> dict[str, Any]:
        resp = self.ctx.session.request("GET", url, {OPENAQ_KEY_HEADER: self.env("OPENAQ_API_KEY") or "",
                                                     "Accept": "application/json"}, before_attempt=self._attempt)
        self.limiter.observe(resp.headers)
        if resp.status != 200:
            path = urllib.parse.urlsplit(url).path
            raise OSError(f"HTTP {resp.status} for {path}: "
                          f"{self._scrub(resp.body[:300].decode('utf-8', errors='replace'))}")
        return json.loads(resp.body)

    def _pages(self, url_for_page: Callable[[int], str],
               get: Optional[Callable[[str], dict[str, Any]]] = None) -> Iterator[list[dict[str, Any]]]:
        page = 1
        while True:
            results = (get or self._get)(url_for_page(page)).get("results", [])
            yield results
            if len(results) < self.page_limit:
                return
            page += 1

    def _days_url(self, sensor_id: int, page: int) -> str:
        start, end = self.window()
        params = {"date_from": start.isoformat(), "date_to": end.isoformat(),
                  "limit": str(self.page_limit), "page": str(page)}
        return f"{OPENAQ_API}/sensors/{sensor_id}/days?{urllib.parse.urlencode(params)}"

    def _metadata(self) -> tuple[list[dict[str, Any]], list[dict[str, Any]], str]:
        """Locations in the bbox, the PM2.5 sensors with data in the window, and the request plan.

        Sensor dates come from ``/locations/{id}/sensors``: the dates on a location cover all
        its sensors (a London PM2.5 sensor that ended in 2017 sat in a location active to 2023).
        When that call fails (one London location answered HTTP 500 on 2026-10-14), the
        location's own dates are used, which can only over-select.

        Responses, and failures of the sensors call, are cached per bbox and reused for 24 hours
        (``--refresh-metadata`` bypasses the cache), so a dry run followed by a fetch requests
        the metadata once. The cache is saved after every call and on any exit, so an
        interrupted run keeps the calls it completed.
        """
        before = self.requests_made
        cache = self._load_cache()
        responses: dict[str, dict[str, Any]] = cache["responses"]
        reused = len(responses)
        self.metadata_fetched_at = cache["fetched_at"]

        def get(url: str) -> dict[str, Any]:
            if url not in responses:
                responses[url] = {"doc": self._get(url)}
                self._save_cache(cache)
            if "error" in responses[url]:
                raise OSError(responses[url]["error"])
            return responses[url]["doc"]

        start, end = self.window()
        sensors, fallback = [], []
        try:
            # Copies, so that adding the sensors below never alters the cached responses.
            locations = [dict(loc) for page in self._pages(self.locations_url, get) for loc in page]
            for loc in locations:
                if not any((x.get("parameter") or {}).get("name") == "pm25" for x in loc.get("sensors", [])):
                    continue
                url = f"{OPENAQ_API}/locations/{loc['id']}/sensors"
                try:
                    loc["sensors"] = get(url).get("results", [])
                except OSError as err:
                    if url not in responses or "error" not in responses[url]:
                        responses[url] = {"error": str(err)}
                        self._save_cache(cache)
                    fallback.append(loc["id"])
                for sensor in loc["sensors"]:
                    if (sensor.get("parameter") or {}).get("name") != "pm25":
                        continue
                    first = (sensor.get("datetimeFirst") or loc.get("datetimeFirst") or {}).get("utc")
                    last = (sensor.get("datetimeLast") or loc.get("datetimeLast") or {}).get("utc")
                    sensors.append({"sensor_id": sensor["id"], "location_id": loc["id"],
                                    "location_name": loc.get("name"), "units": sensor["parameter"].get("units"),
                                    "datetime_first_utc": first, "datetime_last_utc": last,
                                    "days_in_window": overlap_days(first, last, start, end)})
        finally:
            self._save_cache(cache)
        active = sorted((s for s in sensors if s["days_in_window"] > 0),
                        key=lambda s: (s["location_id"], s["sensor_id"]))
        pages = sum(math.ceil(s["days_in_window"] / self.page_limit) for s in active)
        note = f", {reused} response(s) reused from the metadata cache of {cache['fetched_at']}" if reused else ""
        minutes = max(math.ceil(pages / OPENAQ_PER_MINUTE), 60 * ((pages - 1) // OPENAQ_PER_HOUR))
        plan = (f"{self.requests_made - before} metadata request(s) sent, retries included{note}; {len(locations)} "
                f"location(s) in the bbox, {len(sensors)} PM2.5 sensor(s), {len(active)} with data between {start} "
                f"and {end}; the window needs at most {pages} /days request(s) (pages of {self.page_limit}), at least "
                f"{minutes} minute(s) at {OPENAQ_PER_MINUTE} per minute and {OPENAQ_PER_HOUR:,} per hour")
        if fallback:
            plan += f"; sensor list failed for location(s) {', '.join(map(str, fallback))}, location dates used"
        return locations, active, plan

    # ---- metadata cache ----------------------------------------------------------------
    @staticmethod
    def _utc_now() -> dt.datetime:
        return dt.datetime.now(dt.timezone.utc)

    def _cache_path(self) -> Path:
        w, s, e, n = self.ctx.city.bbox
        return self.landing_dir / "_metadata_cache" / f"bbox_{w:g}_{s:g}_{e:g}_{n:g}.json"

    def _load_cache(self) -> dict[str, Any]:
        """The cache for this bbox when younger than 24 hours and well formed, else an empty one dated now."""
        path, now, bbox = self._cache_path(), self._utc_now(), list(self.ctx.city.bbox)
        if path.exists() and not self.ctx.refresh_metadata:
            try:
                cache = json.loads(path.read_text(encoding="utf-8"))
                age = now - dt.datetime.fromisoformat(cache["fetched_at"])
                if (cache["bbox"] == bbox and dt.timedelta(0) <= age < OPENAQ_METADATA_MAX_AGE
                        and valid_cache_responses(cache["responses"])):
                    return cache
            except (ValueError, KeyError, TypeError):
                pass  # an unreadable cache is replaced
        return {"fetched_at": now.replace(microsecond=0).isoformat(), "bbox": bbox, "responses": {}}

    def _save_cache(self, cache: dict[str, Any]) -> None:
        path = self._cache_path()
        path.parent.mkdir(parents=True, exist_ok=True)
        part = path.with_name(path.name + ".part")
        part.write_text(json.dumps(cache) + "\n", encoding="utf-8")
        part.replace(path)

    # ---- fetch and probe of the API targets --------------------------------------------
    def _probe_one(self, t: Target) -> Outcome:
        if isinstance(t, (PayloadTarget, SensorDaysTarget)):
            return Outcome(t.filename, t.url, "not_probed", note="API pages are read only with --fetch; " + t.note)
        return super()._probe_one(t)

    def _fetch_one(self, t: Target) -> Outcome:
        dest = self.landing_dir / t.filename
        if isinstance(t, PayloadTarget) and dest.exists() and dest.read_bytes() != t.payload:
            dest.unlink()  # new metadata replaces the old file instead of being skipped
        return super()._fetch_one(t)

    def _download(self, t: Target, dest: Path) -> Outcome:
        if isinstance(t, PayloadTarget):
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(t.payload)
            return Outcome(t.filename, t.url, "ok", 200, len(t.payload), sha256_file(dest), "application/json",
                           note=t.note)
        if not isinstance(t, SensorDaysTarget):
            return super()._download(t, dest)
        before = self.requests_made
        try:
            rows = [r for page in self._pages(lambda p: self._days_url(t.sensor_id, p)) for r in page]
        except HostBusy:
            raise
        except RobotsDisallowed as err:
            return Outcome(t.filename, t.url, "skipped_robots", error=str(err), note=t.note)
        except SizeCapExceeded as err:
            return Outcome(t.filename, t.url, "skipped_size", error=str(err), note="rerun with --allow-large")
        except Exception as err:
            return Outcome(t.filename, t.url, "failed", error=f"{type(err).__name__}: {self._scrub(str(err))}",
                           note=t.note)
        start, end = self.window()
        kept = [r for r in rows if start.isoformat() <= self._day(r) < end.isoformat()]
        self._write_csv(dest, t, kept)
        return Outcome(t.filename, t.url, "ok", 200, dest.stat().st_size, sha256_file(dest), "text/csv",
                       note=f"{t.note}; {len(kept)} daily row(s) in the window ({len(rows) - len(kept)} outside "
                            f"dropped), {self.requests_made - before} request(s)")

    @staticmethod
    def _day(row: dict[str, Any]) -> str:
        return str((((row.get("period") or {}).get("datetimeFrom") or {}).get("local") or ""))[:10]

    @staticmethod
    def _write_csv(dest: Path, t: SensorDaysTarget, rows: list[dict[str, Any]]) -> None:
        flat = [{"sensor_id": t.sensor_id, "location_id": t.location_id, **flatten(r)} for r in rows]
        columns = list(dict.fromkeys(["sensor_id", "location_id"] + [k for r in flat for k in r]))
        dest.parent.mkdir(parents=True, exist_ok=True)
        part = dest.with_name(dest.name + ".part")
        with part.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=columns)
            writer.writeheader()
            writer.writerows(flat)
        part.replace(dest)
