"""Loader base: resolve targets from a registry row, then dry-run, probe or fetch them.

Downloads land in ``data/landing/<source_id>/`` (git-ignored). Small provenance files go
to ``data/raw/<source_id>/``: one JSON per file under ``provenance/``, a ``MANIFEST.csv``
rebuilt from those JSONs, and ``probe.json`` for the latest ``--probe`` run.
"""
from __future__ import annotations

import csv
import datetime as dt
import hashlib
import json
import os
import re
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Iterable, Optional

from .http import HostBusy, RobotsDisallowed, Session, SizeCapExceeded
from .registry import City

ROOT = Path(__file__).resolve().parents[3]

# Columns shared with the sibling-paper manifest convention (source_id ... note, one row per
# download, failures included; read from its MANIFEST_SPEC.md on 2026-10-14) come first.
MANIFEST_COLUMNS = ["source_id", "file", "url", "publisher", "licence", "resolution", "years",
                    "downloaded_at_utc", "bytes", "sha256", "status", "note",
                    "release_date", "http_status", "content_type", "landing_url"]


@dataclass
class Target:
    url: str
    filename: str
    method: str = "GET"
    data: Optional[bytes] = None
    headers: dict[str, str] = field(default_factory=dict)
    expected_bytes: Optional[int] = None
    release_date: Optional[str] = None
    landing_url: str = ""
    resolution: str = ""
    years: str = ""
    note: str = ""
    expected_rows: Optional[int] = None  # data rows a CSV must have (truncation check)
    head_ok: bool = True  # False for API endpoints observed to refuse HEAD


@dataclass
class Outcome:
    file: str
    url: str
    status: str
    http_status: Optional[int] = None
    bytes: int = 0
    sha256: str = ""
    content_type: str = ""
    error: str = ""
    note: str = ""
    release_date: Optional[str] = None


@dataclass
class RunContext:
    session: Session
    city: City
    root: Path = ROOT
    refresh: bool = False
    start: Optional[dt.date] = None
    end: Optional[dt.date] = None
    job_timeout_s: float = 7200.0  # Copernicus: overall wait per retrieval job
    max_sensors: Optional[int] = None  # OpenAQ: fetch at most this many sensors (small live checks)
    refresh_metadata: bool = False  # OpenAQ: ignore the metadata cache and request it again


# A UUID (the Copernicus token format) or any run of 32 or more token characters.
KEY_LIKE = re.compile(r"[0-9a-fA-F]{8}-[0-9a-fA-F]{4}-[0-9a-fA-F]{4}-[0-9a-fA-F]{4}-[0-9a-fA-F]{12}"
                      r"|[A-Za-z0-9_\-]{32,}")


def scrub(text: str, secrets: Iterable[Optional[str]] = (), limit: int = 500) -> str:
    """Server text made safe for outputs: known secrets and key-like strings removed, length capped."""
    for secret in secrets:
        if secret:
            text = text.replace(secret, "[redacted]")
    return KEY_LIKE.sub("[redacted]", " ".join(text.split()))[:limit]


def utc_now() -> str:
    return dt.datetime.now(dt.timezone.utc).replace(microsecond=0).isoformat().replace("+00:00", "Z")


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


class Loader:
    """Subclasses set ``source_id`` and implement ``resolve`` (and usually ``plan``)."""

    source_id = ""
    env_vars: tuple[str, ...] = ()
    # Landing directory name when it differs from source_id: a later edition of a source lands next to the
    # earlier edition's files (the file names differ), while its provenance stays under its own source_id.
    landing_source_id = ""

    def __init__(self, row: dict[str, str], ctx: RunContext) -> None:
        self.row = row
        self.ctx = ctx
        self.landing_dir = ctx.root / "data" / "landing" / (self.landing_source_id or self.source_id)
        self.raw_dir = ctx.root / "data" / "raw" / self.source_id

    # ---- to override -------------------------------------------------------------
    def plan(self) -> list[str]:
        """Offline description of how targets are resolved (used by --dry-run)."""
        return [f"landing page: {self.row.get('source_url', '')}"]

    def resolve(self) -> list[Target | Outcome]:
        raise NotImplementedError

    # ---- helpers for subclasses ---------------------------------------------------
    def env(self, name: str) -> Optional[str]:
        value = os.environ.get(name, "").strip()
        return value or None

    def missing_env(self) -> list[str]:
        return [name for name in self.env_vars if not self.env(name)]

    def years(self, default: Iterable[int]) -> list[int]:
        """Calendar years touched by the window [start, end); end is exclusive everywhere."""
        if self.ctx.start and self.ctx.end:
            last = self.ctx.end - dt.timedelta(days=1)
            return list(range(self.ctx.start.year, last.year + 1))
        return list(default)

    # ---- modes ---------------------------------------------------------------------
    def dry_run(self) -> list[str]:
        lines = [f"[{self.source_id}] dry run, no network",
                 f"  registry: {self.row.get('source_name', '')} | {self.row.get('license_or_terms', '')}"]
        if self.env_vars:
            lines.append(f"  environment: {', '.join(self.env_vars)} "
                         f"(missing: {', '.join(self.missing_env()) or 'none'})")
        lines += [f"  {line}" for line in self.plan()]
        lines.append(f"  landing: {self.landing_dir.relative_to(self.ctx.root)}")
        return lines

    def probe(self) -> list[Outcome]:
        results = [i if isinstance(i, Outcome) else self._probe_one(i) for i in self._resolve_or_outcome()]
        self._write_probe(results)
        return results

    def fetch(self) -> list[Outcome]:
        results = []
        items = self._resolve_or_outcome()
        if not any(isinstance(i, Outcome) and i.file == "_resolution" for i in items):
            self._provenance_path("_resolution").unlink(missing_ok=True)  # superseded by this resolution
        for item in items:
            if isinstance(item, Outcome):
                self._write_provenance(Target(url=item.url, filename=item.file), item, "")
                results.append(item)
            else:
                results.append(self._fetch_one(item))
        self._write_manifest()
        return results

    # ---- internals -----------------------------------------------------------------
    def _resolve_or_outcome(self) -> list[Target | Outcome]:
        try:
            return self.resolve()
        except HostBusy:
            raise
        except RobotsDisallowed as err:
            return [Outcome(file="_resolution", url=self.row.get("source_url", ""),
                            status="skipped_robots", error=str(err))]
        except SizeCapExceeded as err:
            return [Outcome(file="_resolution", url=self.row.get("source_url", ""),
                            status="skipped_size", error=str(err), note="rerun with --allow-large")]
        except Exception as err:  # resolution failure is evidence, recorded not raised
            return [Outcome(file="_resolution", url=self.row.get("source_url", ""),
                            status="failed", error=f"{type(err).__name__}: {err}")]

    def _probe_one(self, t: Target) -> Outcome:
        if not t.head_ok:
            return Outcome(t.filename, t.url, "not_probed", note="endpoint refuses HEAD; use --fetch"
                           + (f"; {t.note}" if t.note else ""), release_date=t.release_date)
        method = "POST" if t.method == "POST" else "HEAD"  # POST targets here are read-only queries
        try:
            resp = self.ctx.session.request(method, t.url, t.headers, t.data)
        except HostBusy:
            raise
        except RobotsDisallowed as err:
            return Outcome(t.filename, t.url, "skipped_robots", error=str(err), note=t.note)
        except SizeCapExceeded as err:
            return Outcome(t.filename, t.url, "skipped_size", error=str(err), note="rerun with --allow-large")
        except Exception as err:
            return Outcome(t.filename, t.url, "failed", error=f"{type(err).__name__}: {err}", note=t.note)
        length = resp.headers.get("content-length", "")
        size = int(length) if length.isdigit() else (t.expected_bytes or 0)
        status = "ok" if resp.status in (200, 204) else "failed"
        return Outcome(t.filename, resp.final_url or t.url, status, resp.status, size,
                       content_type=resp.headers.get("content-type", ""),
                       error="" if status == "ok" else f"HTTP {resp.status}", note=t.note,
                       release_date=t.release_date)

    def _fetch_one(self, t: Target) -> Outcome:
        dest = self.landing_dir / t.filename
        prov = self._provenance_path(t.filename)
        if dest.exists() and prov.exists() and not self.ctx.refresh:
            old = json.loads(prov.read_text(encoding="utf-8"))
            if old.get("status") in ("ok", "skipped") and old.get("sha256") == sha256_file(dest):
                out = Outcome(t.filename, old.get("url", t.url), "skipped", old.get("http_status"),
                              old.get("bytes", 0), old["sha256"], old.get("content_type", ""),
                              note="sha256 matches the existing provenance record")
                return out  # provenance of the original download is kept unchanged
        remaining = self.ctx.session.remaining()
        if t.expected_bytes is not None and t.expected_bytes > remaining:
            out = Outcome(t.filename, t.url, "skipped_size", bytes=t.expected_bytes,
                          note=f"expected {t.expected_bytes} bytes exceeds remaining budget {remaining}; "
                               "rerun with --allow-large")
            self._write_provenance(t, out, utc_now())
            return out
        out = self._download(t, dest)
        self._write_provenance(t, out, utc_now())
        return out

    def _download(self, t: Target, dest: Path) -> Outcome:
        dest.parent.mkdir(parents=True, exist_ok=True)
        part = dest.with_name(dest.name + ".part")
        try:
            with part.open("wb") as sink:
                resp = self.ctx.session.request(t.method, t.url, t.headers, t.data, sink=sink)
        except HostBusy:
            part.unlink(missing_ok=True)
            raise
        except RobotsDisallowed as err:
            part.unlink(missing_ok=True)
            return Outcome(t.filename, t.url, "skipped_robots", error=str(err), note=t.note)
        except SizeCapExceeded as err:
            part.unlink(missing_ok=True)
            return Outcome(t.filename, t.url, "skipped_size", error=str(err),
                           note="stream stopped at the invocation budget; rerun with --allow-large")
        except Exception as err:
            part.unlink(missing_ok=True)
            return Outcome(t.filename, t.url, "failed", error=f"{type(err).__name__}: {err}", note=t.note)
        ctype = resp.headers.get("content-type", "")
        if resp.status != 200:
            part.unlink(missing_ok=True)
            return Outcome(t.filename, resp.final_url or t.url, "failed", resp.status,
                           content_type=ctype, error=f"HTTP {resp.status}", note=t.note)
        length = resp.headers.get("content-length", "")
        if length.isdigit() and int(length) != resp.bytes_written:
            part.unlink(missing_ok=True)  # never promote a partial body
            return Outcome(t.filename, resp.final_url or t.url, "failed", resp.status, content_type=ctype,
                           error=f"short body {resp.bytes_written} of {length} bytes", note=t.note)
        if t.expected_rows is not None:
            rows = _csv_data_rows(part)
            if rows != t.expected_rows:
                part.unlink(missing_ok=True)
                return Outcome(t.filename, resp.final_url or t.url, "failed", resp.status, content_type=ctype,
                               error=f"expected {t.expected_rows} data rows, got {rows} (truncated query?)",
                               note=t.note)
        part.replace(dest)
        return Outcome(t.filename, resp.final_url or t.url, "ok", resp.status, resp.bytes_written,
                       sha256_file(dest), ctype, note=t.note)

    def _provenance_path(self, filename: str) -> Path:
        return self.raw_dir / "provenance" / f"{filename}.json"

    def _write_provenance(self, t: Target, out: Outcome, fetched_at: str) -> None:
        record = {
            "source_id": self.source_id,
            "file": out.file,
            "url": out.url,
            "landing_url": t.landing_url,
            "method": t.method,
            "fetched_at": fetched_at or utc_now(),
            "bytes": out.bytes,
            "sha256": out.sha256,
            "http_status": out.http_status,
            "content_type": out.content_type,
            "licence_or_terms": self.row.get("license_or_terms", ""),
            "publisher": self.row.get("provider", ""),
            "release_date": t.release_date,
            "resolution": t.resolution,
            "years": t.years,
            "status": out.status,
            "error": out.error,
            "note": out.note or t.note,
            "transport": self.ctx.session.transport.name,
            "robots": "respected" if self.ctx.session.respect_robots else "ignored_by_flag",
        }
        path = self._provenance_path(out.file)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")

    def _write_manifest(self) -> None:
        prov_dir = self.raw_dir / "provenance"
        records = [json.loads(p.read_text(encoding="utf-8")) for p in sorted(prov_dir.glob("*.json"))]
        self.raw_dir.mkdir(parents=True, exist_ok=True)
        with (self.raw_dir / "MANIFEST.csv").open("w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=MANIFEST_COLUMNS, quoting=csv.QUOTE_MINIMAL)
            writer.writeheader()
            for r in records:
                writer.writerow({
                    "source_id": r["source_id"], "file": r["file"], "url": r["url"],
                    "publisher": r.get("publisher", ""), "licence": r.get("licence_or_terms", ""),
                    "resolution": r.get("resolution", ""), "years": r.get("years", ""),
                    "downloaded_at_utc": r["fetched_at"], "bytes": r["bytes"], "sha256": r["sha256"],
                    "status": r["status"], "note": "; ".join(x for x in (r.get("error"), r.get("note")) if x),
                    "release_date": r.get("release_date") or "", "http_status": r.get("http_status") or "",
                    "content_type": r.get("content_type", ""), "landing_url": r.get("landing_url", ""),
                })

    def _write_probe(self, outcomes: list[Outcome]) -> None:
        self.raw_dir.mkdir(parents=True, exist_ok=True)
        payload = {"source_id": self.source_id, "probed_at": utc_now(),
                   "transport": self.ctx.session.transport.name,
                   "robots": "respected" if self.ctx.session.respect_robots else "ignored_by_flag",
                   "targets": [asdict(o) for o in outcomes]}
        (self.raw_dir / "probe.json").write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")


def _csv_data_rows(path: Path) -> int:
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        return max(sum(1 for _ in csv.reader(fh)) - 1, 0)
