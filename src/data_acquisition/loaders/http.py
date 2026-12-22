"""HTTP layer for the loaders: transports, retry with backoff, per-host pacing, robots.txt.

Standard library only. ``UrllibTransport`` is the default; ``CurlTransport`` exists for
Python builds that lack CA certificates (select it with ``--transport curl``). Request
headers are never logged or written to provenance, so API keys sent as headers stay out
of every output. A redirect to another origin (scheme, host or port) carries no caller
header except the user agent, so a key never reaches a host it was not sent to.

Politeness: at least ``DEFAULT_SPACING_S`` between two requests to one host, at most
``RETRIES`` attempts, and with a ``lock_dir`` one run per host at a time (``HostBusy``).
"""
from __future__ import annotations

import datetime as dt
import email.utils
import io
import os
import secrets
import subprocess
import sys
import tempfile
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass, field
from pathlib import Path
from typing import BinaryIO, Callable, Optional, Protocol

USER_AGENT = "urban-pm25-health-impact/1.0 (+https://github.com/erKikeGM/urban-pm25-health-impact)"
TIMEOUT_S = 120.0
RETRIES = 3
BACKOFF_S = (10.0, 30.0)  # wait after the first and the second failed attempt (network error or 5xx)
RATE_LIMITED_WAIT_S = 60.0  # wait after HTTP 429 without a Retry-After header
RETRY_STATUSES = frozenset({429, 500, 502, 503, 504})
REDIRECT_STATUSES = frozenset({301, 302, 303, 307, 308})
MAX_REDIRECTS = 10
CHUNK = 1 << 20

# Minimum seconds between two requests to the same host (project policy of 2026-10-14:
# stay well under every published limit). A host listed in HOST_SPACING_S can be slower,
# never faster.
DEFAULT_SPACING_S = 2.0
HOST_SPACING_S: dict[str, float] = {}
LOCK_STALE_S = 12 * 3600.0  # a host lock older than this is left over from a dead run
LOCK_REFRESH_S = 600.0  # a running session touches its locks this often, so they never look stale
MAX_RETRY_WAIT_S = 900.0  # a longer Retry-After is not slept; the request fails instead
DEFAULT_CAP_BYTES = 200_000_000
ROBOTS_MAX_BYTES = 1 << 20


class SizeCapExceeded(Exception):
    """Raised while streaming when the invocation byte budget would be exceeded."""


class RobotsDisallowed(Exception):
    """Raised when robots.txt disallows a URL and the caller did not opt out."""


class HostBusy(Exception):
    """Raised when another run holds the lock for a host; the run stops instead of waiting."""


class RetryWaitTooLong(OSError):
    """Raised when a server asks for a wait longer than MAX_RETRY_WAIT_S before a retry."""


@dataclass
class Response:
    status: int
    headers: dict[str, str]
    body: bytes = b""
    final_url: str = ""
    bytes_written: int = 0


class Transport(Protocol):
    name: str

    def fetch(self, method: str, url: str, headers: dict[str, str], data: Optional[bytes],
              timeout: float, sink: Optional[BinaryIO], max_bytes: Optional[int]) -> Response:
        """Perform one request. With ``sink`` the body is streamed there, not returned."""


def _copy(src: BinaryIO, sink: BinaryIO, max_bytes: Optional[int]) -> int:
    written = 0
    while True:
        chunk = src.read(CHUNK)
        if not chunk:
            return written
        written += len(chunk)
        if max_bytes is not None and written > max_bytes:
            raise SizeCapExceeded(f"stream exceeded {max_bytes} bytes")
        sink.write(chunk)


def _read_capped(src: BinaryIO, max_bytes: Optional[int]) -> bytes:
    if max_bytes is None:
        return src.read()
    # Read in chunks: a single read of ``max_bytes + 1`` allocates that much, which fails with --allow-large.
    chunks, total = [], 0
    while True:
        chunk = src.read(min(CHUNK, max_bytes + 1 - total))
        if not chunk:
            return b"".join(chunks)
        chunks.append(chunk)
        total += len(chunk)
        if total > max_bytes:
            raise SizeCapExceeded(f"body exceeded {max_bytes} bytes")


def origin(url: str) -> tuple[str, str, int]:
    parts = urllib.parse.urlsplit(url)
    scheme = parts.scheme.lower()
    return scheme, (parts.hostname or "").lower(), parts.port or (443 if scheme == "https" else 80)


def redirect_headers(headers: dict[str, str], old_url: str, new_url: str) -> dict[str, str]:
    """Headers for a redirect hop: all of them on the same origin, only User-Agent elsewhere."""
    if origin(old_url) == origin(new_url):
        return dict(headers)
    return {k: v for k, v in headers.items() if k.lower() == "user-agent"}


class NoRedirectHandler(urllib.request.HTTPRedirectHandler):
    """Return every 30x response unfollowed. Session follows redirects itself, so each hop
    is paced, counted, locked, checked against robots.txt and given ``redirect_headers``."""

    def redirect_request(self, req, fp, code, msg, headers, newurl):  # type: ignore[no-untyped-def]
        return None


class UrllibTransport:
    """urllib does not follow redirects here (no hop is sent behind Session's back)."""

    name = "urllib"

    def __init__(self) -> None:
        self.opener = urllib.request.build_opener(NoRedirectHandler())

    def fetch(self, method: str, url: str, headers: dict[str, str], data: Optional[bytes],
              timeout: float, sink: Optional[BinaryIO], max_bytes: Optional[int]) -> Response:
        req = urllib.request.Request(url, data=data, headers=headers, method=method)
        try:
            resp = self.opener.open(req, timeout=timeout)
        except urllib.error.HTTPError as err:
            resp = err
        with resp:
            hdrs = {k.lower(): v for k, v in resp.headers.items()}
            final = resp.geturl() or url
            if sink is not None and resp.status == 200 and method != "HEAD":
                n = _copy(resp, sink, max_bytes)
                return Response(resp.status, hdrs, b"", final, n)
            body = b"" if method == "HEAD" else _read_capped(resp, max_bytes)
            return Response(resp.status, hdrs, body, final, len(body))


class CurlTransport:
    """Fallback that shells out to curl; headers go through stdin so they never reach argv.

    curl does not follow redirects (no ``-L``): Session follows them, so robots.txt and
    the same-origin header rule apply before any hop is requested."""

    name = "curl"

    def fetch(self, method: str, url: str, headers: dict[str, str], data: Optional[bytes],
              timeout: float, sink: Optional[BinaryIO], max_bytes: Optional[int]) -> Response:
        with tempfile.TemporaryDirectory() as tmp:
            body_path, head_path = Path(tmp) / "body", Path(tmp) / "head"
            config = "".join(f'header = "{k}: {v}"\n' for k, v in headers.items())
            cmd = ["curl", "-sS", "--max-time", str(int(timeout)), "-X", method,
                   "-D", str(head_path), "-o", str(body_path), "-w", "%{http_code} %{url_effective}",
                   "--config", "-"]
            if method == "HEAD":
                cmd[cmd.index("-X"):cmd.index("-X") + 2] = ["-I"]
            if max_bytes is not None:
                cmd += ["--max-filesize", str(max_bytes)]
            if data is not None:
                data_path = Path(tmp) / "data"
                data_path.write_bytes(data)
                cmd += ["--data-binary", f"@{data_path}"]
            cmd.append(url)
            out = subprocess.run(cmd, input=config.encode(), capture_output=True, timeout=timeout + 30)
            if out.returncode == 63:
                raise SizeCapExceeded(f"stream exceeded {max_bytes} bytes")
            if out.returncode != 0:
                raise OSError(f"curl exit {out.returncode}: {out.stderr.decode(errors='replace').strip()}")
            status_s, _, final = out.stdout.decode().partition(" ")
            hdrs = _last_header_block(head_path.read_text(errors="replace") if head_path.exists() else "")
            status = int(status_s)
            if sink is not None and status == 200 and method != "HEAD":
                with body_path.open("rb") as fh:
                    n = _copy(fh, sink, max_bytes)
                return Response(status, hdrs, b"", final or url, n)
            with (body_path.open("rb") if body_path.exists() else io.BytesIO()) as fh:
                body = _read_capped(fh, max_bytes)
            return Response(status, hdrs, body, final or url, len(body))


def _last_header_block(raw: str) -> dict[str, str]:
    blocks = [b for b in raw.replace("\r\n", "\n").split("\n\n") if b.strip()]
    hdrs: dict[str, str] = {}
    for line in (blocks[-1].splitlines()[1:] if blocks else []):
        key, sep, value = line.partition(":")
        if sep:
            hdrs[key.strip().lower()] = value.strip()
    return hdrs


def robots_allows(robots_txt: str, user_agent: str, path: str) -> bool:
    """Evaluate robots.txt per RFC 9309: matching group, longest rule wins, Allow wins ties.

    ``urllib.robotparser`` is not used because it drops a whole group when a blank line
    follows ``User-agent`` (observed on uk-air.defra.gov.uk on 2026-10-14).
    """
    groups: list[tuple[list[str], list[tuple[str, str]]]] = []
    agents: list[str] = []
    rules: list[tuple[str, str]] = []
    for raw in robots_txt.splitlines():
        line = raw.split("#", 1)[0].strip()
        key, sep, value = line.partition(":")
        if not sep:
            continue
        key, value = key.strip().lower(), value.strip()
        if key == "user-agent":
            if rules:
                groups.append((agents, rules))
                agents, rules = [], []
            agents.append(value.lower())
        elif key in ("allow", "disallow") and agents:
            rules.append((key, value))
    if agents:
        groups.append((agents, rules))
    token = user_agent.split("/", 1)[0].lower()
    chosen = [r for a, r in groups if token in a] or [r for a, r in groups if "*" in a]
    best: tuple[int, bool] = (-1, True)
    for rule_set in chosen:
        for kind, pattern in rule_set:
            if pattern and _robots_match(pattern, path) and len(pattern) >= best[0]:
                allow = kind == "allow"
                best = (len(pattern), allow or (len(pattern) == best[0] and best[1]))
    return best[1]


def _robots_match(pattern: str, path: str) -> bool:
    anchored = pattern.endswith("$")
    parts = pattern.rstrip("$").split("*")
    pos = 0
    for i, part in enumerate(parts):
        idx = path.find(part, pos) if i else (0 if path.startswith(part) else -1)
        if idx < 0:
            return False
        pos = idx + len(part)
    return pos == len(path) if anchored else True


@dataclass
class Session:
    """Shared HTTP state for one CLI invocation, including the byte budget.

    Every byte received (resolution metadata, robots.txt and downloads) counts against
    ``cap_bytes``; each request is capped at the remaining budget.
    """

    transport: Transport = field(default_factory=UrllibTransport)
    respect_robots: bool = True
    cap_bytes: int = DEFAULT_CAP_BYTES
    used_bytes: int = 0
    sleep: Callable[[float], None] = time.sleep
    clock: Callable[[], float] = time.monotonic
    lock_dir: Optional[Path] = None  # with a directory, one run per host at a time
    _last: dict[str, float] = field(default_factory=dict)
    _robots: dict[str, str] = field(default_factory=dict)
    _locks: dict[str, Path] = field(default_factory=dict)
    _token: str = field(default_factory=lambda: secrets.token_hex(8))
    _refresher: Optional[threading.Event] = None

    def request(self, method: str, url: str, headers: Optional[dict[str, str]] = None,
                data: Optional[bytes] = None, sink: Optional[BinaryIO] = None,
                max_bytes: Optional[int] = None, timeout: float = TIMEOUT_S,
                before_attempt: Optional[Callable[[], None]] = None) -> Response:
        """One logical request. Both transports return redirects unfollowed; they are followed
        here, after the robots check and with ``redirect_headers``, each hop paced and locked. ``before_attempt`` runs
        before every physical attempt, retries and redirect hops included."""
        hdrs = {"User-Agent": USER_AGENT, **(headers or {})}
        for _ in range(MAX_REDIRECTS + 1):
            resp = self._attempts(method, url, hdrs, data, sink, max_bytes, timeout, before_attempt)
            location = resp.headers.get("location", "")
            if resp.status not in REDIRECT_STATUSES or not location:
                return resp
            target = urllib.parse.urljoin(resp.final_url or url, location)
            self._check_robots(target)
            hdrs = redirect_headers(hdrs, url, target)
            if resp.status == 303 or (resp.status in (301, 302) and method == "POST"):
                method, data = ("HEAD" if method == "HEAD" else "GET"), None
                hdrs = {k: v for k, v in hdrs.items() if k.lower() != "content-type"}
            url = target
        raise OSError(f"more than {MAX_REDIRECTS} redirects")

    def _attempts(self, method: str, url: str, hdrs: dict[str, str], data: Optional[bytes],
                  sink: Optional[BinaryIO], max_bytes: Optional[int], timeout: float,
                  before_attempt: Optional[Callable[[], None]]) -> Response:
        self._check_robots(url)
        cap = self.remaining() if max_bytes is None else min(max_bytes, self.remaining())
        for attempt in range(1, RETRIES + 1):
            self._pace(url)
            if before_attempt is not None:
                before_attempt()
            try:
                resp = self.transport.fetch(method, url, hdrs, data, timeout, sink, cap)
            except SizeCapExceeded:
                raise
            except (OSError, urllib.error.URLError, subprocess.TimeoutExpired):
                if attempt == RETRIES:
                    raise
                self._rewind(sink)
                self.sleep(BACKOFF_S[attempt - 1])
                continue
            if resp.status in RETRY_STATUSES and attempt < RETRIES:
                wait = retry_wait(resp.status, resp.headers, attempt)
                if wait > MAX_RETRY_WAIT_S:
                    self.used_bytes += resp.bytes_written
                    raise RetryWaitTooLong(f"HTTP {resp.status}: the server asked to wait {wait:.0f} s before a retry "
                                           f"(Retry-After), more than the {MAX_RETRY_WAIT_S:.0f} s cap; not retried")
                self._rewind(sink)
                self.sleep(wait)
                continue
            self.used_bytes += resp.bytes_written
            if resp.final_url and resp.final_url != url:
                # Safety net for a transport that followed a redirect on its own.
                self._check_robots(resp.final_url)
            return resp
        raise AssertionError("unreachable")

    def remaining(self) -> int:
        return max(self.cap_bytes - self.used_bytes, 0)

    def _check_robots(self, url: str) -> None:
        if self.respect_robots and not self.robots_allowed(url):
            raise RobotsDisallowed(f"robots.txt disallows {urllib.parse.urlsplit(url).path}")

    def get_text(self, url: str, headers: Optional[dict[str, str]] = None) -> str:
        resp = self.request("GET", url, headers)
        if resp.status != 200:
            raise OSError(f"HTTP {resp.status} for {url}")
        return resp.body.decode("utf-8-sig", errors="replace")

    def robots_allowed(self, url: str) -> bool:
        parts = urllib.parse.urlsplit(url)
        host = f"{parts.scheme}://{parts.netloc}"
        if host not in self._robots:
            self._robots[host] = self._fetch_robots(host)
        path = parts.path or "/"
        if parts.query:
            path += "?" + parts.query
        return robots_allows(self._robots[host], USER_AGENT, path)

    def _fetch_robots(self, host: str) -> str:
        if self.remaining() == 0:
            raise SizeCapExceeded("byte budget exhausted before reading robots.txt")
        self._pace(host)
        try:
            resp = self.transport.fetch("GET", host + "/robots.txt", {"User-Agent": USER_AGENT},
                                        None, 30.0, None, ROBOTS_MAX_BYTES)
        except SizeCapExceeded:
            return "User-agent: *\nDisallow: /\n"  # larger than 1 MiB: conservative disallow-all
        except (OSError, urllib.error.URLError, subprocess.TimeoutExpired):
            return "User-agent: *\nDisallow: /\n"  # RFC 9309 2.3.1.4: unreachable means disallow
        if resp.bytes_written > self.remaining():
            raise SizeCapExceeded("byte budget exhausted while reading robots.txt")
        self.used_bytes += resp.bytes_written
        if resp.status >= 500:
            return "User-agent: *\nDisallow: /\n"
        if resp.status != 200 or "html" in resp.headers.get("content-type", ""):
            return ""  # 4xx (or an HTML error page) means no rules
        return resp.body.decode("utf-8", errors="replace")

    def _pace(self, url: str) -> None:
        self._lock(urllib.parse.urlsplit(url).hostname or "")
        host = urllib.parse.urlsplit(url).netloc
        spacing = max(HOST_SPACING_S.get(host, DEFAULT_SPACING_S), DEFAULT_SPACING_S)
        wait = spacing - (self.clock() - self._last.get(host, -1e9))
        if wait > 0:
            self.sleep(wait)
        self._last[host] = self.clock()

    def _lock(self, host: str) -> None:
        """Take ``<lock_dir>/<host>.lock`` on the first request to a host; kept until ``close``."""
        if self.lock_dir is None or host in self._locks:
            return
        self.lock_dir.mkdir(parents=True, exist_ok=True)
        path = self.lock_dir / f"{host}.lock"
        for _ in range(3):
            try:
                fd = os.open(path, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o644)
            except FileExistsError:
                try:
                    stat = path.stat()
                    holder = path.read_text(encoding="utf-8").strip()
                except FileNotFoundError:
                    continue  # released meanwhile; try again
                age = time.time() - stat.st_mtime
                if age < LOCK_STALE_S:
                    raise HostBusy(f"another loader run is using {host} (lock {path}: {holder}); this run "
                                   "stops instead of waiting. Rerun when it has finished; if no run is "
                                   f"active, delete the lock file (it counts as stale after "
                                   f"{LOCK_STALE_S / 3600:.0f} hours).") from None
                self._take_stale(path, stat.st_ino, f"{age / 3600:.1f} hours old ({holder})")
                continue
            with os.fdopen(fd, "w", encoding="utf-8") as fh:
                fh.write(f"pid {os.getpid()} token {self._token} "
                         f"since {dt.datetime.now(dt.timezone.utc):%Y-%m-%dT%H:%M:%SZ}\n")
            self._locks[host] = path
            if self._refresher is None:
                self._refresher = threading.Event()
                threading.Thread(target=self._keep_locks_fresh, args=(self._refresher,), daemon=True).start()
            return
        raise HostBusy(f"could not take the lock {path} for {host}")

    def _take_stale(self, path: Path, inode: int, described: str) -> None:
        """Move a stale lock aside with one atomic rename, so only one run can claim it. If the
        file moved is no longer the stale one (another run replaced it first), put it back."""
        moved = path.with_name(f"{path.name}.stale-{self._token}")
        try:
            os.rename(path, moved)
        except FileNotFoundError:
            return  # another run moved it first; the caller tries to create the lock again
        if moved.stat().st_ino != inode:
            try:
                os.link(moved, path)  # never overwrites a lock created meanwhile
            except FileExistsError:
                pass
            moved.unlink()
            raise HostBusy(f"another loader run replaced the stale lock {path} first; this run stops")
        moved.unlink()
        print(f"lock {path} is {described}, older than {LOCK_STALE_S / 3600:.0f} hours: "
              "treated as stale and replaced", file=sys.stderr)

    def _keep_locks_fresh(self, stop: threading.Event) -> None:
        while not stop.wait(LOCK_REFRESH_S):
            self.touch_locks()

    def touch_locks(self) -> None:
        """Set the modification time of every lock this session holds to now."""
        for path in list(self._locks.values()):
            try:
                os.utime(path)
            except FileNotFoundError:
                pass

    def close(self) -> None:
        """Release every host lock this session took and still owns (its token is in the file)."""
        if self._refresher is not None:
            self._refresher.set()
            self._refresher = None
        for path in self._locks.values():
            try:
                owned = f" token {self._token} " in path.read_text(encoding="utf-8")
            except FileNotFoundError:
                continue
            if owned:
                path.unlink(missing_ok=True)
        self._locks.clear()

    @staticmethod
    def _rewind(sink: Optional[BinaryIO]) -> None:
        if sink is not None:
            sink.seek(0)
            sink.truncate()


def retry_after(headers: dict[str, str]) -> Optional[float]:
    """Seconds asked for by a Retry-After header (delay seconds or an HTTP date), else None."""
    value = headers.get("retry-after", "").strip()
    if value.isdigit():
        return float(value)
    try:
        when = email.utils.parsedate_to_datetime(value)
    except (TypeError, ValueError):
        return None
    if when.tzinfo is None:
        when = when.replace(tzinfo=dt.timezone.utc)
    return max((when - dt.datetime.now(dt.timezone.utc)).total_seconds(), 0.0)


def retry_wait(status: int, headers: dict[str, str], attempt: int) -> float:
    """Wait before the next attempt: HTTP 429 waits what Retry-After asks, or
    RATE_LIMITED_WAIT_S without it; a 5xx waits BACKOFF_S, longer when Retry-After asks."""
    after = retry_after(headers)
    if status == 429:
        return RATE_LIMITED_WAIT_S if after is None else after
    return BACKOFF_S[attempt - 1] if after is None else max(after, BACKOFF_S[attempt - 1])
