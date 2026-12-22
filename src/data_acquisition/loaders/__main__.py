"""CLI: python3 -m src.data_acquisition.loaders --source <id> [--dry-run|--probe|--fetch] [--city london]."""
from __future__ import annotations

import argparse
import datetime as dt
import os
import re
import sys
from pathlib import Path

from . import LOADERS
from .base import ROOT, Outcome, RunContext
from .http import DEFAULT_CAP_BYTES, CurlTransport, HostBusy, Session, UrllibTransport
from .registry import load_city, registry_row

FAILING = {"failed"}
HOST_BUSY_EXIT = 2
DEFAULT_ENV_FILE = ROOT / ".env"


def load_env_file(path: Path) -> list[str]:
    """Load ``NAME=VALUE`` lines into os.environ without overriding variables already set.

    Supported: blank lines and lines starting with ``#`` are ignored; an optional ``export``
    followed by whitespace; whitespace around the name and the value; a value in matching
    single or double quotes is the text inside them, with anything after the closing quote
    ignored and no escape processing; in an unquoted value, whitespace followed by ``#``
    starts a comment. A UTF-8 byte order mark is ignored. Lines without ``=`` are skipped.
    Returns the names loaded, never values.
    """
    loaded = []
    for raw in path.read_text(encoding="utf-8-sig").splitlines():
        line = re.sub(r"^export\s+", "", raw.strip())
        name, sep, value = line.partition("=")
        name, value = name.strip(), value.strip()
        if not sep or not name or name.startswith("#"):
            continue
        if value[:1] in ("'", '"') and value.find(value[0], 1) > 0:
            value = value[1:value.find(value[0], 1)]
        else:
            value = re.split(r"\s+#", value, maxsplit=1)[0]
        if name not in os.environ:
            os.environ[name] = value
            loaded.append(name)
    return loaded


def parse_args(argv: list[str]) -> argparse.Namespace:
    p = argparse.ArgumentParser(prog="python3 -m src.data_acquisition.loaders", description=__doc__)
    p.add_argument("--source", action="append", default=[], help="registry source_id (repeatable)")
    p.add_argument("--list", action="store_true", help="list available loaders")
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--dry-run", action="store_true", help="print the plan; no network (default)")
    mode.add_argument("--probe", action="store_true", help="resolve targets, then HEAD each one")
    mode.add_argument("--fetch", action="store_true", help="download into data/landing/<source_id>/")
    p.add_argument("--city", default="london")
    p.add_argument("--start", type=dt.date.fromisoformat, help="window start, YYYY-MM-DD, inclusive")
    p.add_argument("--end", type=dt.date.fromisoformat,
                   help="window end, YYYY-MM-DD, exclusive for every loader: --start 2023-01-01 "
                        "--end 2024-01-01 selects 2023 only (year-based loaders use the years the "
                        "window touches)")
    p.add_argument("--allow-large", action="store_true",
                   help=f"lift the {DEFAULT_CAP_BYTES:,} byte budget (counts every byte received)")
    p.add_argument("--refresh", action="store_true", help="download again even when sha256 matches")
    p.add_argument("--ignore-robots", action="store_true", help="do not enforce robots.txt (recorded)")
    p.add_argument("--transport", choices=("urllib", "curl"), default="urllib")
    p.add_argument("--env-file", type=Path, default=None,
                   help=f"KEY=VALUE file loaded into the environment without overriding set variables "
                        f"(default: {DEFAULT_ENV_FILE} when it exists); values are never printed")
    p.add_argument("--job-timeout", type=float, default=7200.0,
                   help="seconds to wait for one Copernicus retrieval job (default 7200)")
    p.add_argument("--max-sensors", type=int, help="OpenAQ: fetch daily data for at most this many sensors")
    p.add_argument("--refresh-metadata", action="store_true",
                   help="OpenAQ: request locations and sensors again instead of reusing the cache "
                        "(reused when younger than 24 hours)")
    args = p.parse_args(argv)
    if not args.list and not args.source:
        p.error("give --source (repeatable) or --list")
    if bool(args.start) != bool(args.end) or (args.start and args.start >= args.end):
        p.error("--start and --end go together and --start must precede --end")
    if args.env_file is not None and not args.env_file.is_file():
        p.error(f"--env-file {args.env_file} is not a file")
    unknown = [s for s in args.source if s not in LOADERS]
    if unknown:
        p.error(f"no loader for: {', '.join(unknown)} (see --list)")
    return args


def format_outcome(o: Outcome) -> str:
    detail = "; ".join(x for x in (o.error, o.note) if x)
    return f"  {o.status:<18} {o.http_status or '-':>4} {o.bytes:>12,} {o.file}\n      {o.url}" + (
        f"\n      {detail}" if detail else "")


def main(argv: list[str] | None = None) -> int:
    args = parse_args(sys.argv[1:] if argv is None else argv)
    env_file = args.env_file or (DEFAULT_ENV_FILE if DEFAULT_ENV_FILE.is_file() else None)
    if env_file is not None:
        names = load_env_file(env_file)
        print(f"env file {env_file}: {len(names)} variable(s) loaded" + (f" ({', '.join(names)})" if names else ""))
    if args.list:
        for sid, cls in LOADERS.items():
            print(f"{sid:<38} {(cls.__doc__ or '').strip().splitlines()[0]}")
        return 0
    session = Session(transport=CurlTransport() if args.transport == "curl" else UrllibTransport(),
                      respect_robots=not args.ignore_robots,
                      cap_bytes=10**15 if args.allow_large else DEFAULT_CAP_BYTES,
                      lock_dir=ROOT / "data" / "landing" / ".locks")
    ctx = RunContext(session=session, city=load_city(args.city), refresh=args.refresh,
                     start=args.start, end=args.end, job_timeout_s=args.job_timeout,
                     max_sensors=args.max_sensors, refresh_metadata=args.refresh_metadata)
    failed = False
    try:
        for sid in args.source:
            loader = LOADERS[sid](registry_row(sid), ctx)
            if not (args.probe or args.fetch):
                print("\n".join(loader.dry_run()))
                continue
            outcomes = loader.probe() if args.probe else loader.fetch()
            print(f"[{sid}] {'probe' if args.probe else 'fetch'}: {len(outcomes)} target(s)")
            for o in outcomes:
                print(format_outcome(o))
            failed |= any(o.status in FAILING for o in outcomes)
    except HostBusy as err:
        print(f"stopped: {err}", file=sys.stderr)
        return HOST_BUSY_EXIT
    finally:
        session.close()
    if args.probe or args.fetch:
        print(f"bytes received this run: {session.used_bytes:,}")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
