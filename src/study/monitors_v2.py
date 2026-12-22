"""London PM2.5 monitors, version 2: LAQN and AURN hourly series plus the OpenAQ daily values,
screened, reduced to daily and annual means and merged into one series per site.

Inputs (DALY_DATA_DIR, read-only):
- london_laqn_monitors/laqn_<SITE>_PM25_<year>-01-01_<year+1>-01-01.json: RawAQData.Data is a list of
  {"@MeasurementDateGMT": "YYYY-MM-DD HH:MM:SS", "@Value": "..."}; an empty @Value is a missing hour.
  The values are raw and unscreened. laqn_sites_london.json (site code, name, type, @Latitude and
  @Longitude in degrees) and laqn_site_species_london.json (PM25 measurement start and finish).
- london_defra_aurn/<CODE>_<year>.csv: UK-AIR layout, 3 header lines ("All Data GMT hour ending" on the
  second), a site-name line, a column-header line (Date, time, then per pollutant a value, a status and
  a unit column), dates dd-mm-yyyy and times hh:mm from 01:00 to 24:00. Status R is ratified, P
  provisional, P* as supplied. Only the column headed AURN_PM25 is read (not the volatile and
  non-volatile PM2.5 fractions).
- the OpenAQ daily values of stage 2a (src/study/exposure_monitors.py, project station rule).

Time convention: every hourly value is stored with the UTC start of its hour (GMT has no summer time).
AURN times are hour ending, so the start is the stated time minus one hour (24:00 of a date is the
hour from 23:00 to 24:00 of that date). LAQN times are taken as hour beginning: at the site in both
sources (HP1) the LAQN series agrees with the AURN series when the LAQN time is the start of the
AURN hour (shift_table and best_shift, reported by the stage). A UTC day is the 24 hours that start
from 00:00 to 23:00 of the date. The OpenAQ daily values keep the local date (Europe/London) of the
OpenAQ daily period, as in stage 2a.

Screening (screen_reasons, kept): S0 none; S1 (default) drops hourly values below LOWER_LIMIT or
above UPPER_LIMIT micrograms per cubic metre; S2 also drops every AURN value whose status is not R
(P* as supplied and P provisional), so AURN contributes only ratified hours. The OpenAQ daily values
are not hourly and are not screened (stage 2a already skips negative daily values).

Daily means (daily_means): the mean of the hourly values that remain after screening; a day is valid
when at least MIN_HOURS of its 24 hours remain (75 percent). Directive 2008/50/EC of 21 May 2008 on
ambient air quality and cleaner air for Europe, Annex XI, Section A: an hourly or daily aggregate
needs 75 percent of the values, that is 18 hourly values for a daily mean.

Annual means (annual): valid when at least 90 percent of the calendar days of the year have a valid
daily mean (exposure_monitors.passes, the stage 2a rule; Directive 2008/50/EC, Annex XI, Section A);
75 percent is a relaxed variant.

Stations and deduplication (laqn_stations, aurn_coordinates, identical_matches, site_map, composite):
LAQN series whose site-list coordinates lie within COINCIDENT_METRES of each other are one station,
named by the first code in alphabetical order; every other LAQN series is a station of its own code.
An AURN site first takes the coordinates of the LAQN site with the same code, then those of its UK-AIR
site-information record (UKAIR_COORDINATES), otherwise those of the
OpenAQ locations whose name matches (name_tokens) when all matches lie within MATCH_METRES of each
other. An AURN series then joins an LAQN station, in this order: an LAQN series with the same code;
the nearest LAQN series within MATCH_METRES; the LAQN series with the largest share of identical
hourly values at shift 0 (absolute difference at most IDENTICAL_TOLERANCE), when that share is at
least MIN_SHARE_IDENTICAL over at least MIN_COMMON_HOURS common hours, either over all common hours
or within one calendar year (the raw LAQN values of later years can differ in scale from the
ratified AURN values, as at TED2 and TD5); the explicit name alias of AURN_ALIASES. An AURN series that joins none of them is a station of its own code, without
coordinates unless its name matched. A joined AURN series takes the coordinates and the type of the
LAQN station. An OpenAQ location joins the nearest LAQN or own-code AURN station within MATCH_METRES.

Daily values per station (composite): the primary series of a station-year is the series of highest
precedence (below) among those with at least PRIMARY_MIN_DAYS valid days in the year; when none has
that many, the series with the most valid days. Another series of the station may fill or
replace days in that year only under the fill rule: 'agreement' (default) when its valid daily values
differ from those of the primary series by less than FILL_MAX_MAD on average over at least
FILL_MIN_COMMON_DAYS common valid days; 'all' always; 'none' never. Among the series allowed, one valid
daily value is kept per day by precedence: AURN with every hour ratified, then LAQN, then AURN with a
provisional or as-supplied hour, then OpenAQ (PRECEDENCE).

Site type (site types of the LAQN site list): the type of the LAQN site with the site code, else of
the nearest LAQN site within MATCH_METRES (exposure_monitors.match_sites); types other than
SITE_TYPES and sites without a match are unknown.
"""
from __future__ import annotations

import csv
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

from src.study import exposure_monitors as M
from src.study.exposure_cams import TO_BNG
from src.study.population import data_dir

LAQN_DIR = "london_laqn_monitors"
LAQN_SPECIES_PATH = f"{LAQN_DIR}/laqn_site_species_london.json"
LAQN_NAME = re.compile(r"laqn_([A-Z0-9]+)_PM25_(\d{4})-01-01_(\d{4})-01-01\.json")
AURN_DIR = "london_defra_aurn"
AURN_CODES: tuple[str, ...] = ("BDMP", "BEX", "CA1", "CLL2", "EA8", "HG1", "HG4", "HIL", "HORS", "HP1", "HRL", "KC1",
                               "LOFS", "LONM", "MY1", "SK5", "TED2", "THUR")
# Latitude and longitude of the UK-AIR site-information records (https://uk-air.defra.gov.uk/networks/site-info?
# site_id=<code>, read 2026-11-26) for the AURN sites that are stations of their own code; the OpenAQ name match
# placed THUR at Purfleet, 4.4 km west of the site.
UKAIR_COORDINATES: dict[str, tuple[float, float]] = {"HIL": (51.496330, -0.460861), "THUR": (51.477070, 0.317969)}
AURN_PM25 = "PM<sub>2.5</sub> particulate matter (Hourly measured)"
AURN_TIME_NOTE = "All Data GMT hour ending"
YEARS = M.YEARS

LAQN, AURN, OPENAQ = "LAQN", "AURN", "OpenAQ"
SOURCES = (AURN, LAQN, OPENAQ)
LOWER_LIMIT = 0.0  # ug m-3; S1 drops values below it (exactly 0 is kept)
UPPER_LIMIT = 500.0  # ug m-3; S1 drops values above it (exactly 500 is kept)
RATIFIED = "R"
AS_SUPPLIED = "P*"
SCENARIOS = ("S0", "S1", "S2")
DEFAULT_SCENARIO = "S1"
MIN_HOURS = 18  # of 24, Directive 2008/50/EC, Annex XI, Section A
MATCH_METRES = M.MATCH_METRES
IDENTICAL_TOLERANCE = 0.05  # half the 0.1 reporting step of the LAQN values
COINCIDENT_METRES = 10.0  # LAQN series closer than this are one station
MIN_SHARE_IDENTICAL = 0.5  # an unmatched AURN series joins the LAQN series it repeats ...
MIN_COMMON_HOURS = 1000  # ... over at least this many common hours
# AURN London Norbury Manor School (LONM, from 2025) and LAQN Croydon - Norbury Manor (CR8, closed
# 2025-04-01) share no hour, so the identical-value test cannot apply; they are joined by name.
AURN_ALIASES = {"LONM": "CR8"}
FILL_RULES = ("agreement", "all", "none")
DEFAULT_FILL = "agreement"
FILL_MAX_MAD = 1.0  # ug m-3, mean absolute daily difference to the primary series ...
FILL_MIN_COMMON_DAYS = 60  # ... over at least this many common valid days in the station-year
PRIMARY_MIN_DAYS = 60  # valid days a series needs in the year to be primary by precedence
SHIFTS: tuple[int, ...] = tuple(range(-3, 4))
SITE_TYPES = ("Roadside", "Kerbside", "Urban Background", "Suburban", "Industrial")
UNKNOWN = M.UNKNOWN
# Rank of a valid daily value at a site: lower wins. (source, every hour ratified)
PRECEDENCE = {(AURN, True): 1, (LAQN, False): 2, (AURN, False): 3, (OPENAQ, False): 4}
HOURLY_COLUMNS = ["source", "source_site", "start", "value", "status"]


# ---------- readers ----------

def read_laqn(path: Path) -> tuple[pd.DataFrame, dict]:
    """Hourly rows with a value (start is the stated GMT time, hour beginning) and the file record counts."""
    raw = json.loads(path.read_text(encoding="utf-8"))["RawAQData"]
    data = raw.get("Data") or []
    data = [data] if isinstance(data, dict) else data
    filled = [r for r in data if r.get("@Value", "") != ""]
    frame = pd.DataFrame({
        "source": LAQN, "source_site": raw["@SiteCode"],
        "start": pd.to_datetime([r["@MeasurementDateGMT"] for r in filled], format="%Y-%m-%d %H:%M:%S"),
        "value": np.array([float(r["@Value"]) for r in filled], dtype="float64"), "status": ""},
        columns=HOURLY_COLUMNS)
    return frame, {"site_code": raw["@SiteCode"], "records": len(data), "with_value": len(filled)}


def read_aurn(path: Path) -> tuple[pd.DataFrame, dict]:
    """Hourly PM2.5 rows with a value (start = stated hour ending minus one hour) and the file details."""
    lines = path.read_text(encoding="utf-8").splitlines()
    if not lines[1].startswith(AURN_TIME_NOTE):
        raise ValueError(f"{path.name}: second line {lines[1]!r} does not state {AURN_TIME_NOTE!r}")
    code = path.name.split("_")[0]
    name = next(cell for cell in next(csv.reader([lines[3]])) if cell.strip())
    at = next(i for i, line in enumerate(lines) if line.startswith("Date,time"))
    header = next(csv.reader([lines[at]]))
    info = {"site_code": code, "site_name": name, "has_pm25": AURN_PM25 in header, "records": 0, "with_value": 0}
    if not info["has_pm25"]:
        return pd.DataFrame(columns=HOURLY_COLUMNS), info
    i = header.index(AURN_PM25)
    if header[i + 1:i + 3] != ["status", "unit"]:
        raise ValueError(f"{path.name}: PM2.5 column not followed by status and unit")
    days, hours, values, status = [], [], [], []
    for row in csv.reader(lines[at + 1:]):
        if not row or not row[0].strip():
            continue
        info["records"] += 1
        value = row[i] if len(row) > i else ""
        if value == "":
            continue
        if not re.fullmatch(r"\d\d:00", row[1]):
            raise ValueError(f"{path.name}: time {row[1]!r}")
        days.append(row[0])
        hours.append(int(row[1][:2]))
        values.append(float(value))
        status.append(row[i + 1])
    info["with_value"] = len(values)
    start = pd.to_datetime(days, format="%d-%m-%Y") + pd.to_timedelta(np.array(hours) - 1, unit="h")
    frame = pd.DataFrame({"source": AURN, "source_site": code, "start": start,
                          "value": np.array(values, dtype="float64"), "status": status}, columns=HOURLY_COLUMNS)
    return frame, info


def load_hourly(root: Path | None = None) -> dict:
    """The tidy hourly table of both sources (sorted, no repeated source-site-hour) and per-file details."""
    root = root or data_dir()
    parts, laqn_files, aurn_files = [], [], []
    for path in sorted((root / LAQN_DIR).glob("laqn_*_PM25_*.json")):
        match = LAQN_NAME.fullmatch(path.name)
        if not match:
            raise ValueError(f"unexpected LAQN file name {path.name}")
        frame, info = read_laqn(path)
        if info["site_code"] != match.group(1):
            raise ValueError(f"{path.name}: site code {info['site_code']}")
        laqn_files.append({**info, "file": path.name, "year": int(match.group(2))})
        parts.append(frame)
    for code in AURN_CODES:
        for path in sorted((root / AURN_DIR).glob(f"{code}_*.csv")):
            frame, info = read_aurn(path)
            aurn_files.append({**info, "file": path.name, "year": int(path.stem.split("_")[1])})
            parts.append(frame)
    hourly = pd.concat([p for p in parts if len(p)], ignore_index=True)
    hourly = hourly.sort_values(["source", "source_site", "start"], kind="mergesort").reset_index(drop=True)
    repeated = hourly.duplicated(["source", "source_site", "start"])
    if repeated.any():
        raise ValueError(f"{int(repeated.sum())} repeated source-site-hours")
    return {"hourly": hourly, "laqn_files": pd.DataFrame(laqn_files), "aurn_files": pd.DataFrame(aurn_files)}


def laqn_species_dates(root: Path | None = None) -> pd.DataFrame:
    """site_code, pm25_start, pm25_finish (NaT when open) of the LAQN site species list."""
    doc = json.loads(((root or data_dir()) / LAQN_SPECIES_PATH).read_text(encoding="utf-8"))
    rows = []
    for site in doc["Sites"]["Site"]:
        species = site.get("Species") or []
        for entry in [species] if isinstance(species, dict) else species:
            if entry.get("@SpeciesCode") == "PM25":
                rows.append({"site_code": site["@SiteCode"],
                             "pm25_start": pd.to_datetime(entry["@DateMeasurementStarted"] or None),
                             "pm25_finish": pd.to_datetime(entry["@DateMeasurementFinished"] or None)})
    return pd.DataFrame(rows).sort_values("site_code", kind="mergesort").reset_index(drop=True)


# ---------- screening, daily and annual means ----------

def screen_reasons(hourly: pd.DataFrame) -> pd.Series:
    """Why each hourly value is dropped under some scenario: below_0, above_500 (S1 and S2),
    aurn_as_supplied, aurn_provisional (S2 only), or '' when kept under every scenario."""
    reason = pd.Series("", index=hourly.index, dtype=object)
    aurn = hourly["source"] == AURN
    reason[aurn & (hourly["status"] != RATIFIED)] = "aurn_provisional"
    reason[aurn & (hourly["status"] == AS_SUPPLIED)] = "aurn_as_supplied"
    reason[hourly["value"] > UPPER_LIMIT] = "above_500"
    reason[hourly["value"] < LOWER_LIMIT] = "below_0"
    return reason


def kept(reasons: pd.Series, scenario: str) -> pd.Series:
    """True for the hourly values kept under the scenario."""
    if scenario == "S0":
        return pd.Series(True, index=reasons.index)
    if scenario == "S1":
        return ~reasons.isin(["below_0", "above_500"])
    if scenario == "S2":
        return reasons == ""
    raise ValueError(f"unknown scenario {scenario}")


def daily_means(hourly: pd.DataFrame) -> pd.DataFrame:
    """source, source_site, date (UTC day), n_hours, value (mean of the hours), ratified (every hour R),
    valid (at least MIN_HOURS hours): one row per source-site-day with at least one hour."""
    work = hourly.assign(day=hourly["start"].dt.normalize(), ratified=hourly["status"] == RATIFIED)
    out = work.groupby(["source", "source_site", "day"], as_index=False, sort=True).agg(
        n_hours=("value", "size"), value=("value", "mean"), ratified=("ratified", "all"))
    out.insert(2, "date", out.pop("day").dt.strftime("%Y-%m-%d"))
    out["valid"] = out["n_hours"] >= MIN_HOURS
    return out


def openaq_daily(valid_days: pd.DataFrame) -> pd.DataFrame:
    """The stage 2a valid OpenAQ location-days in the layout of daily_means (n_hours missing)."""
    return pd.DataFrame({"source": OPENAQ, "source_site": valid_days["location_id"].astype(str),
                         "date": valid_days["date"], "n_hours": np.nan, "value": valid_days["pm25"],
                         "ratified": False, "valid": True})


def series_years(work: pd.DataFrame, fill: str) -> pd.DataFrame:
    """site, year, source, source_site, valid_days, rank, primary (bool), primary_by, allowed (bool): every
    series with a valid day in a station-year, its primary series, and whether the fill rule lets it contribute.
    The primary series is the series of highest precedence (rank: AURN with every valid day ratified, LAQN, other
    AURN, OpenAQ; ties to more valid days, then the code) among those with at least PRIMARY_MIN_DAYS valid days in
    the year (primary_by 'precedence'); when no series has that many, the series with the most valid days
    (ties to the rank, then the code; primary_by 'most_days')."""
    valid = work[work["valid"]]
    keys = ["site", "year", "source", "source_site"]
    out = valid.groupby(keys, as_index=False).agg(valid_days=("value", "size"), ratified=("ratified", "all"))
    out["rank"] = [PRECEDENCE[(src, bool(r) and src == AURN)] for src, r in zip(out["source"], out["ratified"])]
    out["enough"] = out["valid_days"] >= PRIMARY_MIN_DAYS
    station_enough = out.groupby(["site", "year"])["enough"].transform("any")
    out["primary_by"] = np.where(station_enough, "precedence", "most_days")
    by_precedence = out.sort_values(["site", "year", "enough", "rank", "valid_days", "source_site"],
                                    ascending=[True, True, False, True, False, True], kind="mergesort")
    by_days = out.sort_values(["site", "year", "valid_days", "rank", "source_site"],
                              ascending=[True, True, False, True, True], kind="mergesort")
    first_precedence = ~by_precedence.duplicated(["site", "year"]).reindex(out.index)
    first_days = ~by_days.duplicated(["site", "year"]).reindex(out.index)
    out["primary"] = np.where(station_enough, first_precedence, first_days)
    out = out.sort_values(["site", "year", "rank", "source_site"], kind="mergesort")
    if fill == "all":
        out["allowed"] = True
    elif fill == "none":
        out["allowed"] = out["primary"]
    elif fill == "agreement":
        values = valid.set_index(["site", "year", "source", "source_site", "date"])["value"].sort_index()
        primary = out[out["primary"]].set_index(["site", "year"])
        allowed = []
        for r in out.itertuples(index=False):
            if r.primary:
                allowed.append(True)
                continue
            p = primary.loc[(r.site, r.year)]
            mine = values.loc[(r.site, r.year, r.source, r.source_site)]
            theirs = values.loc[(r.site, r.year, p["source"], p["source_site"])]
            common = mine.index.intersection(theirs.index)
            allowed.append(len(common) >= FILL_MIN_COMMON_DAYS
                           and float((mine[common] - theirs[common]).abs().mean()) < FILL_MAX_MAD)
        out["allowed"] = allowed
    else:
        raise ValueError(f"unknown fill rule {fill}")
    return out.drop(columns=["ratified", "enough"]).reset_index(drop=True)


def composite(daily: pd.DataFrame, sites: pd.DataFrame, fill: str = DEFAULT_FILL) -> pd.DataFrame:
    """site, date, source, source_site, n_hours, value, valid, primary, from_primary: one row per station and
    day. Series that the fill rule (series_years) excludes from a station-year are dropped; among the rest the
    kept row is the valid daily value of the highest precedence (PRECEDENCE; ties by source_site); a day with
    no valid value keeps the highest-precedence row with data, marked not valid. primary names the primary
    series of the station-year ('' without any valid day)."""
    work = daily.merge(sites[["source", "source_site", "site"]], on=["source", "source_site"], how="inner",
                       validate="many_to_one")
    work["year"] = work["date"].str[:4].astype(int)
    years = series_years(work, fill)
    keys = ["site", "year", "source", "source_site"]
    work = work.merge(years[keys + ["allowed"]], on=keys, how="left")
    work = work[work["allowed"].isna() | work["allowed"].astype(bool)].drop(columns="allowed")
    prim = years[years["primary"]].assign(primary=lambda f: f["source"] + " " + f["source_site"])[
        ["site", "year", "primary", "primary_by"]]
    work = work.merge(prim, on=["site", "year"], how="left")
    work["primary"] = work["primary"].fillna("")
    work["primary_by"] = work["primary_by"].fillna("")
    work["from_primary"] = (work["source"] + " " + work["source_site"]) == work["primary"]
    work["rank"] = [PRECEDENCE[(s, bool(r) and s == AURN)] for s, r in zip(work["source"], work["ratified"])]
    work = work.sort_values(["site", "date", "valid", "rank", "source_site"], ascending=[True, True, False, True, True],
                            kind="mergesort")
    out = work.drop_duplicates(["site", "date"], keep="first")
    out = out.assign(n_hours=out["n_hours"].astype("Int64"))
    return out[["site", "date", "source", "source_site", "n_hours", "value", "valid", "primary", "primary_by",
                "from_primary"]].reset_index(drop=True)


def annual(days: pd.DataFrame, site_ids: list[str], years: tuple[int, ...] = YEARS) -> pd.DataFrame:
    """site, year, days_in_year, valid_days, days_<source>, source_mix, primary, days_other_series,
    completeness, pm25 (mean of the valid days, NaN without any), passes_90, passes_75: one row per site and
    year. days_other_series counts the valid days not taken from the primary series."""
    valid = days[days["valid"]].assign(year=lambda f: f["date"].str[:4].astype(int))
    means = valid.groupby(["site", "year"])["value"].agg(["size", "mean"])
    by_source = valid.groupby(["site", "year", "source"]).size()
    other = valid[~valid["from_primary"]].groupby(["site", "year"]).size()
    first = valid.drop_duplicates(["site", "year"]).set_index(["site", "year"])
    primary, primary_by = first["primary"], first["primary_by"]
    rows = []
    for site in sorted(site_ids):
        for year in years:
            n, mean = means.loc[(site, year)] if (site, year) in means.index else (0, np.nan)
            n = int(n)
            counts = {s: int(by_source.get((site, year, s), 0)) for s in SOURCES}
            rows.append({"site": site, "year": year, "days_in_year": M.days_in_year(year), "valid_days": n,
                         **{f"days_{s}": counts[s] for s in SOURCES},
                         "source_mix": "+".join(s for s in SOURCES if counts[s]) or "none",
                         "primary": primary.get((site, year), ""), "primary_by": primary_by.get((site, year), ""),
                         "days_other_series": int(other.get((site, year), 0)),
                         "completeness": n / M.days_in_year(year), "pm25": mean,
                         "passes_90": M.passes(n, year, M.COMPLETENESS),
                         "passes_75": M.passes(n, year, M.COMPLETENESS_RELAXED)})
    return pd.DataFrame(rows)


# ---------- sites ----------

def name_tokens(name: str) -> frozenset[str]:
    """Lower-case words of a site name without 'london' and without EEA codes such as UKA00266."""
    return frozenset(t for t in re.findall(r"[a-z0-9]+", name.lower()) if t != "london" and not re.fullmatch(r"uka\d+", t))


def metres_between(lat1, lon1, lat2, lon2) -> np.ndarray:
    """Distances in metres in EPSG:27700 (British National Grid)."""
    e1, n1 = TO_BNG.transform(np.asarray(lon1, dtype="float64"), np.asarray(lat1, dtype="float64"))
    e2, n2 = TO_BNG.transform(np.asarray(lon2, dtype="float64"), np.asarray(lat2, dtype="float64"))
    return np.hypot(np.asarray(e1) - e2, np.asarray(n1) - n2)


def aurn_coordinates(aurn_sites: pd.DataFrame, laqn_meta: pd.DataFrame, locations: list[dict]) -> pd.DataFrame:
    """For each AURN site (site_code, site_name): lat, lon and how they were found: laqn_code (an LAQN site with
    the same code), ukair_record (UKAIR_COORDINATES), openaq_name (OpenAQ locations whose name tokens contain or are contained in those of the
    AURN name, all within MATCH_METRES of the first by id) or unresolved (no match, or matches further apart)."""
    meta = laqn_meta.set_index("site_code")
    located = sorted((loc for loc in locations if loc.get("coordinates")), key=lambda loc: loc["id"])
    rows = []
    for site in aurn_sites.itertuples(index=False):
        row = {"site_code": site.site_code, "site_name": site.site_name, "lat": np.nan, "lon": np.nan,
               "resolved_by": "unresolved", "matched": ""}
        if site.site_code in meta.index:
            row.update(lat=meta.loc[site.site_code, "lat"], lon=meta.loc[site.site_code, "lon"],
                       resolved_by="laqn_code", matched=f"LAQN {site.site_code}")
        elif site.site_code in UKAIR_COORDINATES:
            lat, lon = UKAIR_COORDINATES[site.site_code]
            row.update(lat=lat, lon=lon, resolved_by="ukair_record", matched=f"UK-AIR {site.site_code}")
        else:
            mine = name_tokens(site.site_name)
            hits = [loc for loc in located if (theirs := name_tokens(loc["name"])) and (mine <= theirs or theirs <= mine)]
            if hits:
                lat = [h["coordinates"]["latitude"] for h in hits]
                lon = [h["coordinates"]["longitude"] for h in hits]
                spread = metres_between([lat[0]] * len(hits), [lon[0]] * len(hits), lat, lon)
                listing = "; ".join(f"OpenAQ {h['id']} {h['name']}" for h in hits)
                if spread.max() <= MATCH_METRES:
                    row.update(lat=float(lat[0]), lon=float(lon[0]), resolved_by="openaq_name", matched=listing)
                else:
                    row["matched"] = f"ambiguous: {listing}"
        rows.append(row)
    return pd.DataFrame(rows)


def nearest_within(lat: float, lon: float, candidates: pd.DataFrame, metres: float = MATCH_METRES) -> str:
    """Code of the nearest candidate (columns code, lat, lon) within the limit, or '' (ties to the first)."""
    if candidates.empty:
        return ""
    distance = metres_between(np.full(len(candidates), lat), np.full(len(candidates), lon),
                              candidates["lat"].to_numpy(), candidates["lon"].to_numpy())
    k = int(np.argmin(distance))
    return str(candidates["code"].iloc[k]) if distance[k] <= metres else ""


def laqn_stations(laqn_codes: list[str], laqn_meta: pd.DataFrame, metres: float = COINCIDENT_METRES) -> dict:
    """LAQN code to station: a series within the limit of an alphabetically earlier series joins that
    series' station; otherwise it is a station of its own code."""
    meta = laqn_meta.set_index("site_code")
    station: dict = {}
    for code in sorted(laqn_codes):
        earlier = [c for c in station if station[c] == c]
        found = ""
        if earlier and metres >= 0:
            found = nearest_within(meta.loc[code, "lat"], meta.loc[code, "lon"],
                                   pd.DataFrame({"code": earlier, "lat": meta.loc[earlier, "lat"].to_numpy(),
                                                 "lon": meta.loc[earlier, "lon"].to_numpy()}), metres)
        station[code] = found or code
    return station


def identical_matches(hourly: pd.DataFrame) -> pd.DataFrame:
    """aurn, laqn, n, mean_a (AURN), mean_b (LAQN), mad, share_identical, r: agreement at shift 0 of every AURN
    series with every LAQN series over their common hours (all recorded values), for pairs with a common hour;
    best_year, best_year_n, best_year_share: the calendar year with at least MIN_COMMON_HOURS common hours and the
    largest share of identical values (missing when no year has that many hours)."""
    series = {key: part.set_index("start")["value"] for key, part in hourly.groupby(["source", "source_site"])}
    rows = []
    for (source, a_code), a in series.items():
        if source != AURN:
            continue
        for (other, l_code), b in series.items():
            if other != LAQN:
                continue
            joined = pd.concat([a.rename("a"), b.rename("b")], axis=1, join="inner")
            if not len(joined):
                continue
            best = {"best_year": np.nan, "best_year_n": 0, "best_year_share": np.nan}
            for year, part in joined.groupby(joined.index.year):
                if len(part) >= MIN_COMMON_HOURS:
                    share = agreement(part["a"], part["b"])["share_identical"]
                    if pd.isna(best["best_year_share"]) or share > best["best_year_share"]:
                        best = {"best_year": int(year), "best_year_n": len(part), "best_year_share": share}
            rows.append({"aurn": a_code, "laqn": l_code, **agreement(joined["a"], joined["b"]), **best})
    return pd.DataFrame(rows, columns=["aurn", "laqn", "n", "mean_a", "mean_b", "mad", "share_identical", "r",
                                       "best_year", "best_year_n", "best_year_share"])


def duplicate_of(matches: pd.DataFrame) -> dict:
    """AURN code to the LAQN code with the largest share of identical values over all common hours (then more
    hours, then the code), among pairs with at least MIN_SHARE_IDENTICAL over at least MIN_COMMON_HOURS hours,
    over all common hours or within one calendar year."""
    overall = (matches["share_identical"] >= MIN_SHARE_IDENTICAL) & (matches["n"] >= MIN_COMMON_HOURS)
    one_year = matches["best_year_share"].fillna(0) >= MIN_SHARE_IDENTICAL
    ok = matches[overall | one_year]
    ok = ok.sort_values(["aurn", "share_identical", "n", "laqn"], ascending=[True, False, False, True], kind="mergesort")
    return dict(zip(ok.drop_duplicates("aurn")["aurn"], ok.drop_duplicates("aurn")["laqn"]))


def site_map(laqn_codes: list[str], aurn: pd.DataFrame, openaq: pd.DataFrame, laqn_meta: pd.DataFrame,
             duplicates: dict | None = None, aliases: dict | None = None,
             coincident_metres: float = COINCIDENT_METRES) -> pd.DataFrame:
    """source, source_site, site (station), rule: the station of every source series (rules in the module
    docstring). aurn holds site_code, lat, lon (NaN when unresolved); openaq holds location_id, lat, lon;
    duplicates maps an AURN code to the LAQN code it repeats (duplicate_of); aliases defaults to AURN_ALIASES.
    A negative coincident_metres keeps every LAQN series apart."""
    aliases = AURN_ALIASES if aliases is None else aliases
    duplicates = duplicates or {}
    meta = laqn_meta.set_index("site_code")
    station = laqn_stations(laqn_codes, laqn_meta, coincident_metres)
    laqn_points = pd.DataFrame({"code": laqn_codes, "lat": meta.loc[laqn_codes, "lat"].to_numpy(),
                                "lon": meta.loc[laqn_codes, "lon"].to_numpy()})
    rows = [{"source": LAQN, "source_site": c, "site": station[c],
             "rule": "laqn" if station[c] == c else "coincident_laqn"} for c in laqn_codes]
    points = [laqn_points.assign(code=[station[c] for c in laqn_codes])]
    for a in aurn.itertuples(index=False):
        near = nearest_within(a.lat, a.lon, laqn_points) if pd.notna(a.lat) else ""
        if a.site_code in laqn_codes:
            site, rule = station[a.site_code], "same_code"
        elif near:
            site, rule = station[near], "within_50m"
        elif a.site_code in duplicates:
            site, rule = station[duplicates[a.site_code]], "identical_values"
        elif aliases.get(a.site_code) in laqn_codes:
            site, rule = station[aliases[a.site_code]], "name_alias"
        else:
            site, rule = a.site_code, "own"
        rows.append({"source": AURN, "source_site": a.site_code, "site": site, "rule": rule})
        if rule == "own" and pd.notna(a.lat):
            points.append(pd.DataFrame({"code": [site], "lat": [a.lat], "lon": [a.lon]}))
    candidates = pd.concat(points, ignore_index=True)
    for o in openaq.itertuples(index=False):
        site = nearest_within(o.lat, o.lon, candidates)
        rows.append({"source": OPENAQ, "source_site": str(o.location_id), "site": site or f"OAQ{o.location_id}",
                     "rule": "within_50m" if site else "own"})
    return pd.DataFrame(rows)


def site_table(mapping: pd.DataFrame, aurn: pd.DataFrame, openaq: pd.DataFrame, laqn_meta: pd.DataFrame) -> pd.DataFrame:
    """site, name, sources, lat, lon, coordinates_from, site_type, laqn_type_from: one row per merged site.
    Coordinates: the LAQN site of the code, else the resolved AURN site, else the OpenAQ location."""
    meta = laqn_meta.set_index("site_code")
    aurn_by = aurn.set_index("site_code")
    oaq_by = openaq.assign(source_site=openaq["location_id"].astype(str)).set_index("source_site")
    rows = []
    for site, part in mapping.groupby("site", sort=True):
        members = {s: sorted(part.loc[part["source"] == s, "source_site"]) for s in SOURCES}
        row = {"site": site, "sources": "+".join(s for s in SOURCES if members[s]),
               "aurn_codes": "; ".join(members[AURN]), "openaq_locations": "; ".join(members[OPENAQ]),
               "name": "", "lat": np.nan, "lon": np.nan, "coordinates_from": "none"}
        if site in meta.index:
            row.update(name=meta.loc[site, "site_name"], lat=meta.loc[site, "lat"], lon=meta.loc[site, "lon"],
                       coordinates_from="laqn_site_list")
        elif members[AURN] and pd.notna(aurn_by.loc[members[AURN][0], "lat"]):
            a = aurn_by.loc[members[AURN][0]]
            row.update(name=a["site_name"], lat=a["lat"], lon=a["lon"], coordinates_from=f"aurn_{a['resolved_by']}")
        elif members[AURN]:
            row.update(name=aurn_by.loc[members[AURN][0], "site_name"])
        if pd.isna(row["lat"]) and members[OPENAQ]:
            o = oaq_by.loc[members[OPENAQ][0]]
            row.update(name=row["name"] or o["name"], lat=o["lat"], lon=o["lon"], coordinates_from="openaq_location")
        rows.append(row)
    sites = pd.DataFrame(rows)
    sites["site_type"], sites["laqn_type_from"] = UNKNOWN, ""
    in_meta = sites["site"].isin(meta.index)
    sites.loc[in_meta, "site_type"] = meta.loc[sites.loc[in_meta, "site"], "site_type"].to_numpy()
    sites.loc[in_meta, "laqn_type_from"] = "same_code"
    other = ~in_meta & sites["lat"].notna()
    if other.any():
        east, north = TO_BNG.transform(sites.loc[other, "lon"].to_numpy(), sites.loc[other, "lat"].to_numpy())
        matched = M.match_sites(pd.DataFrame({"location_id": sites.loc[other, "site"].to_numpy(), "easting": east,
                                              "northing": north}), laqn_meta)
        sites.loc[other, "site_type"] = matched["site_type"].to_numpy()
        sites.loc[other, "laqn_type_from"] = np.where(matched["site_type"] != UNKNOWN,
                                                      "nearest_within_" + f"{MATCH_METRES:.0f}m", "")
    sites.loc[~sites["site_type"].isin(SITE_TYPES), "site_type"] = UNKNOWN
    return sites


# ---------- agreement between sources ----------

def agreement(a, b) -> dict:
    """n, mean_a, mean_b, mad (mean absolute difference), share_identical (absolute difference at most
    IDENTICAL_TOLERANCE), r (Pearson; missing with fewer than 3 pairs or no variation) of paired values."""
    a = np.asarray(a, dtype="float64")
    b = np.asarray(b, dtype="float64")
    n = len(a)
    out = {"n": n, "mean_a": np.nan, "mean_b": np.nan, "mad": np.nan, "share_identical": np.nan, "r": np.nan}
    if n == 0:
        return out
    diff = np.abs(a - b)
    out.update(mean_a=float(a.mean()), mean_b=float(b.mean()), mad=float(diff.mean()),
               share_identical=float((diff <= IDENTICAL_TOLERANCE + 1e-9).mean()))
    if n >= 3 and np.ptp(a) > 0 and np.ptp(b) > 0:
        out["r"] = float(np.corrcoef(a, b)[0, 1])
    return out


def shift_table(a: pd.Series, b: pd.Series, shifts: tuple[int, ...] = SHIFTS) -> pd.DataFrame:
    """agreement() of series a moved later by k hours against series b (both indexed by hour start), per k."""
    rows = []
    for k in shifts:
        moved = pd.Series(a.to_numpy(), index=a.index + pd.Timedelta(hours=k))
        joined = pd.concat([moved.rename("a"), b.rename("b")], axis=1, join="inner")
        rows.append({"shift_hours": k, **agreement(joined["a"], joined["b"])})
    return pd.DataFrame(rows)


def best_shift(table: pd.DataFrame) -> int:
    """The shift with the largest share of identical values; ties go to the smaller MAD, then the smaller |k|."""
    order = table.assign(abs_k=table["shift_hours"].abs()).sort_values(
        ["share_identical", "mad", "abs_k"], ascending=[False, True, True], kind="mergesort")
    return int(order["shift_hours"].iloc[0])


def load_monitors_v2(root: Path | None = None) -> dict:
    """Everything the stage needs: hourly table, screening reasons, daily values per source and scenario,
    the site mapping and table, the merged daily and annual series per scenario, and the inputs read."""
    root = root or data_dir()
    hourly = load_hourly(root)
    table = hourly["hourly"]
    reasons = screen_reasons(table)
    laqn_meta = M.load_laqn_sites(root)
    stage2a = M.load_monitors(root)
    doc = M.load_locations(root / M.OPENAQ_DIR)
    aurn_files = hourly["aurn_files"]
    aurn_sites = aurn_files[["site_code", "site_name"]].drop_duplicates("site_code").reset_index(drop=True)
    aurn_sites["has_pm25"] = aurn_sites["site_code"].isin(aurn_files.loc[aurn_files["with_value"] > 0, "site_code"])
    aurn = aurn_coordinates(aurn_sites, laqn_meta, doc.get("locations", []))
    aurn = aurn.merge(aurn_sites[["site_code", "has_pm25"]], on="site_code")
    laqn_codes = sorted(table.loc[table["source"] == LAQN, "source_site"].unique())
    laqn_listed = sorted(hourly["laqn_files"]["site_code"].unique())
    openaq = stage2a["monitors"][["location_id", "name", "lat", "lon"]]
    matches = identical_matches(table)
    duplicates = duplicate_of(matches)
    with_pm25 = aurn[aurn["has_pm25"]]
    mapping = site_map(laqn_listed, with_pm25, openaq, laqn_meta, duplicates)
    sites = site_table(mapping, aurn, openaq, laqn_meta)
    # the station mapping without the identical-value, alias and coincident-coordinate rules, for the count of
    # double-counted monitor-years
    unmerged = site_map(laqn_listed, with_pm25, openaq, laqn_meta, {}, {}, -1.0)
    oaq = openaq_daily(stage2a["valid_days"])
    per_scenario, fills = {}, {}
    for scenario in SCENARIOS:
        daily = pd.concat([daily_means(table[kept(reasons, scenario)]), oaq], ignore_index=True)
        merged = composite(daily, mapping)
        per_scenario[scenario] = {"daily_sources": daily, "daily": merged,
                                  "annual": annual(merged, sorted(mapping["site"].unique()))}
        if scenario == DEFAULT_SCENARIO:
            for fill in FILL_RULES:
                merged_fill = merged if fill == DEFAULT_FILL else composite(daily, mapping, fill)
                fills[fill] = {"daily": merged_fill, "annual": annual(merged_fill, sorted(mapping["site"].unique()))}
            old = composite(daily, unmerged, "all")
            fills["unmerged_all"] = {"daily": old, "annual": annual(old, sorted(unmerged["site"].unique()))}
    return {"hourly": table, "reasons": reasons, "laqn_files": hourly["laqn_files"], "aurn_files": aurn_files,
            "laqn_codes_with_data": laqn_codes, "laqn_meta": laqn_meta, "aurn": aurn, "mapping": mapping,
            "sites": sites, "openaq": openaq, "stage2a": stage2a, "scenarios": per_scenario, "fills": fills,
            "matches": matches, "duplicates": duplicates, "unmerged": unmerged,
            "laqn_species": laqn_species_dates(root)}
