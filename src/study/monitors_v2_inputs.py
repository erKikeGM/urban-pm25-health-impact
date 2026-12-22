"""Stage 2b-1 of the DALY study: the fuller, screened London PM2.5 monitor set (LAQN, AURN and OpenAQ)
and the CAMS baseline validated against it.

Run in the study container with `make study-monitors-v2`. Reads DALY_DATA_DIR (read-only), writes tidy CSVs
and checks.json under data/processed/study/exposure_inputs_v2/ of the checkout (ignored by git; stage 1 and
stage 2a outputs are not touched) and the committed summary docs/STUDY_STAGE2B1_MONITORS.md. No network.
Output is deterministic: rows are sorted, floats have a fixed format, and the gzip file has mtime 0 and no
file name.
"""
from __future__ import annotations

import gzip
import io
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd

from src.study import exposure_cams, monitors_v2 as W, validate_cams, validate_cams_v2 as VV
from src.study.baseline import md_table
from src.study.exposure_inputs import FLOAT_FORMAT, f2, stats_rows, STATS_HEADER, write_csv
from src.study.population import data_dir

REPO = Path(__file__).resolve().parents[2]
OUT_DIR = REPO / "data" / "processed" / "study" / "exposure_inputs_v2"
DOC_PATH = REPO / "docs" / "STUDY_STAGE2B1_MONITORS.md"
REMOVAL = ("below_0", "above_500", "aurn_as_supplied", "aurn_provisional")
STATS = ["n_monitors", "n", "mean_obs", "mean_cams", "bias", "mae", "rmse", "r", "slope"]


def write_csv_gz(frame: pd.DataFrame, name: str, out_dir: Path) -> None:
    """CSV compressed with gzip level 9, mtime 0 and an empty file name, so equal content gives equal bytes."""
    text = frame.to_csv(index=False, float_format=FLOAT_FORMAT, lineterminator="\n")
    buffer = io.BytesIO()
    with gzip.GzipFile(filename="", mode="wb", compresslevel=9, fileobj=buffer, mtime=0) as handle:
        handle.write(text.encode("utf-8"))
    (out_dir / name).write_bytes(buffer.getvalue())


# ---------- tables ----------

def hourly_counts(data: dict) -> pd.DataFrame:
    """Counts per source, site and year: records in the file, hours with a value, zero, below 0, above 500,
    AURN status counts, hours kept and valid days under S0, S1 and S2."""
    hourly, reasons = data["hourly"], data["reasons"]
    work = hourly.assign(year=hourly["start"].dt.year, reason=reasons)
    keys = ["source", "source_site", "year"]
    files = pd.concat([data["laqn_files"].assign(source=W.LAQN), data["aurn_files"].assign(source=W.AURN)])
    out = files.rename(columns={"site_code": "source_site"}).groupby(keys, as_index=False)[["records"]].sum()
    grouped = work.groupby(keys)
    add = pd.DataFrame({
        "with_value": grouped.size(),
        "zero": grouped["value"].agg(lambda v: int((v == 0).sum())),
        "below_0": grouped["reason"].agg(lambda r: int((r == "below_0").sum())),
        "above_500": grouped["reason"].agg(lambda r: int((r == "above_500").sum())),
        "status_R": grouped["status"].agg(lambda s: int((s == "R").sum())),
        "status_P": grouped["status"].agg(lambda s: int((s == "P").sum())),
        "status_P_star": grouped["status"].agg(lambda s: int((s == W.AS_SUPPLIED).sum())),
    })
    for scenario in W.SCENARIOS:
        add[f"kept_{scenario}"] = work[W.kept(reasons, scenario)].groupby(keys).size()
        daily = data["scenarios"][scenario]["daily_sources"]
        daily = daily[daily["source"] != W.OPENAQ].assign(year=lambda f: f["date"].str[:4].astype(int))
        add[f"valid_days_{scenario}"] = daily[daily["valid"]].groupby(keys).size()
    out = out.merge(add.reset_index(), on=keys, how="left")
    count_columns = [c for c in out.columns if c not in keys]
    out[count_columns] = out[count_columns].fillna(0).astype(int)
    return out.sort_values(keys, kind="mergesort").reset_index(drop=True)


def screening_effect(data: dict) -> pd.DataFrame:
    """Per scenario, year (and pooled) and source (AURN, LAQN, composite): hourly values removed by each rule and
    kept, valid days; on the composite rows also monitor-years passing and the change of the annual means."""
    hourly = data["hourly"].assign(year=data["hourly"]["start"].dt.year, reason=data["reasons"])
    base = data["scenarios"]["S0"]["annual"].set_index(["site", "year"])
    rows = []
    for scenario in W.SCENARIOS:
        keep = W.kept(data["reasons"], scenario)
        daily = data["scenarios"][scenario]["daily_sources"]
        yearly = data["scenarios"][scenario]["annual"]
        merged = data["scenarios"][scenario]["daily"]
        for period in [str(y) for y in W.YEARS] + [validate_cams.POOLED]:
            in_period = (lambda f, col: f[col] == int(period)) if period != validate_cams.POOLED else (
                lambda f, col: pd.Series(True, index=f.index))
            part_h = hourly[in_period(hourly, "year")]
            part_keep = keep[part_h.index]
            days_year = daily["date"].str[:4].astype(int)
            part_d = daily[(days_year == int(period)) if period != validate_cams.POOLED else slice(None)]
            source_rows = []
            for source in (W.AURN, W.LAQN):
                mine = part_h["source"] == source
                row = {"scenario": scenario, "period": period, "source": source,
                       "hours_with_value": int(mine.sum())}
                for reason in REMOVAL:
                    row[f"removed_{reason}"] = int((mine & ~part_keep & (part_h["reason"] == reason)).sum())
                row["hours_kept"] = int((mine & part_keep).sum())
                row["valid_days"] = int((part_d["valid"] & (part_d["source"] == source)).sum())
                source_rows.append(row)
            total = {k: sum(r[k] for r in source_rows) for k in source_rows[0] if k not in ("scenario", "period",
                                                                                             "source", "valid_days")}
            y = yearly[in_period(yearly, "year")]
            m = merged[(merged["date"].str[:4].astype(int) == int(period)) if period != validate_cams.POOLED
                       else slice(None)]
            passing = y[y["passes_90"]].set_index(["site", "year"])
            common = passing.index.intersection(base.index[base["passes_90"]])
            change = passing.loc[common, "pm25"] - base.loc[common, "pm25"]
            composite = {"scenario": scenario, "period": period, "source": "composite", **total,
                         "valid_days": int(m["valid"].sum()),
                         "monitor_years_with_valid_day": int((y["valid_days"] > 0).sum()),
                         "pass_90": int(y["passes_90"].sum()), "pass_75": int(y["passes_75"].sum()),
                         "mean_pm25_pass_90": float(passing["pm25"].mean()) if len(passing) else np.nan,
                         "common_pass_90_with_S0": len(common),
                         "mean_change_vs_S0": float(change.mean()) if len(common) else np.nan,
                         "max_abs_change_vs_S0": float(change.abs().max()) if len(common) else np.nan}
            rows += source_rows + [composite]
    out = pd.DataFrame(rows)
    for column in ("monitor_years_with_valid_day", "pass_90", "pass_75", "common_pass_90_with_S0"):
        out[column] = out[column].astype("Int64")
    return out


def source_agreement(data: dict) -> tuple[pd.DataFrame, dict]:
    """Agreement at merged sites with more than one source: hourly AURN against LAQN (S0 values) for shifts of
    the LAQN series from -3 to +3 hours, and daily valid values (S1) for every pair of sources at shift 0."""
    hourly, mapping = data["hourly"], data["mapping"]
    series = {key: part.set_index("start")["value"] for key, part in hourly.groupby(["source", "source_site"])}
    daily = data["scenarios"][W.DEFAULT_SCENARIO]["daily_sources"]
    valid = {key: part.set_index("date")["value"] for key, part in daily[daily["valid"]].groupby(["source", "source_site"])}
    rows, best = [], {}
    shared = mapping.groupby("site").filter(lambda p: p["source"].nunique() > 1)
    for site, part in shared.groupby("site", sort=True):
        members = {s: sorted(part.loc[part["source"] == s, "source_site"]) for s in W.SOURCES}
        for a_code in members[W.AURN]:
            for l_code in members[W.LAQN]:
                a, l = series.get((W.AURN, a_code)), series.get((W.LAQN, l_code))
                if a is None or l is None:
                    continue
                table = W.shift_table(l, a)
                k = W.best_shift(table) if table["n"].max() > 0 else None
                best[f"{a_code}/{l_code}"] = k
                for r in table.to_dict("records"):
                    rows.append({"site": site, "level": "hourly", "source_a": W.LAQN, "site_a": l_code,
                                 "source_b": W.AURN, "site_b": a_code, **r, "best_shift": r["shift_hours"] == k})
        pairs = [(sa, ca, sb, cb) for i, sa in enumerate(W.SOURCES) for sb in W.SOURCES[i + 1:]
                 for ca in members[sa] for cb in members[sb]]
        for sa, ca, sb, cb in pairs:
            if (sa, ca) not in valid or (sb, cb) not in valid:
                continue
            joined = pd.concat([valid[(sa, ca)].rename("a"), valid[(sb, cb)].rename("b")], axis=1, join="inner")
            rows.append({"site": site, "level": "daily", "source_a": sa, "site_a": ca, "source_b": sb, "site_b": cb,
                         "shift_hours": 0, **W.agreement(joined["a"], joined["b"]), "best_shift": False})
    out = pd.DataFrame(rows)
    order = {s: i for i, s in enumerate(W.SOURCES)}
    out = out.assign(_a=out["source_a"].map(order), _b=out["source_b"].map(order)).sort_values(
        ["level", "site", "_a", "_b", "site_a", "site_b", "shift_hours"], kind="mergesort").drop(columns=["_a", "_b"])
    return out.reset_index(drop=True), best


def hourly_series(hourly: pd.DataFrame) -> dict:
    return {key: part.set_index("start")["value"] for key, part in hourly.groupby(["source", "source_site"])}


def station_merges(data: dict) -> pd.DataFrame:
    """One row per AURN series and per LAQN series joined to another LAQN station: its station, the rule that
    placed it, the LAQN series it was compared with (for an AURN series the station member with the largest
    share of identical hours; for an AURN station of its own the best LAQN series anywhere), the distance and
    the shift-0 agreement over all common hours and in the best calendar year."""
    mapping, matches, meta = data["mapping"], data["matches"], data["laqn_meta"].set_index("site_code")
    aurn = data["aurn"].set_index("site_code")
    series = hourly_series(data["hourly"])
    laqn_of = {site: sorted(p.loc[p["source"] == W.LAQN, "source_site"]) for site, p in mapping.groupby("site")}
    rows = []
    for r in mapping[mapping["source"].isin([W.AURN, W.LAQN])].itertuples(index=False):
        row = {"station": r.site, "source": r.source, "series": r.source_site, "rule": r.rule, "compared_with": "",
               "metres": np.nan, "n_common_hours": 0, "share_identical": np.nan, "r": np.nan, "best_year": np.nan,
               "best_year_hours": 0, "best_year_share_identical": np.nan, "aurn_coordinates_from": "",
               "aurn_name_match": ""}
        if r.source == W.LAQN:
            if r.rule == "laqn":
                continue
            joined = pd.concat([series[(W.LAQN, r.source_site)].rename("a"),
                                series.get((W.LAQN, r.site), pd.Series(dtype="float64")).rename("b")], axis=1,
                               join="inner")
            ev = W.agreement(joined["a"], joined["b"])
            row.update(compared_with=f"LAQN {r.site}", n_common_hours=ev["n"], share_identical=ev["share_identical"],
                       r=ev["r"], metres=float(W.metres_between(meta.loc[r.source_site, "lat"],
                                                                meta.loc[r.source_site, "lon"],
                                                                meta.loc[r.site, "lat"], meta.loc[r.site, "lon"])))
        else:
            row.update(aurn_coordinates_from=aurn.loc[r.source_site, "resolved_by"],
                       aurn_name_match=aurn.loc[r.source_site, "matched"])
            cands = matches[matches["aurn"] == r.source_site]
            if r.rule != "own":
                cands = cands[cands["laqn"].isin(laqn_of.get(r.site, []))]
            cands = cands.sort_values(["share_identical", "n", "laqn"], ascending=[False, False, True], kind="mergesort")
            if len(cands):
                c = cands.iloc[0]
                row.update(compared_with=f"LAQN {c['laqn']}", n_common_hours=int(c["n"]),
                           share_identical=c["share_identical"], r=c["r"], best_year=c["best_year"],
                           best_year_hours=int(c["best_year_n"]), best_year_share_identical=c["best_year_share"])
                if pd.notna(aurn.loc[r.source_site, "lat"]):
                    row["metres"] = float(W.metres_between(aurn.loc[r.source_site, "lat"], aurn.loc[r.source_site, "lon"],
                                                           meta.loc[c["laqn"], "lat"], meta.loc[c["laqn"], "lon"]))
            elif r.rule == "name_alias":
                row["compared_with"] = f"LAQN {W.AURN_ALIASES[r.source_site]} (no common hour)"
        rows.append(row)
    out = pd.DataFrame(rows)
    out["best_year"] = out["best_year"].astype("Int64")
    return out.sort_values(["station", "source", "series"], kind="mergesort").reset_index(drop=True)


def fill_effect(data: dict) -> pd.DataFrame:
    """Per fill rule (none, agreement, all; and unmerged_all, the stations before the merging of this stage with
    every series allowed) and year (and pooled), S1: monitor-years with a valid day and passing, and for the
    monitor-years passing the 90 percent rule the days taken from another series than the primary one and the
    change of the annual mean against the primary series alone (rule none)."""
    none = data["fills"]["none"]["annual"].set_index(["site", "year"])["pm25"]
    rows = []
    for rule in ("none", "agreement", "all", "unmerged_all"):
        yearly = data["fills"][rule]["annual"]
        for period in [str(y) for y in W.YEARS] + [validate_cams.POOLED]:
            y = yearly if period == validate_cams.POOLED else yearly[yearly["year"] == int(period)]
            passing = y[y["passes_90"]].set_index(["site", "year"])
            row = {"fill_rule": rule, "period": period, "monitor_years_with_valid_day": int((y["valid_days"] > 0).sum()),
                   "pass_90": int(y["passes_90"].sum()), "pass_75": int(y["passes_75"].sum()),
                   "stations_pass_90": int(passing.index.get_level_values(0).nunique()),
                   "pass_90_with_other_series_days": int((passing["days_other_series"] > 0).sum()),
                   "other_series_days_in_pass_90": int(passing["days_other_series"].sum()),
                   "mean_change_vs_none": np.nan, "max_abs_change_vs_none": np.nan}
            if rule != "unmerged_all" and len(passing):
                common = passing.index.intersection(none.dropna().index)
                change = passing.loc[common, "pm25"] - none.loc[common]
                row.update(mean_change_vs_none=float(change.mean()), max_abs_change_vs_none=float(change.abs().max()))
            rows.append(row)
    return pd.DataFrame(rows)


def aurn_laqn_scale(data: dict) -> pd.DataFrame:
    """For each AURN and LAQN series of the same station and each year: common hours (all recorded values), the
    mean of each over those hours, the ratio AURN to LAQN, the share of identical values and r."""
    mapping = data["mapping"]
    series = hourly_series(data["hourly"])
    rows = []
    for site, part in mapping.groupby("site", sort=True):
        for a_code in sorted(part.loc[part["source"] == W.AURN, "source_site"]):
            for l_code in sorted(part.loc[part["source"] == W.LAQN, "source_site"]):
                a, b = series.get((W.AURN, a_code)), series.get((W.LAQN, l_code))
                if a is None or b is None:
                    continue
                joined = pd.concat([a.rename("a"), b.rename("b")], axis=1, join="inner")
                for year, p in joined.groupby(joined.index.year):
                    ev = W.agreement(p["a"], p["b"])
                    rows.append({"station": site, "aurn": a_code, "laqn": l_code, "year": int(year), "n": ev["n"],
                                 "mean_aurn": ev["mean_a"], "mean_laqn": ev["mean_b"],
                                 "ratio_aurn_to_laqn": ev["mean_a"] / ev["mean_b"] if ev["mean_b"] else np.nan,
                                 "share_identical": ev["share_identical"], "r": ev["r"]})
    out = pd.DataFrame(rows, columns=["station", "aurn", "laqn", "year", "n", "mean_aurn", "mean_laqn",
                                      "ratio_aurn_to_laqn", "share_identical", "r"])
    # same_instrument: false only for an LAQN series that another LAQN series of the station beats in the share of
    # identical values with the AURN series in that year and that itself has less than MIN_SHARE_IDENTICAL
    best = out.sort_values(["station", "aurn", "year", "share_identical", "laqn"],
                           ascending=[True, True, True, False, True], kind="mergesort")
    beaten = best.duplicated(["station", "aurn", "year"]).reindex(out.index)
    out["same_instrument"] = ~(beaten & (out["share_identical"] < W.MIN_SHARE_IDENTICAL))
    return out


def double_counts(data: dict) -> dict:
    """S1, every series allowed to fill: the monitor-years passing the 90 percent rule before the station merging
    of this stage, how many of them fall on a station-year already counted (double counts), and the station-years
    that pass only after the merge (gained) or no longer pass (lost)."""
    old, new = data["fills"]["unmerged_all"]["annual"], data["fills"]["all"]["annual"]
    to_station = data["unmerged"].merge(data["mapping"], on=["source", "source_site"], suffixes=("_old", ""))
    to_station = to_station.drop_duplicates("site_old").set_index("site_old")["site"]
    before = old[old["passes_90"]].assign(station=lambda f: f["site"].map(to_station))
    pairs = before.groupby(["station", "year"])["site"].agg(list)
    doubles = {f"{st} {y}": sorted(v) for (st, y), v in pairs.items() if len(v) > 1}
    after = set(map(tuple, new.loc[new["passes_90"], ["site", "year"]].to_numpy().tolist()))
    distinct = set(pairs.index)
    return {"before": len(before), "double_counted": int(len(before) - len(distinct)),
            "double_counted_station_years": doubles,
            "gained": sorted(f"{st} {y}" for st, y in after - distinct),
            "lost": sorted(f"{st} {y}" for st, y in distinct - after), "after": len(after)}


# ---------- run ----------

def run(root: Path, out_dir: Path, doc_path: Path) -> dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    data = W.load_monitors_v2(root)
    sites = data["sites"]

    counts = hourly_counts(data)
    write_csv(counts, "monitors_v2_hourly_counts.csv", out_dir)
    default = data["scenarios"][W.DEFAULT_SCENARIO]
    write_csv_gz(default["daily"], "monitors_v2_daily.csv.gz", out_dir)
    annual_all = pd.concat([data["scenarios"][s]["annual"].assign(scenario=s) for s in W.SCENARIOS], ignore_index=True)
    annual_all = annual_all.merge(sites[["site", "name", "site_type", "sources", "lat", "lon", "coordinates_from"]],
                                  on="site")
    write_csv(annual_all[["scenario", "site", "name", "site_type", "sources", "lat", "lon", "coordinates_from", "year",
                          "days_in_year", "valid_days", "days_AURN", "days_LAQN", "days_OpenAQ", "source_mix",
                          "primary", "primary_by", "days_other_series", "completeness", "pm25", "passes_90", "passes_75"]].sort_values(
        ["scenario", "site", "year"], kind="mergesort"), "monitors_v2_annual.csv", out_dir)
    agree, best = source_agreement(data)
    write_csv(agree, "source_agreement.csv", out_dir)
    effect = screening_effect(data)
    write_csv(effect, "screening_effect.csv", out_dir)
    merges = station_merges(data)
    write_csv(merges, "station_merges.csv", out_dir)
    fills = fill_effect(data)
    write_csv(fills, "fill_effect.csv", out_dir)
    scale = aurn_laqn_scale(data)
    write_csv(scale, "aurn_laqn_scale.csv", out_dir)

    cams = exposure_cams.load_cams(root)
    lats, lons = cams["lats"], cams["lons"]
    cams_annual = exposure_cams.annual_means(cams["daily"])
    val_annual, annual_pairs = VV.annual_validation(default["annual"], sites, cams_annual, lats, lons)
    val_daily, daily_pairs = VV.daily_validation(default["daily"], sites, cams["daily"], lats, lons)
    s2a = data["stage2a"]
    s2a_annual, _ = validate_cams.annual_validation(s2a["annual"], s2a["monitors"], cams_annual, lats, lons)
    s2a_daily, _ = validate_cams.daily_validation(s2a["valid_days"], s2a["monitors"], cams["daily"], lats, lons)
    write_csv(pd.concat([val_annual.assign(monitor_set="v2"), s2a_annual.assign(monitor_set="stage2a_openaq")])[
        ["monitor_set", "completeness_rule", "period", "site_type", "method"] + STATS], "validation_cams_v2_annual.csv",
        out_dir)
    write_csv(pd.concat([val_daily.assign(monitor_set="v2"), s2a_daily.assign(monitor_set="stage2a_openaq")])[
        ["monitor_set", "period", "month", "site_type", "method"] + STATS], "validation_cams_v2_daily.csv", out_dir)
    compared = VV.comparison(val_annual, val_daily, s2a_annual, s2a_daily)

    checks = build_checks(root, data, counts, agree, best, effect, annual_pairs, daily_pairs, lats, lons, compared,
                          merges, fills, scale)
    with open(out_dir / "checks.json", "w") as handle:
        json.dump(checks, handle, indent=2, sort_keys=True)
        handle.write("\n")
    doc_path.write_text(render_doc(checks, effect, agree, val_annual, val_daily, compared, merges, fills, scale))
    return checks


def by_type_year(frame: pd.DataFrame, mask: pd.Series) -> dict:
    part = frame[mask]
    return {str(y): {k: int(v) for k, v in sorted(p["site_type"].value_counts().items())}
            for y, p in part.groupby("year")}


def build_checks(root, data, counts, agree, best, effect, annual_pairs, daily_pairs, lats, lons, compared, merges,
                 fills, scale) -> dict:
    hourly, sites, mapping, aurn = data["hourly"], data["sites"], data["mapping"], data["aurn"]
    lf, af = data["laqn_files"], data["aurn_files"]
    laqn_values = hourly.loc[hourly["source"] == W.LAQN, "value"]
    aurn_values = hourly[hourly["source"] == W.AURN]
    # LAQN hours outside the PM25 measurement period of the site species list
    species = data["laqn_species"].set_index("site_code")
    laqn_h = hourly[hourly["source"] == W.LAQN]
    start = laqn_h["source_site"].map(species["pm25_start"])
    finish = laqn_h["source_site"].map(species["pm25_finish"])
    outside = (laqn_h["start"] < start) | (finish.notna() & (laqn_h["start"] >= finish))
    meta = data["laqn_meta"].set_index("site_code")
    laqn_listed = sorted(lf["site_code"].unique())
    colocated = []
    for i, a in enumerate(laqn_listed):
        for b in laqn_listed[i + 1:]:
            d = float(W.metres_between(meta.loc[a, "lat"], meta.loc[a, "lon"], meta.loc[b, "lat"], meta.loc[b, "lon"]))
            if d <= W.MATCH_METRES:
                colocated.append({"sites": f"{a}/{b}", "metres": round(d, 1)})
    scen = {}
    for scenario in W.SCENARIOS:
        yearly = data["scenarios"][scenario]["annual"].merge(sites[["site", "site_type"]], on="site")
        scen[scenario] = {
            "per_year": {str(y): {"with_any_valid_day": int((p["valid_days"] > 0).sum()),
                                  "pass_90": int(p["passes_90"].sum()), "pass_75": int(p["passes_75"].sum())}
                         for y, p in yearly.groupby("year")},
            "total": {"with_any_valid_day": int((yearly["valid_days"] > 0).sum()),
                      "pass_90": int(yearly["passes_90"].sum()), "pass_75": int(yearly["passes_75"].sum())},
            "pass_90_by_type_year": by_type_year(yearly, yearly["passes_90"]),
            "pass_75_by_type_year": by_type_year(yearly, yearly["passes_75"]),
            "pass_90_by_type": {k: int(v) for k, v in sorted(yearly.loc[yearly["passes_90"], "site_type"]
                                                              .value_counts().items())},
            "pass_75_by_type": {k: int(v) for k, v in sorted(yearly.loc[yearly["passes_75"], "site_type"]
                                                              .value_counts().items())},
            "pass_90_by_source_mix": {k: int(v) for k, v in sorted(yearly.loc[yearly["passes_90"], "source_mix"]
                                                                    .value_counts().items())},
            "pass_90_sites": int(yearly.loc[yearly["passes_90"], "site"].nunique()),
            "pass_90_without_coordinates": int(yearly["passes_90"].sum() - yearly.loc[yearly["passes_90"], "site"].isin(
                sites.loc[sites["lat"].notna(), "site"]).sum()),
        }
    s1 = data["scenarios"][W.DEFAULT_SCENARIO]["annual"].merge(sites[["site", "site_type"]], on="site")
    hourly_rows = agree[agree["level"] == "hourly"]
    at_best = hourly_rows[hourly_rows["best_shift"]]
    daily_rows = agree[agree["level"] == "daily"]
    grid = VV.inside_grid(sites, lats, lons)
    return {
        "inputs": {"data_dir": str(root)},
        "laqn": {
            "files": len(lf), "site_series": int(lf["site_code"].nunique()),
            "years": sorted(int(y) for y in lf["year"].unique()),
            "records": int(lf["records"].sum()), "values_recorded": int(lf["with_value"].sum()),
            "files_without_value": int((lf["with_value"] == 0).sum()),
            "record_counts_per_file": sorted(int(v) for v in lf["records"].unique()),
            "sites_with_any_value": len(data["laqn_codes_with_data"]),
            "min": float(laqn_values.min()), "max": float(laqn_values.max()),
            "negative": int((laqn_values < 0).sum()), "zero": int((laqn_values == 0).sum()),
            "above_500": int((laqn_values > W.UPPER_LIMIT).sum()),
            "values_outside_species_measurement_period": int(outside.sum()),
            "sites_without_species_entry": sorted(set(laqn_listed) - set(species.index)),
            "colocated_series_within_limit": colocated,
        },
        "aurn": {
            "files": len(af), "sites": int(af["site_code"].nunique()),
            "files_with_pm25_column": int(af["has_pm25"].sum()),
            "files_with_pm25_value": int((af["with_value"] > 0).sum()),
            "sites_with_pm25": sorted(aurn.loc[aurn["has_pm25"], "site_code"]),
            "sites_without_pm25": sorted(aurn.loc[~aurn["has_pm25"], "site_code"]),
            "records_in_pm25_files": int(af["records"].sum()), "values_recorded": len(aurn_values),
            "status_counts": {k: int(v) for k, v in sorted(aurn_values["status"].value_counts().items())},
            "min": float(aurn_values["value"].min()), "max": float(aurn_values["value"].max()),
            "negative": int((aurn_values["value"] < 0).sum()), "zero": int((aurn_values["value"] == 0).sum()),
            "above_500": int((aurn_values["value"] > W.UPPER_LIMIT).sum()),
            "coordinates": {r.site_code: {"resolved_by": r.resolved_by, "matched": r.matched, "has_pm25": bool(r.has_pm25)}
                            for r in aurn.itertuples(index=False)},
            "unresolved_with_pm25": sorted(mapping.loc[(mapping["source"] == W.AURN) & mapping["site"].isin(
                sites.loc[sites["lat"].isna(), "site"]), "source_site"]),
            "station_by_series": {r.source_site: {"station": r.site, "rule": r.rule}
                                  for r in mapping[mapping["source"] == W.AURN].itertuples(index=False)},
        },
        "laqn_names": {c: meta.loc[c, "site_name"].strip() for c in laqn_listed},
        "openaq": {"locations": len(data["openaq"]), "valid_location_days": len(data["stage2a"]["valid_days"]),
                   "stage2a_pass_90": int(data["stage2a"]["annual"]["passes_90"].sum()),
                   "stage2a_with_any_valid_day": int((data["stage2a"]["annual"]["valid_days"] > 0).sum())},
        "time_convention": {
            "adopted": "UTC start of hour: LAQN time as stated (hour beginning), AURN time minus 1 hour (hour ending); "
                       "UTC day = hours starting 00:00 to 23:00; OpenAQ days keep the local date",
            "best_shift_by_pair": best,
            "at_best_shift": {f"{r.site_b}/{r.site_a}": {"n": int(r.n), "share_identical": round(r.share_identical, 4),
                                                        "mad": round(r.mad, 4), "r": round(r.r, 6)}
                              for r in at_best.itertuples(index=False)},
            "shift_tables": {f"{b}/{a}": {str(int(r.shift_hours)): {"n": int(r.n),
                                                                    "share_identical": round(r.share_identical, 4),
                                                                    "mad": round(r.mad, 4)}
                                          for r in p.itertuples(index=False)}
                             for (b, a), p in hourly_rows.groupby(["site_b", "site_a"])},
        },
        "sites": {
            "merged": len(sites), "with_coordinates": int(sites["lat"].notna().sum()),
            "inside_cams_grid": int(grid.sum()),
            "by_sources": {k: int(v) for k, v in sorted(sites["sources"].value_counts().items())},
            "by_type": {k: int(v) for k, v in sorted(sites["site_type"].value_counts().items())},
            "series_per_source": {s: int((mapping["source"] == s).sum()) for s in W.SOURCES},
            "with_valid_day_by_type_year_S1": by_type_year(s1, s1["valid_days"] > 0),
        },
        "scenarios": scen,
        "stations_merged": {
            "aurn_joined_by_rule": {k: int(v) for k, v in sorted(mapping.loc[mapping["source"] == W.AURN, "rule"]
                                                                 .value_counts().items())},
            "stations_with_aurn_and_laqn": sorted(set(mapping.loc[mapping["source"] == W.AURN, "site"])
                                                  & set(mapping.loc[mapping["source"] == W.LAQN, "site"])),
            "coincident_laqn": {r.source_site: r.site for r in mapping[mapping["rule"] == "coincident_laqn"]
                                .itertuples(index=False)},
        },
        "double_counts": double_counts(data),
        "primary_by_most_days_S1": int((data["scenarios"][W.DEFAULT_SCENARIO]["annual"]["primary_by"] == "most_days")
                                       .sum()),
        "fill_rules_pooled": {r["fill_rule"]: {k: (None if isinstance(v, float) and np.isnan(v) else v)
                                               for k, v in r.items() if k not in ("fill_rule", "period")}
                              for r in fills[fills["period"] == validate_cams.POOLED].to_dict("records")},
        "aurn_to_laqn_ratio": {f"{r.aurn}/{r.laqn} {r.year}": round(r.ratio_aurn_to_laqn, 4)
                               for r in scale[scale["n"] >= W.MIN_COMMON_HOURS].itertuples(index=False)},
        "screening_removed_hours": {
            s: {r: int(effect.loc[(effect["scenario"] == s) & (effect["period"] == validate_cams.POOLED)
                                  & (effect["source"] == "composite"), f"removed_{r}"].iloc[0]) for r in REMOVAL}
            for s in W.SCENARIOS},
        "agreement_daily": {f"{r.source_a} {r.site_a} / {r.source_b} {r.site_b}": {
            "n": int(r.n), "mad": round(r.mad, 4), "share_identical": round(r.share_identical, 4),
            "r": None if pd.isna(r.r) else round(r.r, 6)} for r in daily_rows.itertuples(index=False)},
        "pairs": {"annual_90": int(annual_pairs["passes_90"].sum()), "annual_75": int(annual_pairs["passes_75"].sum()),
                  "daily": len(daily_pairs), "daily_sites": int(daily_pairs["site"].nunique())},
        "comparison_with_stage2a": [{k: (None if isinstance(v, float) and np.isnan(v) else v) for k, v in r.items()}
                                    for r in compared.to_dict("records")],
    }


# ---------- report ----------

def pct(part: float, whole: float) -> str:
    return f"{100 * part / whole:.1f}" if whole else "missing"


def render_doc(checks: dict, effect: pd.DataFrame, agree: pd.DataFrame, val_annual: pd.DataFrame,
               val_daily: pd.DataFrame, compared: pd.DataFrame, merges: pd.DataFrame, fills: pd.DataFrame,
               scale: pd.DataFrame) -> str:
    L, A, S, T = checks["laqn"], checks["aurn"], checks["sites"], checks["time_convention"]
    sc = checks["scenarios"]
    s1 = sc[W.DEFAULT_SCENARIO]
    POOLED, ALL = validate_cams.POOLED, validate_cams.ALL
    a90 = VV.pooled_row(val_annual, completeness_rule="90%")
    a90b = VV.pooled_row(val_annual, method="bilinear", completeness_rule="90%")
    dall = VV.pooled_row(val_daily, month=ALL)
    dallb = VV.pooled_row(val_daily, method="bilinear", month=ALL)
    atype = val_annual[(val_annual["completeness_rule"] == "90%") & (val_annual["period"] == POOLED)
                       & (val_annual["site_type"] != ALL) & (val_annual["method"] == "nearest")]
    dtype = val_daily[(val_daily["period"] == POOLED) & (val_daily["month"] == ALL) & (val_daily["site_type"] != ALL)
                      & (val_daily["method"] == "nearest")]
    cmp_ann = compared[(compared["level"] == "annual") & (compared["completeness_rule"] == "90%")
                       & (compared["site_type"] == ALL)].set_index("monitor_set")
    cmp_day = compared[(compared["level"] == "daily") & (compared["site_type"] == ALL)].set_index("monitor_set")
    pooled_effect = effect[(effect["period"] == POOLED) & (effect["source"] == "composite")].set_index("scenario")
    hp = T["at_best_shift"]
    shifts = sorted({v for v in T["best_shift_by_pair"].values() if v is not None})
    no_overlap = sorted(k for k, v in T["best_shift_by_pair"].items() if v is None)
    unresolved = A["unresolved_with_pm25"]
    mix = s1["pass_90_by_source_mix"]
    removed = checks["screening_removed_hours"]
    F = fills[fills["period"] == POOLED].set_index("fill_rule")
    both = checks["stations_merged"]["stations_with_aurn_and_laqn"]
    big = scale[scale["n"] >= W.MIN_COMMON_HOURS]
    same = big[big["same_instrument"]]
    other = big[~big["same_instrument"]]

    def span(frame):
        return (f"{frame['ratio_aurn_to_laqn'].min():.3f} to {frame['ratio_aurn_to_laqn'].max():.3f}" if len(frame)
                else "missing")
    ratio_range, same_range = span(big), span(same)
    other_rows = "; ".join(f"{r.aurn} against {r.laqn} in {r.year}: {r.ratio_aurn_to_laqn:.3f}, "
                           f"{100 * r.share_identical:.1f} percent identical, r {r.r:.2f}"
                           for r in other.itertuples(index=False))
    DC = checks["double_counts"]
    meta_names = checks["laqn_names"]
    coincident = merges[merges["rule"] == "coincident_laqn"]
    instruments = "; ".join(
        f"{r.series} ({meta_names.get(r.series, '')}) and {r.station} ({meta_names.get(r.station, '')}), "
        f"{r.metres:.1f} m apart, {100 * r.share_identical:.1f} percent identical and r {f2(r.r)} over "
        f"{int(r.n_common_hours):,} common hours" for r in coincident.itertuples(index=False))
    within = ", ".join(f"{r.station} and {r.series} at {r.metres:.1f} m" for r in coincident.itertuples(index=False))
    identical = same[same["share_identical"] >= W.MIN_SHARE_IDENTICAL]
    by_name = merges[(merges["source"] == W.AURN) & (merges["aurn_coordinates_from"] == "openaq_name")
                     & (merges["rule"] == "own")]

    def stat_sentence(row, label):
        return (f"{label}: bias {f2(row['bias'])}, RMSE {f2(row['rmse'])}, r {f2(row['r'])} "
                f"({int(row['n']):,} pairs, {int(row['n_monitors'])} sites)")

    lines = [
        "# Study stage 2b-1: London PM2.5 monitors from LAQN, AURN and OpenAQ, and CAMS validated against them",
        "",
        "This file is written by `make study-monitors-v2` (`python -m src.study.monitors_v2_inputs` in the study",
        "container, no network). Do not edit it by hand; change the code and run the stage again. The tidy outputs",
        "are under `data/processed/study/exposure_inputs_v2/` (ignored by git): `monitors_v2_hourly_counts.csv`,",
        "`monitors_v2_daily.csv.gz`, `monitors_v2_annual.csv`, `source_agreement.csv`, `screening_effect.csv`,",
        "`station_merges.csv`, `fill_effect.csv`, `aurn_laqn_scale.csv`, `validation_cams_v2_annual.csv`,",
        "`validation_cams_v2_daily.csv` and `checks.json`. Concentrations are PM2.5 in micrograms per cubic metre.",
        "Unless stated otherwise, numbers use the default screening S1 and the default fill rule (agreement).",
        "",
        "## Headline results",
        "",
        (f"- Stations: {S['merged']}. {len(both)} stations hold both an AURN and an LAQN series ({', '.join(both)}); "
         "the AURN series joined them by "
         + ", ".join(f"{k.replace('_50m', ' 50 m').replace('_', ' ')}: {v}" for k, v in checks["stations_merged"]["aurn_joined_by_rule"].items()
                     if k != "own")
         + f", and LAQN series within {W.COINCIDENT_METRES:g} m were joined ({within})."),
        (f"- Double counts removed (S1, every series allowed to fill): before the station merging of this stage "
         f"{DC['before']} monitor-years pass the 90 percent rule at {int(F.loc['unmerged_all', 'stations_pass_90'])} "
         f"stations. {DC['double_counted']} of them repeat a station-year already counted ("
         + "; ".join(f"{k}: {', '.join(v)}" for k, v in DC["double_counted_station_years"].items())
         + f"), {len(DC['gained'])} station-years pass only because the merged series combine ("
         + ", ".join(DC["gained"]) + ")"
         + (f" and {len(DC['lost'])} no longer pass ({', '.join(DC['lost'])})" if DC["lost"] else "")
         + f": {DC['before']} - {DC['double_counted']} + {len(DC['gained'])}"
         + (f" - {len(DC['lost'])}" if DC["lost"] else "")
         + f" = {DC['after']} monitor-years at {int(F.loc['all', 'stations_pass_90'])} stations."),
        (f"- Monitor-years passing the 90 percent annual rule: {s1['total']['pass_90']} under S1 at "
         f"{s1['pass_90_sites']} stations, {s1['pass_90_without_coordinates']} of them at stations without "
         f"coordinates ({sc['S0']['total']['pass_90']} under S0, {sc['S2']['total']['pass_90']} under "
         f"S2; {s1['total']['pass_75']} under S1 with the relaxed 75 percent rule), out of "
         f"{s1['total']['with_any_valid_day']} site-years with any valid day. Stage 2a, with the OpenAQ daily values "
         f"only, had {checks['openaq']['stage2a_pass_90']} of {checks['openaq']['stage2a_with_any_valid_day']}. By source of the valid days, the S1 passing monitor-years are "
         + ", ".join(f"{k}: {v}" for k, v in mix.items()) + "."),
        ("- CAMS against the passing monitor-years (S1, 90 percent rule, pooled 2019 to 2025, nearest cell): "
         + stat_sentence(a90, "all sites") + "; bilinear: bias " + f"{f2(a90b['bias'])}, RMSE {f2(a90b['rmse'])}. By "
         "site type: " + "; ".join(f"{r['site_type']} bias {f2(r['bias'])}, RMSE {f2(r['rmse'])} ({int(r['n'])} "
                                   "monitor-years)" for _, r in atype.iterrows()) + "."),
        ("- Daily values (S1, every valid site-day of sites with coordinates, nearest cell): "
         + stat_sentence(dall, "all sites") + f"; bilinear: bias {f2(dallb['bias'])}, RMSE {f2(dallb['rmse'])}. By site "
         "type: " + "; ".join(f"{r['site_type']} bias {f2(r['bias'])}, RMSE {f2(r['rmse'])} ({int(r['n_monitors'])} "
                              "sites)" for _, r in dtype.iterrows()) + "."),
        (f"- Against stage 2a (OpenAQ only, nearest cell, pooled): the annual 90 percent comparison grows from "
         f"{int(cmp_ann.loc['stage2a_openaq', 'n'])} to {int(cmp_ann.loc['v2', 'n'])} monitor-years; the bias moves "
         f"from {f2(cmp_ann.loc['stage2a_openaq', 'bias'])} to {f2(cmp_ann.loc['v2', 'bias'])} and the RMSE from "
         f"{f2(cmp_ann.loc['stage2a_openaq', 'rmse'])} to {f2(cmp_ann.loc['v2', 'rmse'])}. The daily comparison grows "
         f"from {int(cmp_day.loc['stage2a_openaq', 'n']):,} to {int(cmp_day.loc['v2', 'n']):,} site-days; bias "
         f"{f2(cmp_day.loc['stage2a_openaq', 'bias'])} to {f2(cmp_day.loc['v2', 'bias'])}, RMSE "
         f"{f2(cmp_day.loc['stage2a_openaq', 'rmse'])} to {f2(cmp_day.loc['v2', 'rmse'])}."),
        (f"- Filling days from another series of the station (S1): {int(F.loc['none', 'pass_90'])} monitor-years "
         f"pass with the primary series alone, {int(F.loc['agreement', 'pass_90'])} under the agreement rule (mean "
         f"absolute daily difference below {W.FILL_MAX_MAD:g} over at least {W.FILL_MIN_COMMON_DAYS} common valid days) and "
         f"{int(F.loc['all', 'pass_90'])} when every series may fill. Over the passing monitor-years, days from "
         f"other series change the annual mean by {f2(F.loc['agreement', 'mean_change_vs_none'])} on average (at most "
         f"{f2(F.loc['agreement', 'max_abs_change_vs_none'])}) under the agreement rule and by "
         f"{f2(F.loc['all', 'mean_change_vs_none'])} (at most {f2(F.loc['all', 'max_abs_change_vs_none'])}) when every "
         "series may fill."),
        (f"- Raw LAQN against ratified AURN at the same station (ratio of the AURN to the LAQN mean over common hours, "
         f"per year with at least {W.MIN_COMMON_HOURS:,} common hours, `aurn_laqn_scale.csv`): {ratio_range} over all "
         f"{len(big)} pair-years. At the same instrument the ratio is {same_range} over {len(same)} pair-years, read as raw LAQN against "
         "ratified AURN. That label is an inference: it marks every pair-year where no other LAQN series of the "
         "station shares more identical values with the AURN series, including pair-years with few identical values "
         f"(lowest {100 * same['share_identical'].min():.1f} percent). {len(identical)} of the {len(same)} have at least "
         f"{100 * W.MIN_SHARE_IDENTICAL:.0f} percent identical values, with a ratio of {span(identical)}. The "
         f"other {len(other)} pair-years compare different instruments at one station, where the AURN series repeats "
         f"another LAQN series of the station and shares less than {W.MIN_SHARE_IDENTICAL:g} identical values with "
         f"this one ({other_rows})."),
        (f"- Screening: S1 removes {removed['S1']['below_0']:,} hourly values below 0 and {removed['S1']['above_500']} "
         f"above 500 (of {int(pooled_effect.loc['S1', 'hours_with_value']):,}); S2 also removes "
         f"{removed['S2']['aurn_provisional']} provisional AURN values ({removed['S2']['aurn_as_supplied']} are flagged "
         f"P* as supplied). For the monitor-years that pass under S0 and under the scenario, the annual mean changes "
         f"by {f2(pooled_effect.loc['S1', 'mean_change_vs_S0'])} on average under S1 (at most "
         f"{f2(pooled_effect.loc['S1', 'max_abs_change_vs_S0'])}) and by "
         f"{f2(pooled_effect.loc['S2', 'mean_change_vs_S0'])} under S2 (at most "
         f"{f2(pooled_effect.loc['S2', 'max_abs_change_vs_S0'])})."),
        (f"- Time convention: {len(T['best_shift_by_pair'])} AURN and LAQN series pairs share a station; "
         + (f"{', '.join(no_overlap)} share no hour. " if no_overlap else "")
         + f"At the {len(hp)} with common hours, with the LAQN time read as the start of the hour and the AURN time as "
         "the end of the hour, the best shift is " + ", ".join(f"{s:+d} hours" if s else "0 hours" for s in shifts)
         + ", that is, the LAQN time is the AURN time minus one hour (" + "; ".join(f"{k}: {v['share_identical'] * 100:.1f} percent identical, MAD {v['mad']:.3f}, r "
                             f"{v['r']:.4f} over {v['n']:,} hours" for k, v in hp.items()) + ")."),
        (f"- AURN series without coordinates after joining (kept in the time-series counts, left out of the CAMS "
         f"comparison): {', '.join(unresolved) if unresolved else 'none'}."),
        "",
        "## Inputs",
        "",
        (f"LAQN: {L['files']} files for {L['site_series']} site series and the years "
         f"{L['years'][0]} to {L['years'][-1]}; each file holds "
         + " or ".join(f"{n:,}" for n in L["record_counts_per_file"]) + " hourly records, and "
         f"{L['files_without_value']} files hold no value at all. {L['values_recorded']:,} of {L['records']:,} records "
         f"hold a value (minimum {L['min']}, maximum {L['max']}; {L['negative']:,} negative, {L['zero']:,} exactly 0, "
         f"{L['above_500']} above 500). {L['sites_with_any_value']} series hold at least one value. Values outside "
         f"the PM25 measurement period of the LAQN site species list: {L['values_outside_species_measurement_period']:,}."),
        "",
        (f"AURN: {A['files']} files for {A['sites']} sites; {A['files_with_pm25_column']} files have the column "
         f"\"{W.AURN_PM25}\" ({A['files_with_pm25_value']} with at least one value). Sites without any PM2.5 file: "
         f"{', '.join(A['sites_without_pm25'])}. {A['values_recorded']:,} hourly values (minimum {A['min']}, maximum "
         f"{A['max']}; {A['negative']:,} negative, {A['zero']:,} exactly 0); status "
         + ", ".join(f"{k}: {v:,}" for k, v in A["status_counts"].items()) + "."),
        "",
        (f"OpenAQ: the {checks['openaq']['locations']} locations and {checks['openaq']['valid_location_days']:,} valid "
         "location-days of stage 2a (project station rule, 75 percent hourly coverage, no flag)."),
        "",
        "## Stations",
        "",
        ("AURN coordinates, first from the LAQN site list by code, otherwise from the OpenAQ locations whose name "
         "matches; then the station each AURN series joins (a joined series takes the coordinates and type of the "
         "LAQN station):"),
        "",
    ]
    station_of = A["station_by_series"]
    lines += md_table(["AURN site", "PM2.5 data", "Coordinates from", "Name match", "Station", "Joined by"],
                      [[k, "yes" if v["has_pm25"] else "no", v["resolved_by"], v["matched"] or "none",
                        station_of.get(k, {}).get("station", ""), station_of.get(k, {}).get("rule", "")]
                       for k, v in A["coordinates"].items()])
    lines += ["", ("Evidence for each joined series (shift 0, all recorded values; identical means an absolute "
                   f"difference of at most {W.IDENTICAL_TOLERANCE}; joins by identical values need a share of at least "
                   f"{W.MIN_SHARE_IDENTICAL} over at least {W.MIN_COMMON_HOURS:,} common hours, over all hours or in "
                   "one calendar year; for an AURN station of its own the best LAQN series anywhere is shown):"), ""]
    lines += md_table(["Station", "Series", "Joined by", "Compared with", "Metres", "Common hours", "Identical (percent)",
                       "r", "Best year", "Hours in best year", "Identical in best year (percent)"],
                      [[r["station"], f"{r['source']} {r['series']}", r["rule"], r["compared_with"] or "none",
                        "" if pd.isna(r["metres"]) else f"{r['metres']:.1f}", f"{int(r['n_common_hours']):,}",
                        "" if pd.isna(r["share_identical"]) else pct(r["share_identical"], 1), f2(r["r"]),
                        "" if pd.isna(r["best_year"]) else str(r["best_year"]), f"{int(r['best_year_hours']):,}",
                        "" if pd.isna(r["best_year_share_identical"]) else pct(r["best_year_share_identical"], 1)]
                       for _, r in merges.iterrows()])
    lines += [
        "",
        (f"Stations: {S['merged']} ({S['with_coordinates']} with coordinates, {S['inside_cams_grid']} inside the "
         "CAMS grid). Sources per station: " + ", ".join(f"{k}: {v}" for k, v in S["by_sources"].items())
         + ". Site types: " + ", ".join(f"{k}: {v}" for k, v in S["by_type"].items()) + "."),
        "",
        "Stations with at least one valid day (S1), by year and site type:",
        "",
    ]
    types = sorted({t for v in S["with_valid_day_by_type_year_S1"].values() for t in v})
    lines += md_table(["Year"] + types, [[y] + [str(v.get(t, 0)) for t in types]
                                         for y, v in sorted(S["with_valid_day_by_type_year_S1"].items())])
    lines += ["", "## Monitor-years passing", "",
              "A day is valid with at least 18 of 24 hourly values after screening; a monitor-year passes when at least",
              "90 percent (relaxed: 75 percent) of its calendar days are valid.", ""]
    rows = []
    for year in sorted(s1["per_year"]):
        rows.append([year, str(s1["per_year"][year]["with_any_valid_day"])]
                    + [str(sc[s]["per_year"][year]["pass_90"]) for s in W.SCENARIOS]
                    + [str(sc[s]["per_year"][year]["pass_75"]) for s in W.SCENARIOS])
    rows.append(["All", str(s1["total"]["with_any_valid_day"])] + [str(sc[s]["total"]["pass_90"]) for s in W.SCENARIOS]
                + [str(sc[s]["total"]["pass_75"]) for s in W.SCENARIOS])
    lines += md_table(["Year", "Site-years with a valid day (S1)", "Pass 90% S0", "Pass 90% S1", "Pass 90% S2",
                       "Pass 75% S0", "Pass 75% S1", "Pass 75% S2"], rows)
    lines += ["", "Passing monitor-years (S1) by site type:", ""]
    types = sorted(set(s1["pass_75_by_type"]) | set(s1["pass_90_by_type"]))
    rows = [[y] + [str(s1["pass_90_by_type_year"].get(y, {}).get(t, 0)) for t in types] for y in sorted(s1["per_year"])]
    rows.append(["All (90%)"] + [str(s1["pass_90_by_type"].get(t, 0)) for t in types])
    rows.append(["All (75%)"] + [str(s1["pass_75_by_type"].get(t, 0)) for t in types])
    lines += md_table(["Year"] + types, rows)
    lines += ["", "## Filling days from other series", "",
              ("The primary series of a station-year is its series with the most valid days. Another series of the "
               "station contributes days only under the fill rule: none (never), agreement (default: mean absolute "
               f"daily difference to the primary series below {W.FILL_MAX_MAD:g} over at least {W.FILL_MIN_COMMON_DAYS} "
               "common valid days in that year) or all (always). unmerged_all is the station set before the merging "
               "of this stage with every series allowed. The change is the annual mean minus the mean of the primary "
               "series alone, over the monitor-years that pass the 90 percent rule. S1, pooled 2019 to 2025 (per year "
               "in `fill_effect.csv`):"), ""]
    lines += md_table(["Fill rule", "Site-years with a valid day", "Pass 90%", "Pass 75%", "Stations passing 90%",
                       "Passing with days from other series", "Days from other series", "Mean change", "Max change"],
                      [[k, str(int(r["monitor_years_with_valid_day"])), str(int(r["pass_90"])), str(int(r["pass_75"])),
                        str(int(r["stations_pass_90"])), str(int(r["pass_90_with_other_series_days"])),
                        f"{int(r['other_series_days_in_pass_90']):,}", f2(r["mean_change_vs_none"]),
                        f2(r["max_abs_change_vs_none"])] for k, r in F.iterrows()])
    lines += ["", "## Screening effect", "",
              "Hourly values removed and kept, valid days and monitor-years, pooled over 2019 to 2025 (per year in",
              "`screening_effect.csv`). The change of the annual mean is taken over the monitor-years that pass the 90",
              "percent rule under both S0 and the scenario.", ""]
    eff = effect[effect["period"] == POOLED]
    lines += md_table(["Scenario", "Source", "Hours with a value", "Removed below 0", "Removed above 500",
                       "Removed AURN P*", "Removed AURN P", "Hours kept", "Valid days", "Pass 90%", "Mean annual",
                       "Mean change vs S0", "Max change vs S0"],
                      [[r["scenario"], r["source"], f"{r['hours_with_value']:,}", f"{r['removed_below_0']:,}",
                        f"{r['removed_above_500']:,}", f"{r['removed_aurn_as_supplied']:,}",
                        f"{r['removed_aurn_provisional']:,}", f"{r['hours_kept']:,}", f"{r['valid_days']:,}",
                        "" if pd.isna(r["pass_90"]) else str(r["pass_90"]),
                        "" if pd.isna(r["mean_pm25_pass_90"]) else f2(r["mean_pm25_pass_90"]),
                        "" if pd.isna(r["mean_change_vs_S0"]) else f2(r["mean_change_vs_S0"]),
                        "" if pd.isna(r["max_abs_change_vs_S0"]) else f2(r["max_abs_change_vs_S0"])]
                       for _, r in eff.iterrows()])
    lines += ["", "## Time convention", "",
              ("AURN files state \"All Data GMT hour ending\", so an AURN time is the end of the hour. The LAQN files "
               "give @MeasurementDateGMT without a convention. At each site with both series the LAQN series was "
               "moved by -3 to +3 hours against the AURN series (both converted to the UTC start of the hour as "
               "adopted below), and the share of identical values (absolute difference at most "
               f"{W.IDENTICAL_TOLERANCE}, half the 0.1 step of the LAQN values) was counted:"), ""]
    hourly = agree[agree["level"] == "hourly"]
    for (b, a), part in hourly.groupby(["site_b", "site_a"], sort=True):
        if part["n"].max() == 0:
            lines += [f"AURN {b} against LAQN {a}: no common hour.", ""]
            continue
        lines += [f"AURN {b} against LAQN {a}:", ""]
        lines += md_table(["Shift of LAQN (hours)", "Hours", "Identical (percent)", "MAD", "r"],
                          [[f"{int(r['shift_hours']):+d}", f"{int(r['n']):,}", pct(r["share_identical"], 1),
                            f"{r['mad']:.3f}", f2(r["r"])] for _, r in part.iterrows()])
        lines += [""]
    lines += [
        ("Adopted: every hourly value carries the UTC start of its hour. LAQN times are hour beginning (taken as "
         "stated); AURN times are hour ending (start = time minus 1 hour, so 24:00 of a date is the hour from "
         "23:00). A daily mean covers the hours starting 00:00 to 23:00 UTC of the date. GMT has no summer time. "
         "The OpenAQ daily values keep the local date (Europe/London) of the OpenAQ daily period, as in stage 2a; "
         "during British Summer Time that day starts at 23:00 UTC of the previous date."),
        "",
        "## Source agreement",
        "",
        ("Hourly rows: AURN against LAQN at the adopted alignment (S0 values). Daily rows: valid daily means (S1) of "
         "two sources at the same site on the same date (OpenAQ local date against the UTC day of LAQN and AURN). "
         "Identical means an absolute difference of at most 0.05."),
        "",
    ]
    rows = [r for _, r in agree.iterrows() if r["level"] == "daily" or r["best_shift"]]
    lines += md_table(["Site", "Level", "Source A", "Source B", "Pairs", "Mean A", "Mean B", "MAD",
                       "Identical (percent)", "r"],
                      [[r["site"], r["level"], f"{r['source_a']} {r['site_a']}", f"{r['source_b']} {r['site_b']}",
                        f"{int(r['n']):,}", f2(r["mean_a"]), f2(r["mean_b"]), f2(r["mad"]),
                        pct(r["share_identical"], 1) if r["n"] else "missing", f2(r["r"])] for r in rows])
    lines += ["", ("Raw LAQN against ratified AURN at the same station, per year with at least "
                   f"{W.MIN_COMMON_HOURS:,} common hours: ratio of the AURN mean to the LAQN mean over the common hours."),
              ""]
    lines += md_table(["Station", "AURN", "LAQN", "Year", "Common hours", "Mean AURN", "Mean LAQN", "Ratio",
                       "Identical (percent)", "r", "Same instrument"],
                      [[r["station"], r["aurn"], r["laqn"], str(r["year"]), f"{int(r['n']):,}", f2(r["mean_aurn"]),
                        f2(r["mean_laqn"]), f"{r['ratio_aurn_to_laqn']:.3f}", pct(r["share_identical"], 1), f2(r["r"]),
                        "yes" if r["same_instrument"] else "no"] for _, r in big.iterrows()])
    lines += ["", "## Validation of CAMS against the version 2 monitors", "",
              "Bias is CAMS minus observed; MAE the mean absolute error; the slope is the least squares slope of CAMS",
              "on observed. Annual site-type rows need at least 5 monitor-years; daily site-type rows need at least 5",
              "sites. Sites without coordinates or outside the CAMS grid are left out.", "",
              "Comparison with stage 2a (OpenAQ only), pooled 2019 to 2025, nearest cell. \"not reported\" marks a site",
              "type below the threshold of its set (stage 2a: 5 monitors; version 2: 5 monitor-years for annual rows and",
              "5 sites for daily rows).", ""]
    lines += md_table(["Level", "Completeness", "Site type", "Monitor set", "Monitors", "Pairs", "Mean observed",
                       "Mean CAMS", "Bias", "RMSE", "r"],
                      [[r["level"], r["completeness_rule"] or "daily", r["site_type"], r["monitor_set"],
                        str(int(r["n_monitors"])), f"{int(r['n']):,}", f2(r["mean_obs"]), f2(r["mean_cams"]),
                        f2(r["bias"]), f2(r["rmse"]), f2(r["r"])] if r["n"] else
                       [r["level"], r["completeness_rule"] or "daily", r["site_type"], r["monitor_set"]]
                       + ["not reported"] * 7 for _, r in compared.iterrows()])
    lines += ["", "Annual means (version 2, S1):", ""]
    lines += md_table(["Completeness", "Period", "Site type"] + STATS_HEADER,
                      stats_rows(val_annual, ["completeness_rule", "period", "site_type"]))
    lines += ["", "Daily values (version 2, S1, all valid site-days):", ""]
    lines += md_table(["Period", "Site type"] + STATS_HEADER,
                      stats_rows(val_daily[val_daily["month"] == ALL], ["period", "site_type"]))
    months = val_daily[(val_daily["month"] != ALL) & (val_daily["method"] == "nearest")]
    lines += ["", "Daily values by calendar month and site type, 2019 to 2025 pooled, nearest cell:", ""]
    lines += md_table(["Month", "Site type"] + STATS_HEADER, stats_rows(months, ["month", "site_type"]))
    lines += [
        "",
        "## Conventions",
        "",
        f"- Screening S0: none. S1 (default): drop hourly values below {W.LOWER_LIMIT:g} or above {W.UPPER_LIMIT:g}.",
        "  S2: S1 and drop every AURN hour whose status is not R (P* as supplied and P provisional).",
        "- Daily mean: mean of the hours left after screening; valid with at least 18 of 24 hours (75 percent,",
        "  Directive 2008/50/EC, Annex XI, Section A). Annual mean: mean of the valid days; passes with at least",
        "  90 percent of the calendar days valid (75 percent relaxed).",
        (f"- Stations: LAQN series within {W.COINCIDENT_METRES:g} m of each other are one station, named by the "
         "first code. An AURN series joins an LAQN station, in this order: an LAQN series with the same code; the "
         f"nearest LAQN series within {W.MATCH_METRES:.0f} m; the LAQN series it repeats (at least "
         f"{W.MIN_SHARE_IDENTICAL:g} of the values identical at shift 0 over at least {W.MIN_COMMON_HOURS:,} common "
         "hours, over all hours or in one calendar year); the explicit name alias LONM to CR8. Otherwise it is a "
         "station of its own code. A joined AURN series takes the coordinates and type of the LAQN station. An "
         f"OpenAQ location joins the nearest LAQN or own-code AURN station within {W.MATCH_METRES:.0f} m. "
         "LAQN series within this distance are merged by location, on their shared coordinates and station "
         f"identity, not on agreement of their values: {instruments}."),
        (f"- Primary series of a station-year: the series of highest precedence (AURN with every valid day ratified, "
         f"LAQN, other AURN, OpenAQ) among those with at least {W.PRIMARY_MIN_DAYS} valid days in the year; when none "
         f"has that many, the series with the most valid days ({checks['primary_by_most_days_S1']} station-years under "
         "S1). Fill rule (agreement): another series of the station contributes days only when its valid daily "
         f"values differ from the primary series by less than {W.FILL_MAX_MAD:g} on average over at least "
         f"{W.FILL_MIN_COMMON_DAYS} common valid days in that year. Per station and day one valid value is then kept by "
         "precedence: AURN with every hour ratified, LAQN, AURN with a provisional hour, OpenAQ."),
        "- Site type: the LAQN site list type of the site code, else of the nearest LAQN site within 50 m; otherwise",
        "  unknown. Distances in EPSG:27700.",
        "- CAMS: nearest grid node and bilinear interpolation as in stage 2a; the daily CAMS value is the mean of the",
        "  8 steps of the UTC day with the same date.",
        "",
        "## Known limits",
        "",
        "- The LAQN values are raw and unratified. The repository London record states that the LAQN API is tied to",
        "  one IP address and that values change after calibration, so a later download may differ.",
        (f"  At the same instrument (an inferred label) the AURN to LAQN ratio of the means over common hours ranges "
         f"from {same_range} per year, and from {span(identical)} where at least "
         f"{100 * W.MIN_SHARE_IDENTICAL:.0f} percent of the values are identical."),
        ("- Coordinates of AURN stations of their own code taken from an OpenAQ name match are unverified: "
         + "; ".join(f"{r.series} from {r.aurn_name_match}" for r in by_name.itertuples(index=False))
         + ". If a true site lies elsewhere, the nearest-cell CAMS value changes only when it lies across a cell "
         "boundary (51.375 N, -0.375 E or 0.375 E); the bilinear value can change." if len(by_name) else
         "- AURN stations of their own code take the coordinates of their UK-AIR site-information record ("
         + ", ".join(sorted(W.UKAIR_COORDINATES)) + "); none rests on an OpenAQ name match."),
        "- AURN status in these files is R or P only; no value is flagged P* as supplied, so S2 differs from S1 only",
        "  by the provisional hours.",
        ("- AURN series without coordinates after joining (" + (", ".join(unresolved) or "none") + ") join no LAQN "
         "series: none of them reaches the identical-value rule against any LAQN series (`station_merges.csv`)."),
        ("- Joining by identical values needs common hours; LONM and CR8 share none and are joined by an explicit "
         "name alias (AURN London Norbury Manor School, LAQN Croydon - Norbury Manor)."),
        "- OpenAQ daily values are not hourly, so the hourly screening does not apply to them, and their day is the",
        "  local date.",
        "- A CAMS grid spacing is 0.75 degrees while a monitor is a point; the comparison mixes model error with",
        "  this difference in spatial support, as in stage 2a.",
        "",
    ]
    return "\n".join(lines)


def main() -> None:
    root = data_dir()
    out_dir = Path(os.environ.get("STUDY_OUT_DIR", OUT_DIR))
    checks = run(root, out_dir, DOC_PATH)
    print(f"wrote {out_dir} and {DOC_PATH}")
    print(json.dumps({s: v["total"] for s, v in checks["scenarios"].items()}, indent=1))


if __name__ == "__main__":
    main()
