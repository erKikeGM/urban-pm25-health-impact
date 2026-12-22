"""Stage 8a of the DALY study: controlled spatial-resolution experiment on the LAEI 2022 surface.

Run in the study container with `make study-resolution`. Reads the landed LAEI 2022 PM2.5 surface, the MSOA
boundaries, GHS-POP and the ONS population-weighted centroids from DALY_DATA_DIR, and the outputs of stages 1 to 5
(and the stage 6 node file for the 0.1 degree grid) under the stage directory (DALY_STUDY_DIR, default
data/processed/study). Writes data/processed/study/resolution/ (git-ignored), docs/STUDY_STAGE8A_RESOLUTION.md and
results/study/robustness/resolution.json. No network. Deterministic: the stage 3 draws (seed 20263, 10,000 draws)
and stage 4's bootstrap seed (40001) are reused.

B1 and B2 differ in source, resolution, population weighting and temporal scaling at once. Here one surface, the
LAEI 2022 20 m points, is aggregated to coarser grids and everything else is held fixed:
- grids: native 20 m, squares of 100 m, 250 m, 500 m, 1, 2, 5 and 10 km on the British National Grid (cells
  [k s, (k + 1) s) from the grid origin), and the nearest-node cells of the CAMS European reanalysis (0.1 degree)
  and of CAMS EAC4 (0.75 degree), with the node coordinates of the stage 6 and stage 2a node files; a 20 m point
  belongs to the cell of its nearest node (point coordinates converted to WGS84 with exposure_cams.TO_WGS84);
- coarse cell value: the plain (area) mean of the LAEI points inside the cell, as a gridded model would hold a cell
  mean; cells extend beyond the LAEI domain only where the grid does, and a cell value uses the points it holds;
- MSOA value, two assignments: "centroid", the value of the cell holding the ONS population-weighted centroid of the
  MSOA (at 20 m the nearest LAEI point, as stage 2b-2 samples monitors); "area", the GHS-POP weighted mean of the
  cell values over the 20 m points of the MSOA (at 20 m this is the B2 pattern L(m) itself);
- level: each field is rescaled so that its London mean (ONS mid-2022 MSOA population weights) equals that of the
  native field L(m), and reported unrescaled as well; then multiplied by the monitor year factor f(2023) as B2 is;
- the London uniform field (L's London mean everywhere) is the limit of an infinitely coarse grid.
For every field: exposure statistics, the 2023 five-cause attributable deaths and DALYs (stage 3 machinery, primary
error model and hazard-ratio draws, counterfactual 5), the London, borough and MSOA band widths, and the stage 4
evaluation (log-likelihood minus B0 at k = 1 for the five causes and all causes, without and with the Income term,
and the fitted slopes).
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
import pandas as pd

from src.study import exposure_cams, exposure_laei as EL, evaluate_laei as EV
from src.study import robustness_common as R
from src.study import robustness_plain as P
from src.study.population import data_dir

NAME = "resolution"
DOC_PATH = R.REPO / "docs" / "STUDY_STAGE8A_RESOLUTION.md"
SQUARES_M = (100, 250, 500, 1000, 2000, 5000, 10000)
YEAR = R.YEAR
PLAIN_SAMPLE_SEED, PLAIN_SAMPLE_N, PLAIN_SIZE = 80101, 20, 1000


def square_cells(x: np.ndarray, y: np.ndarray, size: float) -> np.ndarray:
    """Cell index per point of the square grid of the given size anchored at the grid origin (0, 0)."""
    ix = np.floor(np.asarray(x, dtype=float) / size).astype(np.int64)
    iy = np.floor(np.asarray(y, dtype=float) / size).astype(np.int64)
    return ix * 10_000_000 + iy


def nearest_node(values: np.ndarray, nodes: np.ndarray) -> np.ndarray:
    """Index into sorted(nodes) of the nearest node of each value (an exact tie goes to the lower node)."""
    nodes = np.sort(np.asarray(nodes, dtype=float))
    mid = (nodes[1:] + nodes[:-1]) / 2.0
    return np.searchsorted(mid, np.asarray(values, dtype=float), side="left")


def node_cells(lat: np.ndarray, lon: np.ndarray, lats: np.ndarray, lons: np.ndarray) -> np.ndarray:
    return nearest_node(lat, lats).astype(np.int64) * 10_000 + nearest_node(lon, lons).astype(np.int64)


def cell_means(cell: np.ndarray, conc: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Unique cell ids, the mean concentration of each, and the index of each point's cell."""
    ids, inv = np.unique(cell, return_inverse=True)
    sums = np.bincount(inv, weights=conc.astype(float))
    counts = np.bincount(inv)
    return ids, sums / counts, inv


def area_assignment(point_value: np.ndarray, pop: np.ndarray, msoa_index: np.ndarray, n_msoa: int) -> np.ndarray:
    """GHS-POP weighted mean of the point values over the points of each MSOA (area mean when the MSOA has no
    population, as exposure_laei.msoa_table does)."""
    inside = msoa_index >= 0
    idx, v, p = msoa_index[inside], point_value[inside], pop[inside]
    num = np.bincount(idx, weights=p * v, minlength=n_msoa)
    den = np.bincount(idx, weights=p, minlength=n_msoa)
    plain = np.bincount(idx, weights=v, minlength=n_msoa) / np.maximum(np.bincount(idx, minlength=n_msoa), 1)
    return np.where(den > 0, num / np.where(den > 0, den, 1.0), plain)


def centroid_assignment(ids: np.ndarray, means: np.ndarray, centroid_cell: np.ndarray,
                        fallback: np.ndarray) -> tuple[np.ndarray, int]:
    """Value of the cell holding each centroid; fallback (and a count) where that cell holds no LAEI point."""
    pos = np.searchsorted(ids, centroid_cell)
    pos = np.clip(pos, 0, len(ids) - 1)
    hit = ids[pos] == centroid_cell
    return np.where(hit, means[pos], fallback), int((~hit).sum())


def build_fields(root: Path, sdir: Path, ctx: dict) -> tuple[dict, list[dict], dict]:
    """(resolution, assignment) -> MSOA field of 2022 (LAEI units), the rows describing each grid, and facts."""
    t0 = time.time()
    built = EL.build(root)
    if built["codes"] != ctx["msoas"]:
        raise ValueError("LAEI MSOA codes differ from the stage 3 MSOAs")
    laei, grid = built["laei"], built["grid"]
    x, y = laei["x"].to_numpy(), laei["y"].to_numpy()
    conc = laei["conc"].to_numpy().astype(float)
    pop, midx, n = built["pop"], built["msoa_index"], len(ctx["msoas"])
    native_area = built["table"]["laei_popweighted"].to_numpy(dtype=float)
    pwc = exposure_cams.load_pwc(root).set_index("msoa_code").reindex(ctx["msoas"])
    raster = EV.conc_raster(grid, conc)
    native_centroid = EV.sample_nearest(raster, grid, pwc["easting"].to_numpy(), pwc["northing"].to_numpy())
    missing_native = int(np.isnan(native_centroid).sum())
    native_centroid = np.where(np.isnan(native_centroid), native_area, native_centroid)
    fields = {("native_20m", "area"): native_area, ("native_20m", "centroid"): native_centroid}
    rows = [{"resolution": "native_20m", "cell_km_nominal": 0.02, "cells_with_points": int(len(conc)),
             "cells_holding_centroids": int(np.unique(np.round(native_centroid, 9)).size),
             "centroid_fallbacks": missing_native}]
    for size in SQUARES_M:
        ids, means, inv = cell_means(square_cells(x, y, size), conc)
        label = f"square_{size}m"
        fields[(label, "area")] = area_assignment(means[inv], pop, midx, n)
        cc = square_cells(pwc["easting"].to_numpy(), pwc["northing"].to_numpy(), size)
        fields[(label, "centroid")], fb = centroid_assignment(ids, means, cc, fields[(label, "area")])
        rows.append({"resolution": label, "cell_km_nominal": size / 1000.0, "cells_with_points": int(len(ids)),
                     "cells_holding_centroids": int(np.unique(cc).size), "centroid_fallbacks": fb})
    lon, lat = exposure_cams.TO_WGS84.transform(x.astype(float), y.astype(float))
    eac4 = pd.read_csv(sdir / "exposure_inputs" / "cams_cells_annual.csv")
    europe = pd.read_csv(sdir / "cams_europe_b1" / "cams_europe_nodes_annual_2023.csv")
    for label, nodes, km in (("cams_europe_0_1deg", europe, (11.1, 7.0)), ("cams_eac4_0_75deg", eac4, (83.4, 52.4))):
        lats, lons = np.unique(nodes["lat"].to_numpy()), np.unique(nodes["lon"].to_numpy())
        ids, means, inv = cell_means(node_cells(lat, lon, lats, lons), conc)
        fields[(label, "area")] = area_assignment(means[inv], pop, midx, n)
        cc = node_cells(pwc["lat"].to_numpy(), pwc["lon"].to_numpy(), lats, lons)
        fields[(label, "centroid")], fb = centroid_assignment(ids, means, cc, fields[(label, "area")])
        rows.append({"resolution": label, "cell_km_nominal": float(math.sqrt(km[0] * km[1])),
                     "cells_with_points": int(len(ids)), "cells_holding_centroids": int(np.unique(cc).size),
                     "centroid_fallbacks": fb, "node_lat_step": float(np.diff(lats).min()),
                     "node_lon_step": float(np.diff(lons).min())})
    w = ctx["weights"]
    lbar = float(np.sum(native_area * w) / np.sum(w))
    fields[("london_uniform", "none")] = np.full(n, lbar)
    rows.append({"resolution": "london_uniform", "cell_km_nominal": math.inf, "cells_with_points": 1,
                 "cells_holding_centroids": 1, "centroid_fallbacks": 0})
    facts = {"laei_points": int(len(conc)), "seconds_building_fields": time.time() - t0,
             "native_area_vs_stage2b2_max_abs_diff": float(np.abs(native_area
                                                                  - ctx["conc"][(2022, "laei_popweighted_2022")]).max()),
             "london_mean_native": lbar, "native_centroid_missing_point": missing_native}
    facts["plain_python_sample"] = plain_aggregation_check(x, y, conc, pop, midx, ctx["msoas"],
                                                           fields[(f"square_{PLAIN_SIZE}m", "area")])
    return fields, rows, facts


def plain_aggregation_check(x, y, conc, pop, midx, msoas, field_1km) -> dict:
    """The 1 km area assignment recomputed with Python loops (dicts, no numpy arithmetic) for a seeded sample of
    MSOAs."""
    import random
    rng = random.Random(PLAIN_SAMPLE_SEED)
    sample = sorted(rng.sample(range(len(msoas)), PLAIN_SAMPLE_N))
    xs, ys, cs = x.tolist(), y.tolist(), conc.tolist()
    sums, counts = {}, {}
    for xi, yi, ci in zip(xs, ys, cs):
        key = (int(xi // PLAIN_SIZE), int(yi // PLAIN_SIZE))
        sums[key] = sums.get(key, 0.0) + ci
        counts[key] = counts.get(key, 0) + 1
    want = set(sample)
    num, den = {k: 0.0 for k in sample}, {k: 0.0 for k in sample}
    for xi, yi, pi, mi in zip(xs, ys, pop.tolist(), midx.tolist()):
        if mi in want:
            key = (int(xi // PLAIN_SIZE), int(yi // PLAIN_SIZE))
            num[mi] += pi * sums[key] / counts[key]
            den[mi] += pi
    diffs = [abs(num[k] / den[k] - field_1km[k]) for k in sample if den[k] > 0]
    return {"seed": PLAIN_SAMPLE_SEED, "msoas": len(sample), "cell_m": PLAIN_SIZE, "max_abs_diff": max(diffs)}


def run(root: Path, sdir: Path) -> dict:
    t0 = time.time()
    out_dir = sdir / NAME
    out_dir.mkdir(parents=True, exist_ok=True)
    ctx = R.context(root, sdir)
    checks = {"engine": R.engine_guard(ctx)}
    evd = R.evaluator(sdir, ctx)
    checks["evaluation"] = R.evaluation_guard(sdir, evd, ctx["conc"][(YEAR, "pm25_b2")])
    fields, grid_rows, facts = build_fields(root, sdir, ctx)
    w, bo = ctx["weights"], ctx["borough_of"]
    laei = ctx["conc"][(2022, "laei_popweighted_2022")]
    f_year = float(np.median(ctx["conc"][(YEAR, "pm25_b2")] / laei))
    ref23 = laei * f_year
    facts["f_year"] = f_year
    facts["native_area_2023_vs_b2_max_abs_diff"] = float(np.abs(fields[("native_20m", "area")] * f_year
                                                                - ctx["conc"][(YEAR, "pm25_b2")]).max())
    lbar = facts["london_mean_native"]
    rows, msoa_cols = [], {}
    for (res, assign), f22 in fields.items():
        for scaling in ("rescaled", "unrescaled"):
            if res == "london_uniform" and scaling == "unrescaled":
                continue
            x22 = f22 * (lbar / R.S.wmean(f22, w)) if scaling == "rescaled" else f22
            x = x22 * f_year
            key = f"{res}|{assign}|{scaling}"
            msoa_cols[key] = x
            res_b = R.five(x, YEAR, ctx["primary"], ctx, ctx["draws"], keep_msoa=True)
            row = {"resolution": res, "assignment": assign, "scaling": scaling,
                   **R.exposure_stats(x, ref23, evd["z"], bo, w), **res_b["london"], **R.band_facts(res_b, bo)}
            del res_b
            ev = R.evaluate_field(evd, x)
            for t, vals in ev.items():
                row.update({f"{t}_{k}": v for k, v in vals.items()})
            rows.append(row)
    table = pd.DataFrame(rows)
    grid = pd.DataFrame(grid_rows)
    R.write_csv(table, out_dir / "resolution_london.csv")
    R.write_csv(grid, out_dir / "grids.csv")
    long = pd.DataFrame([{"field": k, "msoa": m, "pm25": v} for k, x in msoa_cols.items()
                         for m, v in zip(ctx["msoas"], x)])
    R.write_csv(long, out_dir / "exposure_resolution_msoa_2023.csv")
    # Plain-Python burden check of every field.
    pb = P.PlainBurden(sdir, years=(YEAR,))
    worst = 0.0
    for key, x in msoa_cols.items():
        pts = pb.points(YEAR, dict(zip(ctx["msoas"], x.tolist())))
        r = table[(table["resolution"] + "|" + table["assignment"] + "|" + table["scaling"]) == key].iloc[0]
        worst = max(worst, abs(pts["ad"] - r["ad_point"]) / r["ad_point"], abs(pts["daly"] - r["daly_point"])
                    / r["daly_point"])
    checks["plain_python_burden_max_rel_diff"] = worst
    checks["fields"] = facts
    level = pd.read_csv(sdir / "sensitivity" / "level_pattern_london.csv")
    lv = level[level["year"] == YEAR].set_index("config")
    stage5 = {m: {"level_pattern_first": float(lv.loc["b2", f"{m}_point"] - lv.loc["b1_level_laei_pattern", f"{m}_point"]),
                  "level_level_first": float(lv.loc["b1_pattern_b2_level", f"{m}_point"] - lv.loc["b1", f"{m}_point"]),
                  "pattern_pattern_first": float(lv.loc["b1_level_laei_pattern", f"{m}_point"] - lv.loc["b1", f"{m}_point"]),
                  "pattern_level_first": float(lv.loc["b2", f"{m}_point"] - lv.loc["b1_pattern_b2_level", f"{m}_point"]),
                  "eac4_pattern_at_b2_level": float(lv.loc["b1_pattern_b2_level", f"{m}_point"])}
              for m in ("ad", "daly")}
    summary = summarise(table, stage5)
    checks["seconds"] = time.time() - t0
    result = {"stage": "8a", "year": YEAR, "seeds": {"monte_carlo": R.burden.SEED, "draws": R.burden.N_DRAWS,
                                                    "bootstrap": R.E.BOOT_SEED, "plain_sample": PLAIN_SAMPLE_SEED},
              "summary": summary, "stage5_level_and_pattern": stage5, "grids": grid_rows,
              "fields": table[["resolution", "assignment", "scaling", "distinct", "london_mean", "within_borough_sd",
                               "r_native", "r_native_within", "r_income", "r_income_within", "ad_point", "ad_p2_5",
                               "ad_p97_5", "daly_point", "daly_p2_5", "daly_p97_5",
                               "msoa_ad_relative_band_width_median", "pm25_five_causes_diff_k1",
                               "pm25_five_causes_diff_k1_income", "all_cause_diff_k1", "all_cause_diff_k1_income",
                               "pm25_five_causes_k_hat", "all_cause_k_hat"]].to_dict("records"),
              "checks": checks}
    R.write_json(out_dir / "checks.json", checks)
    R.write_json(R.RESULTS_DIR / f"{NAME}.json", result)
    DOC_PATH.write_text(render(table, grid, summary, stage5, checks))
    return result


def summarise(table: pd.DataFrame, stage5: dict) -> dict:
    """Spread of AD and DALY across the rescaled fields (constant level), against the stage 5 level effect."""
    out = {}
    native = table[(table["resolution"] == "native_20m") & (table["assignment"] == "area")
                   & (table["scaling"] == "rescaled")].iloc[0]
    for assign in ("area", "centroid"):
        part = table[(table["scaling"] == "rescaled") & (table["assignment"].isin([assign, "none"]))]
        d = {}
        for m in ("ad", "daly"):
            dev = part[f"{m}_point"] - native[f"{m}_point"]
            d[m] = {"native": float(native[f"{m}_point"]), "min": float(part[f"{m}_point"].min()),
                    "max": float(part[f"{m}_point"].max()), "max_abs_change_vs_native": float(dev.abs().max()),
                    "max_abs_change_resolution": part.loc[dev.abs().idxmax(), "resolution"],
                    "level_effect_2023_pattern_first": stage5[m]["level_pattern_first"],
                    "ratio_max_resolution_change_to_level_effect": float(dev.abs().max()
                                                                         / abs(stage5[m]["level_pattern_first"]))}
        for t in ("pm25_five_causes", "all_cause"):
            d[f"{t}_diff_k1_range"] = [float(part[f"{t}_diff_k1"].min()), float(part[f"{t}_diff_k1"].max())]
            d[f"{t}_diff_k1_income_range"] = [float(part[f"{t}_diff_k1_income"].min()),
                                              float(part[f"{t}_diff_k1_income"].max())]
            d[f"{t}_any_boot_lo_above_0"] = bool((part[f"{t}_diff_k1_boot_lo"] > 0).any())
        out[assign] = d
    unres = table[table["scaling"] == "unrescaled"]
    out["unrescaled_london_mean_range"] = [float(unres["london_mean"].min()), float(unres["london_mean"].max())]
    out["unrescaled_ad_range"] = [float(unres["ad_point"].min()), float(unres["ad_point"].max())]
    return out


ORDER = ["native_20m"] + [f"square_{s}m" for s in SQUARES_M] + ["cams_europe_0_1deg", "cams_eac4_0_75deg",
                                                                  "london_uniform"]
LABEL = {"native_20m": "20 m (native)", "cams_europe_0_1deg": "0.1 degree", "cams_eac4_0_75deg": "0.75 degree",
         "london_uniform": "London uniform", **{f"square_{s}m": (f"{s} m" if s < 1000 else f"{s // 1000} km")
                                                for s in SQUARES_M}}


def render(table: pd.DataFrame, grid: pd.DataFrame, summary: dict, stage5: dict, checks: dict) -> str:
    f2, f3, n0 = R.f2, R.f3, R.n0
    lines = [
        "# Study stage 8a: controlled spatial-resolution experiment (LAEI 2022 aggregated to coarser grids)",
        "",
        "This file is written by `make study-resolution` (`python -m src.study.resolution` in the study container, no",
        "network). Do not edit it by hand. Outputs: `data/processed/study/resolution/` (`resolution_london.csv`,",
        "`grids.csv`, `exposure_resolution_msoa_2023.csv`, `checks.json`) and `results/study/robustness/resolution.json`.",
        "",
        "One surface, the LAEI 2022 20 m PM2.5 points, is averaged to coarser cells (area mean of the points in a cell),",
        "and every MSOA takes either the value of the cell holding its ONS population-weighted centroid (centroid) or the",
        "GHS-POP weighted mean of the cell values over its 20 m points (area; at 20 m this is the B2 pattern). Each field",
        f"is rescaled to the London mean of the native field ({f3(checks['fields']['london_mean_native'])} in 2022 units,",
        "ONS mid-2022 weights) or left unrescaled, and multiplied by the monitor year factor",
        f"f(2023) = {f3(checks['fields']['f_year'])}. Burden: five causes, 2023, primary specification (counterfactual 5,",
        "Chen and Hoek hazard ratios, two-component exposure error, 10,000 draws, seed 20263). Evaluation: stage 4",
        "leave-one-out likelihood, log-likelihood of the field at k = 1 minus B0, with the borough-block bootstrap",
        "(seed 40001), and with the Income term profiled in both models. Square cells are anchored at the grid origin;",
        "the 0.1 and 0.75 degree cells are the nearest-node cells of the stage 6 and stage 2a node files.",
        "",
        "## Guards",
        "",
        f"- Burden engine against stage 5's five_causes, primary B2 2023: max abs diff {checks['engine']['engine_vs_stage5_max_abs_diff']:.1e}.",
        f"- Evaluation helper against the stage 4 rows (difference, bootstrap, slope, joint fit): max abs diff {checks['evaluation']['max_abs_diff']:.1e}.",
        f"- Native area field against the stage 2b-2 LAEI MSOA values: max abs diff {checks['fields']['native_area_vs_stage2b2_max_abs_diff']:.1e}; times f(2023) against B2 2023: {checks['fields']['native_area_2023_vs_b2_max_abs_diff']:.1e}.",
        f"- Plain-Python recomputation of the 1 km area field for {checks['fields']['plain_python_sample']['msoas']} MSOAs (seed {checks['fields']['plain_python_sample']['seed']}): max abs diff {checks['fields']['plain_python_sample']['max_abs_diff']:.1e}.",
        f"- Plain-Python AD and DALY points of every field (src/study/robustness_plain.py): max relative diff {checks['plain_python_burden_max_rel_diff']:.1e}.",
        "",
        "## Grids",
        "",
    ]
    lines += R.md_table(["Grid", "Cells holding LAEI points", "Cells holding the 1,002 centroids", "Centroid fallbacks"],
                        [[LABEL[r.resolution], f"{r.cells_with_points:,}", f"{r.cells_holding_centroids:,}",
                          str(r.centroid_fallbacks)] for r in grid.itertuples()])
    for assign in ("area", "centroid"):
        part = table[(table["scaling"] == "rescaled") & table["assignment"].isin([assign, "none"])].copy()
        part["_o"] = part["resolution"].map(ORDER.index)
        part = part.sort_values("_o")
        lines += ["", f"## Rescaled fields, {assign} assignment, 2023", ""]
        lines += R.md_table(
            ["Grid", "Distinct", "Within-borough SD", "r with B2", "r with B2 within boroughs", "r Income",
             "r Income within", "AD", "DALY", "Median relative MSOA band (AD)", "Five causes minus B0",
             "With Income", "All causes minus B0", "With Income", "k five", "k all"],
            [[LABEL[r.resolution], f"{r.distinct:,}", f3(r.within_borough_sd), f3(r.r_native), f3(r.r_native_within),
              f3(r.r_income), f3(r.r_income_within), R.band(r._asdict(), "ad"), R.band(r._asdict(), "daly"),
              f2(r.msoa_ad_relative_band_width_median),
              f"{f2(r.pm25_five_causes_diff_k1)} ({f2(r.pm25_five_causes_diff_k1_boot_lo)} to {f2(r.pm25_five_causes_diff_k1_boot_hi)})",
              f2(r.pm25_five_causes_diff_k1_income),
              f"{f2(r.all_cause_diff_k1)} ({f2(r.all_cause_diff_k1_boot_lo)} to {f2(r.all_cause_diff_k1_boot_hi)})",
              f2(r.all_cause_diff_k1_income), f2(r.pm25_five_causes_k_hat), f2(r.all_cause_k_hat)]
             for r in part.itertuples()])
    part = table[table["scaling"] == "unrescaled"].copy()
    part["_o"] = part["resolution"].map(ORDER.index)
    part = part.sort_values(["assignment", "_o"])
    lines += ["", "## Unrescaled fields, 2023", ""]
    lines += R.md_table(["Grid", "Assignment", "London mean", "AD", "DALY", "Five causes minus B0", "All causes minus B0"],
                        [[LABEL[r.resolution], r.assignment, f3(r.london_mean), R.band(r._asdict(), "ad"),
                          R.band(r._asdict(), "daly"), f2(r.pm25_five_causes_diff_k1), f2(r.all_cause_diff_k1)]
                         for r in part.itertuples()])
    s = summary
    lines += ["", "## Resolution at constant level against level at constant pattern", ""]
    for assign in ("area", "centroid"):
        d = s[assign]
        lines.append(
            f"- {assign}: across the rescaled grids the 2023 AD range from {n0(d['ad']['min'])} to {n0(d['ad']['max'])}"
            f" (native {n0(d['ad']['native'])}; largest change {n0(d['ad']['max_abs_change_vs_native'])} at "
            f"{LABEL[d['ad']['max_abs_change_resolution']]}), DALY from {n0(d['daly']['min'])} to {n0(d['daly']['max'])}."
            f" The stage 5 level effect (B1 level to B2 level with the LAEI pattern) is {n0(stage5['ad']['level_pattern_first'])}"
            f" deaths and {n0(stage5['daly']['level_pattern_first'])} DALYs, so the largest resolution change is "
            f"{100 * d['ad']['ratio_max_resolution_change_to_level_effect']:.1f} percent of it for deaths and "
            f"{100 * d['daly']['ratio_max_resolution_change_to_level_effect']:.1f} percent for DALYs. Five-cause "
            f"log-likelihood minus B0 ranges from {f2(d['pm25_five_causes_diff_k1_range'][0])} to "
            f"{f2(d['pm25_five_causes_diff_k1_range'][1])} (with Income {f2(d['pm25_five_causes_diff_k1_income_range'][0])} "
            f"to {f2(d['pm25_five_causes_diff_k1_income_range'][1])}); all causes "
            f"{f2(d['all_cause_diff_k1_range'][0])} to {f2(d['all_cause_diff_k1_range'][1])} (with Income "
            f"{f2(d['all_cause_diff_k1_income_range'][0])} to {f2(d['all_cause_diff_k1_income_range'][1])}); a bootstrap "
            f"lower limit above 0: five causes {d['pm25_five_causes_any_boot_lo_above_0']}, all causes "
            f"{d['all_cause_any_boot_lo_above_0']}.")
    lines.append(f"- The EAC4 B1 pattern rescaled to the B2 level (stage 5) gives {n0(stage5['ad']['eac4_pattern_at_b2_level'])} "
                 "deaths; the LAEI averaged within the same 0.75 degree cells is in the tables above, so the gap between "
                 "the two separates the source of the field from its resolution.")
    lines.append(f"- Unrescaled, the London mean of the fields ranges from {f3(s['unrescaled_london_mean_range'][0])} to "
                 f"{f3(s['unrescaled_london_mean_range'][1])} ug/m3 (2023) and the AD from {n0(s['unrescaled_ad_range'][0])} "
                 f"to {n0(s['unrescaled_ad_range'][1])}: aggregation itself moves the population-weighted level.")
    lines += ["", "## Known limits", "",
              "- The coarse value of a cell is the mean of the LAEI 2022 points it holds: a coarse model would carry its",
              "  own errors and source pattern, which this experiment removes on purpose. Cells at the edge of the LAEI",
              "  domain average only the points inside it.",
              "- The exposure-error model and the hazard-ratio draws are those of the primary specification for every",
              "  field, so the bands differ only through the field.",
              "- The evaluation uses the 2023 deaths only; the slope estimates have no calibrated interval here (stage 4",
              "  needs 500 permutations per field for that).",
              f"- Runtime {checks['seconds']:.0f} s.", ""]
    return "\n".join(lines)


def main() -> None:
    res = run(data_dir(), R.stage_dir())
    print(json.dumps(R.clean(res["summary"]), indent=1))


if __name__ == "__main__":
    main()
