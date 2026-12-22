"""Paper figures of the London study: study area, B1 and B2 exposure in 2023, attributable DALYs in 2023.

Run in the study container with `make study-figures` (no network). Reads the MSOA boundaries under DALY_DATA_DIR
(london_ons_msoa_2021_boundaries/) and the outputs of stages 1, 2a, 2b-1, 2b-2 and 3b under data/processed/study/ of
the checkout (run those stages first; fig_daly_2023.pdf also reads stage 3a and stage 5). Writes three vector PDFs to EMS-Paper/figures/ (FIGURE_DIR moves them):

- fig_study_area.pdf: the 1,002 MSOAs, the 33 borough outlines, the monitors that pass the 90 percent annual rule
  in at least one year under the default screening S1 (marked by site type), and the CAMS EAC4 nearest-node cells.
- fig_exposure_2023.pdf: B1 (CAMS EAC4, nearest node) and B2 (LAEI 2022 times f(2023)) per MSOA on one scale.
- fig_daly_2023.pdf: four maps of the PM2.5-attributable DALYs of the five causes per MSOA: (a) crude rate per
  100,000 residents of all ages, (b) rate age-standardized over ages 25 and over (ESP 2013), (c) change of the crude
  rate under the Income-adjusted allocation of stage 5, (d) width of the Monte Carlo band over the point estimate.

Everything is in British National Grid (EPSG:27700). The PDFs carry no dates or producer strings and embed a subset
of DejaVu Sans (shipped with matplotlib), so a rerun on the same inputs writes byte-identical files.

`python -m src.study.figures` also writes, next to the other stage outputs under data/processed/study/figures/
(STUDY_OUT_DIR moves them; ignored by git), the facts of the three figures as figures_facts.json and the table behind
the four maps of fig_daly_2023.pdf as fig_daly_2023_msoa.csv (one row per MSOA: crude rate, age-standardized rate,
change with the Income-adjusted allocation, band width over point estimate, B2), which build_study_summary.py reads.
"""
from __future__ import annotations

import json
import os
from pathlib import Path

os.environ.setdefault("SOURCE_DATE_EPOCH", "0")

import matplotlib  # noqa: E402

matplotlib.use("pdf")

import geopandas as gpd  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from pyproj import Transformer  # noqa: E402
from shapely.geometry import box  # noqa: E402

from src.study import rates  # noqa: E402
from src.study.population import data_dir  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
STAGE_DIR = REPO / "data" / "processed" / "study"
OUT_DIR = STAGE_DIR / "figures"
FIGURE_DIR = REPO / "EMS-Paper" / "figures"
BOUNDARIES = Path("london_ons_msoa_2021_boundaries") / "MSOA21_EW_BGC_V3_london.geojson"
YEAR = 2023
SCENARIO = "S1"                       # default screening of stage 2b-1
BNG = "EPSG:27700"
SIMPLIFY_M = 25.0                     # under 0.05 mm at the printed scale of the maps (about 1:600,000)
CAMS_STEP = 0.75                      # degrees between CAMS EAC4 nodes
FIGURES = ("fig_study_area.pdf", "fig_exposure_2023.pdf", "fig_daly_2023.pdf")
FACTS_FILE = "figures_facts.json"
TABLE_FILE = "fig_daly_2023_msoa.csv"
TABLE_COLUMNS = ("msoa_code", "daly_per_100k", "daly_asr25", "income_change", "band_ratio", "pm25_b2")
CM = 1 / 2.54
TEXT_WIDTH = 15.9 * CM                # text width of the CMC template (A4, 2.54 cm margins)

# Site types in legend order: marker and Okabe-Ito color.
SITE_TYPES = {
    "Kerbside": ("^", "#D55E00"),
    "Roadside": ("o", "#E69F00"),
    "Urban Background": ("s", "#0072B2"),
    "Suburban": ("D", "#009E73"),
    "Industrial": ("P", "#CC79A7"),
    "unknown": ("X", "#555555"),
}
METADATA = {"Creator": None, "Producer": None, "CreationDate": None, "ModDate": None}
STYLE = {
    "pdf.fonttype": 42,
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans"],
    "font.size": 8,
    "axes.titlesize": 8,
    "legend.fontsize": 7,
    "xtick.labelsize": 7,
    "ytick.labelsize": 7,
    "axes.linewidth": 0.5,
}
UNIT = "µg/m³"


def load_msoas(root: Path, stage_dir: Path) -> gpd.GeoDataFrame:
    """MSOA polygons in BNG with their borough (LAD) code, as published (simplify() prepares them for printing)."""
    msoa = gpd.read_file(root / BOUNDARIES)[["MSOA21CD", "geometry"]].rename(columns={"MSOA21CD": "msoa_code"})
    if msoa.crs is None or msoa.crs.to_epsg() != 27700:
        msoa = msoa.to_crs(BNG)
    pop = pd.read_csv(stage_dir / "population_msoa_age.csv", usecols=["year", "msoa_code", "lad_code"])
    lad = pop[pop["year"] == pop["year"].max()].drop_duplicates("msoa_code")[["msoa_code", "lad_code"]]
    msoa = msoa.merge(lad, on="msoa_code", how="left", validate="one_to_one")
    if len(msoa) != 1002 or msoa["lad_code"].isna().any():
        raise ValueError("expected 1,002 London MSOAs, each with a borough code")
    return msoa.sort_values("msoa_code").reset_index(drop=True)


def simplify(frame: gpd.GeoDataFrame) -> gpd.GeoDataFrame:
    return frame.assign(geometry=frame.geometry.simplify(SIMPLIFY_M, preserve_topology=True))


def boroughs(msoa: gpd.GeoDataFrame) -> gpd.GeoDataFrame:
    """Borough outlines: the published MSOA polygons dissolved by LAD code; a 1 m outward and inward buffer closes
    the slivers between generalized neighbors before the outline is simplified for printing."""
    out = msoa.dissolve(by="lad_code", as_index=False)[["lad_code", "geometry"]]
    if len(out) != 33:
        raise ValueError(f"expected 33 boroughs, found {len(out)}")
    return simplify(out.assign(geometry=out.geometry.buffer(1.0).buffer(-1.0)))


def monitors(stage_dir: Path) -> tuple[pd.DataFrame, int]:
    """Stations with coordinates that pass the 90 percent annual rule in at least one year (S1), in BNG."""
    m = pd.read_csv(stage_dir / "exposure_inputs_v2" / "monitors_v2_annual.csv")
    m = m[(m["scenario"] == SCENARIO) & (m["passes_90"].astype(str) == "True")]
    passing = m.groupby("site").size()
    sites = m.drop_duplicates("site")[["site", "name", "site_type", "lat", "lon"]].dropna(subset=["lat", "lon"])
    to_bng = Transformer.from_crs("EPSG:4326", BNG, always_xy=True)
    x, y = to_bng.transform(sites["lon"].to_numpy(), sites["lat"].to_numpy())
    sites = sites.assign(x=x, y=y, n_years=sites["site"].map(passing))
    unknown = set(sites["site_type"]) - set(SITE_TYPES)
    if unknown:
        raise ValueError(f"site types without a marker: {sorted(unknown)}")
    return sites.sort_values("site").reset_index(drop=True), int(m["site"].nunique())


def cams_cells(stage_dir: Path) -> tuple[pd.DataFrame, pd.Series]:
    """The CAMS EAC4 nodes and the number of MSOA population-weighted centroids nearest to each (B1, YEAR)."""
    nodes = pd.read_csv(stage_dir / "exposure_inputs" / "cams_cells_annual.csv")
    nodes = nodes[nodes["year"] == YEAR][["lat", "lon", "pm25"]].sort_values(["lat", "lon"]).reset_index(drop=True)
    b1 = pd.read_csv(stage_dir / "exposure_inputs" / "exposure_b1_msoa_year.csv")
    counts = b1[b1["year"] == YEAR].groupby(["cell_lat", "cell_lon"]).size()
    return nodes, counts


def exposure(stage_dir: Path) -> pd.DataFrame:
    e = pd.read_csv(stage_dir / "exposure_b2" / "exposure_b2_msoa_year.csv", usecols=["msoa", "year", "pm25_b2",
                                                                                         "pm25_b1_cams"])
    return e[e["year"] == YEAR].rename(columns={"msoa": "msoa_code"})[["msoa_code", "pm25_b1_cams", "pm25_b2"]]


FIVE_CAUSES = ("ihd", "stroke", "copd", "lung_cancer", "lri")
ADULT_FROM = "25-29"                  # first age band of the standardized rate


def daly_rate(stage_dir: Path) -> pd.DataFrame:
    """Per MSOA, five causes, 2023: crude DALY rate, DALY rate age-standardized over ages 25 and over (ESP 2013
    weights renormalized to those bands; DALY of a band = PAF of the MSOA times its expected YLL plus YLD), change
    of the crude rate under the Income-adjusted allocation (gamma per cause) and relative width of the band."""
    d = pd.read_csv(stage_dir / "daly" / "attributable_daly_msoa.csv",
                    usecols=["year", "msoa_code", "cause", "population", "pm25_b2", "paf", "daly_point",
                             "daly_p2_5", "daly_p97_5", "daly_per_100k"])
    d = d[d["year"] == YEAR]
    total = d[d["cause"] == "pm25_five_causes"].set_index("msoa_code")
    out = total[["daly_per_100k", "pm25_b2"]].copy()
    with np.errstate(divide="ignore", invalid="ignore"):
        out["band_ratio"] = np.where(total["daly_point"] > 0,
                                     (total["daly_p97_5"] - total["daly_p2_5"]) / total["daly_point"], np.nan)
    cells = pd.read_csv(stage_dir / "daly" / "expected_yld_msoa_age.csv.gz",
                        usecols=["year", "msoa_code", "cause", "age_band", "population", "yll_who", "expected_yld"])
    cells = cells[(cells["year"] == YEAR) & cells["cause"].isin(FIVE_CAUSES)]
    cells = cells.merge(d[["msoa_code", "cause", "paf"]], on=["msoa_code", "cause"], validate="many_to_one")
    cells["daly"] = cells["paf"] * (cells["yll_who"] + cells["expected_yld"])
    recomputed = cells.groupby("msoa_code")["daly"].sum().reindex(out.index)
    if not np.allclose(recomputed, total["daly_point"], rtol=1e-4, atol=1e-3):
        raise ValueError("DALYs by age band do not add up to the MSOA point estimates")
    weights = rates.load_esp()
    adult = list(weights.index[list(weights.index).index(ADULT_FROM):])
    w = weights[adult] / weights[adult].sum()
    band = cells[cells["age_band"].isin(adult)].groupby(["msoa_code", "age_band"]).agg(
        daly=("daly", "sum"), population=("population", "first")).reset_index()
    band["term"] = np.where(band["population"] > 0, band["daly"] / band["population"], 0.0) \
        * band["age_band"].map(w) * 100_000
    out["daly_asr25"] = band.groupby("msoa_code")["term"].sum().reindex(out.index)
    dep = pd.read_csv(stage_dir / "sensitivity" / "deprivation_allocation_msoa.csv",
                      usecols=["allocation", "year", "msoa_code", "daly_per_100k"])
    dep = dep[dep["year"] == YEAR].pivot(index="msoa_code", columns="allocation", values="daly_per_100k")
    if not np.allclose(dep["b0"].reindex(out.index), out["daly_per_100k"], rtol=1e-4, atol=1e-3):
        raise ValueError("the B0 allocation of stage 5 differs from the stage 3b rates")
    out["income_change"] = (dep["deprivation_per_cause"] - dep["b0"]).reindex(out.index)
    return out.reset_index()


def frame(ax, bounds) -> None:
    ax.set_xlim(bounds[0], bounds[2])
    ax.set_ylim(bounds[1], bounds[3])
    ax.set_aspect("equal")
    ax.set_axis_off()


def scale_bar(ax, bounds, length_km: int = 10, left: float = 0.04) -> None:
    """Scale bar with its labels underneath; left places it as a share of the frame width."""
    x0 = bounds[0] + left * (bounds[2] - bounds[0])
    y0 = bounds[1] + 0.06 * (bounds[3] - bounds[1])
    half = length_km * 500.0
    tick = 0.012 * (bounds[3] - bounds[1])
    ax.fill([x0, x0 + half, x0 + half, x0], [y0, y0, y0 + tick, y0 + tick], color="black", lw=0)
    ax.fill([x0 + half, x0 + 2 * half, x0 + 2 * half, x0 + half], [y0, y0, y0 + tick, y0 + tick],
            facecolor="white", edgecolor="black", lw=0.5)
    ax.plot([x0, x0 + 2 * half, x0 + 2 * half, x0, x0], [y0, y0, y0 + tick, y0 + tick, y0], color="black", lw=0.5)
    for frac, label in ((0, "0"), (1, f"{length_km} km")):
        ax.text(x0 + frac * 2 * half, y0 - 0.8 * tick, label, ha="left" if frac else "center", va="top",
                fontsize=7)


def north_arrow(ax, bounds, top: float = 0.96, left: float = 0.06) -> None:
    """Grid north arrow; top and left place its tip as shares of the frame height and width."""
    x = bounds[0] + left * (bounds[2] - bounds[0])
    y1 = bounds[1] + top * (bounds[3] - bounds[1])
    y0 = y1 - 0.10 * (bounds[3] - bounds[1])
    ax.annotate("", xy=(x, y1), xytext=(x, y0), arrowprops={"arrowstyle": "-|>", "lw": 0.8, "color": "black",
                                                           "mutation_scale": 8})
    ax.text(x, y1 + 0.004 * (bounds[3] - bounds[1]), "N", ha="center", va="bottom", fontsize=8, fontweight="bold")


def lat_line(lat: float, lon0: float, lon1: float, to_bng) -> tuple[np.ndarray, np.ndarray]:
    lon = np.linspace(lon0, lon1, 200)
    return to_bng.transform(lon, np.full_like(lon, lat))


def lon_line(lon: float, lat0: float, lat1: float, to_bng) -> tuple[np.ndarray, np.ndarray]:
    lat = np.linspace(lat0, lat1, 200)
    return to_bng.transform(np.full_like(lat, lon), lat)


def study_area(msoa, boro, sites, n_passing, nodes, counts, path: Path) -> dict:
    to_bng = Transformer.from_crs("EPSG:4326", BNG, always_xy=True)
    pad = 2500.0
    xmin, ymin, xmax, ymax = msoa.total_bounds
    xmin, ymin = min(xmin, sites["x"].min()) - pad, min(ymin, sites["y"].min()) - pad
    xmax, ymax = max(xmax, sites["x"].max()) + pad + 4000.0, max(ymax, sites["y"].max()) + pad
    bounds = (xmin, ymin, xmax, ymax)
    fig, ax = plt.subplots(figsize=(TEXT_WIDTH, 4.3))
    fig.subplots_adjust(left=0.0, right=0.74, bottom=0.0, top=1.0)
    msoa.plot(ax=ax, facecolor="#EDEDED", edgecolor="#B5B5B5", linewidth=0.15)
    boro.boundary.plot(ax=ax, color="#333333", linewidth=0.6)
    # CAMS EAC4 nearest-node cells: boundaries halfway between the nodes.
    lats = sorted(nodes["lat"].unique())
    lons = sorted(nodes["lon"].unique())
    lat_edges = [(a + b) / 2 for a, b in zip(lats[:-1], lats[1:])]
    lon_edges = [(a + b) / 2 for a, b in zip(lons[:-1], lons[1:])]
    lat_lo, lat_hi = lats[0] - CAMS_STEP / 2, lats[-1] + CAMS_STEP / 2
    lon_lo, lon_hi = lons[0] - CAMS_STEP / 2, lons[-1] + CAMS_STEP / 2
    cell_style = {"color": "#7A1F5C", "linewidth": 0.9, "linestyle": (0, (4, 2))}
    for lat in lat_edges:
        ax.plot(*lat_line(lat, lon_lo, lon_hi, to_bng), **cell_style)
    for lon in lon_edges:
        ax.plot(*lon_line(lon, lat_lo, lat_hi, to_bng), **cell_style)
    view = box(*bounds)
    cell_handles = []
    for lat in reversed(lats):
        for lon in lons:
            xs, ys = to_bng.transform([lon - CAMS_STEP / 2, lon + CAMS_STEP / 2, lon + CAMS_STEP / 2,
                                       lon - CAMS_STEP / 2], [lat - CAMS_STEP / 2, lat - CAMS_STEP / 2,
                                                              lat + CAMS_STEP / 2, lat + CAMS_STEP / 2])
            part = box(min(xs), min(ys), max(xs), max(ys)).intersection(view)
            n = int(counts.get((lat, lon), 0))
            if part.is_empty or n == 0:
                continue
            ns = "N" if lat >= 0 else "S"
            ew = "E" if lon > 0 else ("W" if lon < 0 else "")
            letter = "ABCDEF"[len(cell_handles)]
            px0, py0, px1, py1 = part.bounds
            right = (px0 + px1) / 2 > (bounds[0] + bounds[2]) / 2
            top = (py0 + py1) / 2 > (bounds[1] + bounds[3]) / 2
            tx = px1 - 600 if right else px0 + 600
            ty = py1 - 600 if top else py0 + 600
            ax.text(tx, ty, letter, ha="right" if right else "left", va="top" if top else "bottom", fontsize=9,
                    fontweight="bold", color="#7A1F5C")
            cell_handles.append(Line2D([], [], linestyle="", marker=f"$\\mathbf{{{letter}}}$", markersize=5.5,
                                       color="#7A1F5C", label=f"Node {abs(lat):.2f}°{ns}, {abs(lon):.2f}°{ew}\n"
                                                              f"{n:,} MSOA centroids"))
    handles = []
    for site_type, (marker, color) in SITE_TYPES.items():
        sub = sites[sites["site_type"] == site_type]
        if sub.empty:
            continue
        ax.scatter(sub["x"], sub["y"], marker=marker, s=16, facecolor=color, edgecolor="black", linewidth=0.4,
                   zorder=5)
        label = "Type not stated" if site_type == "unknown" else site_type
        handles.append(Line2D([], [], marker=marker, linestyle="", markersize=4.5, markerfacecolor=color,
                              markeredgecolor="black", markeredgewidth=0.4, label=f"{label} ({len(sub)})"))
    handles += [Line2D([], [], color="#333333", linewidth=0.6, label="Borough (33)"),
                Line2D([], [], color="#B5B5B5", linewidth=0.6, label="MSOA (1,002)"),
                Line2D([], [], **cell_style, label="CAMS EAC4 cell boundary")] + cell_handles
    ax.legend(handles=handles, loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False,
              title=f"Monitors meeting the\n90% annual rule ({len(sites)})",
              title_fontsize=7, alignment="left", handletextpad=0.4, borderaxespad=0.0)
    frame(ax, bounds)
    scale_bar(ax, bounds, left=0.21)
    north_arrow(ax, bounds, top=0.97, left=0.24)
    fig.savefig(path, metadata=METADATA)
    plt.close(fig)
    return {"monitors_with_coordinates": len(sites), "monitors_passing": n_passing,
            "cams_cells_labelled": len(cell_handles),
            "msoa_per_cell": {f"{k[0]:.2f},{k[1]:.2f}": int(v) for k, v in counts.items()}}


def exposure_maps(msoa, boro, exp, path: Path) -> dict:
    data = msoa.merge(exp, on="msoa_code", how="left", validate="one_to_one")
    if data[["pm25_b1_cams", "pm25_b2"]].isna().any().any():
        raise ValueError("an MSOA has no B1 or B2 value")
    lo = float(np.floor(min(data["pm25_b1_cams"].min(), data["pm25_b2"].min()) * 2) / 2)
    hi = float(np.ceil(max(data["pm25_b1_cams"].max(), data["pm25_b2"].max()) * 2) / 2)
    norm = matplotlib.colors.Normalize(vmin=lo, vmax=hi)
    cmap = matplotlib.colormaps["viridis"]
    fig, axes = plt.subplots(1, 2, figsize=(TEXT_WIDTH, 3.15))
    fig.subplots_adjust(left=0.0, right=1.0, bottom=0.25, top=0.93, wspace=0.03)
    titles = {"pm25_b1_cams": "B1: CAMS EAC4, nearest node, 2023",
              "pm25_b2": "B2: LAEI 2022 × f(2023), 2023"}
    bounds = msoa.total_bounds
    for ax, column in zip(axes, titles):
        data.plot(ax=ax, column=column, cmap=cmap, norm=norm, edgecolor="face", linewidth=0.05)
        boro.boundary.plot(ax=ax, color="white", linewidth=0.4)
        ax.set_title(titles[column], pad=2)
        frame(ax, bounds)
    scale_bar(axes[0], bounds)
    north_arrow(axes[0], bounds)
    cax = fig.add_axes([0.25, 0.16, 0.5, 0.035])
    bar = fig.colorbar(matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="horizontal")
    bar.set_label(f"Annual mean PM$_{{2.5}}$ per MSOA ({UNIT})", labelpad=2)
    bar.outline.set_linewidth(0.5)
    fig.savefig(path, metadata=METADATA)
    plt.close(fig)
    return {"scale": [lo, hi], "b1_distinct": int(data["pm25_b1_cams"].nunique()),
            "b1_range": [float(data["pm25_b1_cams"].min()), float(data["pm25_b1_cams"].max())],
            "b2_range": [float(data["pm25_b2"].min()), float(data["pm25_b2"].max())]}


def daly_map(msoa, boro, rate, path: Path) -> dict:
    data = msoa.merge(rate, on="msoa_code", how="left", validate="one_to_one")
    # Four panels at half the width of a single map, so twice the tolerance gives the same printed detail.
    data["geometry"] = data.geometry.simplify(2 * SIMPLIFY_M, preserve_topology=True)
    if data[["daly_per_100k", "daly_asr25", "income_change"]].isna().any().any():
        raise ValueError("an MSOA has no DALY rate")
    hi = float(np.ceil(data["daly_per_100k"].max() / 50) * 50)
    hi_asr = float(np.ceil(data["daly_asr25"].max() / 50) * 50)
    lim = float(np.ceil(np.percentile(data["income_change"].abs(), 99) / 5) * 5)
    lo_band = float(np.floor(np.nanpercentile(data["band_ratio"], 1) * 2) / 2)
    hi_band = float(np.ceil(np.nanpercentile(data["band_ratio"], 99) * 2) / 2)
    sequential = matplotlib.colormaps["YlOrRd"]
    panels = (
        ("daly_per_100k", "(a) Crude rate, all ages", sequential, matplotlib.colors.Normalize(0, hi),
         "DALYs per 100,000 residents", "neither"),
        ("daly_asr25", "(b) Age-standardized rate, ages 25 and over", sequential,
         matplotlib.colors.Normalize(0, hi_asr), "DALYs per 100,000 (ESP 2013)", "neither"),
        ("income_change", "(c) Change with the Income-adjusted allocation", matplotlib.colormaps["RdBu_r"],
         matplotlib.colors.Normalize(-lim, lim), "Change in DALYs per 100,000 residents", "both"),
        ("band_ratio", "(d) Band width over point estimate", matplotlib.colormaps["viridis"],
         matplotlib.colors.Normalize(lo_band, hi_band), "Width of the band / point estimate", "both"),
    )
    fig, axes = plt.subplots(2, 2, figsize=(TEXT_WIDTH, 6.3))
    fig.subplots_adjust(left=0.0, right=1.0, bottom=0.07, top=0.97, wspace=0.03, hspace=0.32)
    bounds = msoa.total_bounds
    for ax, (column, title, cmap, norm, label, extend) in zip(axes.flat, panels):
        data.plot(ax=ax, column=column, cmap=cmap, norm=norm, edgecolor="face", linewidth=0.05,
                  missing_kwds={"color": "#BBBBBB"})
        boro.boundary.plot(ax=ax, color="#333333", linewidth=0.3)
        ax.set_title(title, pad=2)
        frame(ax, bounds)
        box_ = ax.get_position()
        cax = fig.add_axes([box_.x0 + 0.2 * box_.width, box_.y0 - 0.025, 0.6 * box_.width, 0.014])
        bar = fig.colorbar(matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="horizontal",
                           extend=extend)
        bar.set_label(label, labelpad=1)
        bar.outline.set_linewidth(0.5)
    scale_bar(axes[0, 0], bounds)
    north_arrow(axes[0, 0], bounds)
    fig.savefig(path, metadata=METADATA)
    plt.close(fig)
    q = np.percentile(data["daly_per_100k"], [5, 50, 95])
    qa = np.percentile(data["daly_asr25"], [5, 50, 95])
    qc = np.percentile(data["income_change"], [5, 50, 95])
    ratio = data["band_ratio"].dropna()
    qd = np.percentile(ratio, [5, 50, 95])
    corr = lambda a, b: float(np.corrcoef(data[a], data[b])[0, 1])  # noqa: E731
    return {"scale": [0.0, hi], "p5": float(q[0]), "median": float(q[1]), "p95": float(q[2]),
            "max": float(data["daly_per_100k"].max()),
            "asr25": {"scale": [0.0, hi_asr], "p5": float(qa[0]), "median": float(qa[1]), "p95": float(qa[2]),
                      "corr_b2": corr("daly_asr25", "pm25_b2"), "corr_crude": corr("daly_asr25", "daly_per_100k")},
            "crude_corr_b2": corr("daly_per_100k", "pm25_b2"),
            "income_change": {"scale": [-lim, lim], "p5": float(qc[0]), "median": float(qc[1]), "p95": float(qc[2]),
                              "min": float(data["income_change"].min()), "max": float(data["income_change"].max()),
                              "beyond_scale": int((data["income_change"].abs() > lim).sum())},
            "band_ratio": {"scale": [lo_band, hi_band], "p5": float(qd[0]), "median": float(qd[1]), "p95": float(qd[2]),
                           "max": float(ratio.max()), "no_point_estimate": int(data["band_ratio"].isna().sum()),
                           "beyond_scale": int(((ratio > hi_band) | (ratio < lo_band)).sum()),
                           "corr_b2": float(np.corrcoef(ratio, data.loc[ratio.index, "pm25_b2"])[0, 1])}}


def run(root: Path, stage_dir: Path, out_dir: Path, table_dir: Path | None = None) -> dict:
    """Write the three PDFs to out_dir and return the facts; with table_dir also write the facts and the MSOA table there."""
    out_dir.mkdir(parents=True, exist_ok=True)
    with plt.rc_context(STYLE):
        published = load_msoas(root, stage_dir)
        boro = boroughs(published)
        msoa = simplify(published)
        sites, n_passing = monitors(stage_dir)
        nodes, counts = cams_cells(stage_dir)
        rate = daly_rate(stage_dir)
        facts = {"study_area": study_area(msoa, boro, sites, n_passing, nodes, counts, out_dir / FIGURES[0]),
                 "exposure": exposure_maps(msoa, boro, exposure(stage_dir), out_dir / FIGURES[1]),
                 "daly": daly_map(msoa, boro, rate, out_dir / FIGURES[2])}
    facts["files"] = {name: (out_dir / name).stat().st_size for name in FIGURES}
    if table_dir is not None:
        table_dir.mkdir(parents=True, exist_ok=True)
        (table_dir / FACTS_FILE).write_text(json.dumps(facts, indent=1, sort_keys=True) + "\n", encoding="utf-8")
        rate.sort_values("msoa_code")[list(TABLE_COLUMNS)].to_csv(table_dir / TABLE_FILE, index=False,
                                                                  float_format="%.6f")
    return facts


def main() -> None:
    out_dir = Path(os.environ.get("FIGURE_DIR", FIGURE_DIR))
    table_dir = Path(os.environ.get("STUDY_OUT_DIR", OUT_DIR))
    facts = run(data_dir(), STAGE_DIR, out_dir, table_dir)
    print(f"wrote {', '.join(FIGURES)} to {out_dir} and {FACTS_FILE} and {TABLE_FILE} to {table_dir}")
    for key, value in facts.items():
        print(f"{key}: {value}")


if __name__ == "__main__":
    main()
