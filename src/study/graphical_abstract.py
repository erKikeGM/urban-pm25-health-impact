"""London graphical abstract, 13 cm by 5.2 cm at 600 dpi.

The bars use the two exposure decompositions from the Stage 8B export. The map
uses the 2023 five-cause rates from the figures stage and the study boundaries.
Run make ems-graphical-abstract in the offline study container.
"""
from __future__ import annotations

import json
import os
from pathlib import Path

os.environ.setdefault("SOURCE_DATE_EPOCH", "0")

import matplotlib  # noqa: E402

matplotlib.use("pdf")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from src.study import figures  # noqa: E402
from src.study.population import data_dir  # noqa: E402

REPO = figures.REPO
ANCHORS = REPO / "results/study/robustness/anchors.json"
OUT_DIR = Path(os.environ.get("GA_DIR", REPO / "EMS-Paper" / "submission"))
NAME = "graphical_abstract"
CM = figures.CM
WIDTH_CM, HEIGHT_CM = 13.0, 5.2
PNG_DPI = 600
SIMPLIFY_M = 100.0                    # under 0.05 mm at the printed scale of the map (about 1:2,000,000)
INK, BLUE, TRACK = "#142F40", "#006A78", "#E0EBEE"
# The two statements that the ONS licence for digital boundaries requires with the map.
BOUNDARY_CREDIT = ("Source: Office for National Statistics licensed under the Open Government Licence v.3.0",
                   "Contains OS data \u00a9 Crown copyright and database right 2026")


def mean_shares() -> dict[int, float]:
    """Mean contribution to the change in attributable deaths, averaged over both orders."""
    rows = json.loads(ANCHORS.read_text(encoding="utf-8"))["decomposition"]
    shares = {}
    for year in (2022, 2023):
        row, = [r for r in rows if r["measure"] == "ad" and r["comparison"] == "b1_eac4" and r["year"] == year]
        shares[year] = (row["level_share_pattern_first"] + row["level_share_level_first"]) / 2
    return shares


def map_panel(fig, ax_rect, rate: pd.DataFrame, stage_dir: Path) -> None:
    published = figures.load_msoas(data_dir(), stage_dir)
    boro = figures.boroughs(published)
    msoa = published.assign(geometry=published.geometry.simplify(SIMPLIFY_M, preserve_topology=True))
    data = msoa.merge(rate, on="msoa_code", how="left", validate="one_to_one")
    if data["daly_per_100k"].isna().any():
        raise ValueError("an MSOA has no DALY rate")
    hi = float(np.ceil(data["daly_per_100k"].max() / 50) * 50)
    norm = matplotlib.colors.Normalize(0, hi)
    cmap = matplotlib.colormaps["YlOrRd"]
    ax = fig.add_axes(ax_rect)
    data.plot(ax=ax, column="daly_per_100k", cmap=cmap, norm=norm, edgecolor="face", linewidth=0.05)
    boro.boundary.plot(ax=ax, color="#333333", linewidth=0.25)
    figures.frame(ax, msoa.total_bounds)
    cax = fig.add_axes([0.68, 0.122, 0.27, 0.035])
    bar = fig.colorbar(matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="horizontal",
                       ticks=np.arange(0, hi + 1, 50))
    bar.outline.set_linewidth(0.4)
    cax.tick_params(length=2, width=0.4, labelsize=8, pad=2)


def run(out_dir: Path = OUT_DIR, stage_dir: Path = figures.STAGE_DIR) -> dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    rate = pd.read_csv(stage_dir / "figures" / figures.TABLE_FILE, usecols=["msoa_code", "daly_per_100k"])
    shares = mean_shares()
    with plt.rc_context(figures.STYLE):
        fig = plt.figure(figsize=(WIDTH_CM * CM, HEIGHT_CM * CM))
        fig.text(0.025, 0.89, "Mean PM$_{2.5}$ drove the gap in estimated deaths in 2023",
                 color=INK, fontsize=11.3, weight="bold")
        fig.text(0.025, 0.78, "London  /  Five causes  /  Monitor-scaled inventory vs. global reanalysis",
                 color=INK, fontsize=9)
        fig.text(0.025, 0.63, "Share explained by mean exposure", fontsize=9.4, weight="bold", color=INK)
        ax = fig.add_axes([0.128, 0.265, 0.455, 0.32])
        ax.set(xlim=(0, 1), ylim=(-0.5, 1.5))
        ax.axis("off")
        for y, (year, value) in enumerate(shares.items()):
            ax.text(-0.05, y, str(year), fontsize=9.5, ha="right", va="center", color=INK)
            ax.barh(y, 1, height=0.75, color=TRACK)
            ax.barh(y, value, height=0.75, color=BLUE)
            ax.text(0.04, y, f"{value:.1%}", va="center", color="white", fontsize=9.5, weight="bold")
        fig.text(0.025, 0.178, "Bars average both decomposition orders.", color=INK, fontsize=8.5)
        fig.text(0.025, 0.098, "The remainder reflects spatial pattern.", color=INK, fontsize=8.5)
        for y, line in zip((0.051, 0.016), BOUNDARY_CREDIT):
            fig.text(0.025, y, line, color=INK, fontsize=4.6)
        fig.text(0.815, 0.63, "2023 DALYs per 100,000", fontsize=8.6, ha="center", weight="bold", color=INK)
        map_panel(fig, [0.65, 0.185, 0.33, 0.405], rate, stage_dir)
        fig.savefig(out_dir / f"{NAME}.pdf", metadata=figures.METADATA)
        fig.savefig(out_dir / f"{NAME}.png", dpi=PNG_DPI, metadata={"Software": None})
        plt.close(fig)
    return {"mean_shares": shares, "map_msoas": len(rate), "map_max": float(rate["daly_per_100k"].max())}


def main() -> None:
    facts = run()
    print(f"wrote {NAME}.pdf and {NAME}.png to {OUT_DIR} ({WIDTH_CM} x {HEIGHT_CM} cm, PNG at {PNG_DPI} dpi)")
    for key, value in facts.items():
        print(f"{key}: {value}")


if __name__ == "__main__":
    main()
