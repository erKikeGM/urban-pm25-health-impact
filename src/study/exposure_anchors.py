"""Stage 8b of the DALY study: the level and pattern decomposition of the exposure fields, its plain-Python check,
the exposure anchors of the year factor and the classification of the monitor comparisons.

Run in the study container with `make study-anchors`. Reads the outputs of stages 1 to 6 under the stage directory
(DALY_STUDY_DIR, default data/processed/study) and the OHID Fingertips 93867 file from DALY_DATA_DIR. Writes
data/processed/study/anchors/ (git-ignored), docs/STUDY_STAGE8B_ANCHORS.md and results/study/robustness/anchors.json.
No network; the stage 3 draws (seed 20263, 10,000 draws) are reused.

1. Decomposition. For a field A (B1 from CAMS EAC4 in 2022 to 2025, the CAMS European reanalysis in 2023) and B2 of
   the same year, the change B2 - A of the five-cause AD and DALYs is split into a level part and a pattern part in
   both orders, as stage 5 does: pattern first (A -> the B2 pattern at the London mean of A -> B2) and level first
   (A -> the A pattern at the London mean of B2 -> B2). A third path through the uniform fields (A -> A's mean
   everywhere -> B2's mean everywhere -> B2) separates removing the A pattern from adding the B2 pattern. London means
   use the ONS mid-2022 MSOA population. Components are computed from unrounded points.
2. The same decomposition recomputed by src/study/robustness_plain.py (standard library only).
3. Anchors: the 2023 and 2024 estimates and the level share of the change from B1 under every London level of the
   LAEI pattern the stage outputs hold: the monitor year factor (primary) and its six variants (stage 2b-2
   year_factors.csv), the OHID 93867 London value, the OHID borough values (stage 5 variants ii and iii) and the CAMS
   ratio (variant iv).
4. Classification of every monitor comparison of the study as independent evidence or consistency check, with the
   reason recorded in the repository.
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
import pandas as pd

from src.study import robustness_common as R
from src.study import robustness_plain as P
from src.study import sensitivity as S
from src.study.population import data_dir

NAME = "anchors"
DOC_PATH = R.REPO / "docs" / "STUDY_STAGE8B_ANCHORS.md"
B1_YEARS = (2022, 2023, 2024, 2025)
EUROPE_YEAR = 2023
ANCHOR_YEARS = (2023, 2024)
CONFIGS = ("a", "b2_pattern_at_a_level", "a_pattern_at_b2_level", "a_uniform", "b2_uniform", "b2")

CLASSIFICATION = [
    {"comparison": "LAEI 2022 (nearest point and bilinear) against the 2022 monitor annual means, 21 sites and the 8 "
                   "background sites (stage 2b-2; paper Table 4)",
     "class": "consistency check",
     "reason": "The LAEI uses monitoring data in its construction: the LAEI 2022 Methodology Report, as summarised in "
               "docs/STUDY_STAGE2B2_EXPOSURE.md, adjusts cooking organic aerosol emissions until the dispersion model "
               "agrees with measured concentrations and derives the wood-burning contribution from aethalometer "
               "measurements; the dataset inventory (docs/technical_notes/london_study_notes.tex) records 'uses "
               "monitoring data in its construction'. Which LAQN or AURN PM2.5 monitors, if any, were used to adjust "
               "or check the PM2.5 maps is not established (the documents do not list them).",
     "source": "docs/STUDY_STAGE2B2_EXPOSURE.md (Inputs); EMS-Paper/main.tex Sections 3.3 and 4.1"},
    {"comparison": "Residual SD of LAEI at the monitors (1.88 from 21 sites, 1.14 from 8 background sites) used as "
                   "the exposure-error model of the burden (stages 3 and 5)",
     "class": "consistency check",
     "reason": "Same monitors and same non-independent LAEI comparison as above; the error model is an assumption "
               "calibrated on it, not a validation. 12 of the 21 sites are Roadside or Kerbside.",
     "source": "docs/STUDY_STAGE3_ATTRIBUTABLE.md; src/study/burden.py docstring"},
    {"comparison": "Year factor f(y) from the Urban Background and Suburban monitors, and B2 of years other than 2022 "
                   "against the monitors of those years",
     "class": "consistency check",
     "reason": "f(y) is computed from the monitors themselves (5 to 8 per year), so B2 of year y reproduces the mean "
               "change at those monitors by construction; the background sites behind f(y) are also among the 21 "
               "sites behind the error model. No comparison of B2 with monitors outside 2022 is independent of f(y).",
     "source": "src/study/temporal_b2.py; docs/STUDY_STAGE2B2_EXPOSURE.md (Year factors)"},
    {"comparison": "CAMS EAC4 (B1) against the merged monitors, annual 2019 to 2025 (155 monitor-years), by site type "
                   "and daily (stages 2a and 2b-1; paper Table 4)",
     "class": "independent evidence (provisional)",
     "reason": "No monitor data enter B1 in this pipeline. Whether EAC4 assimilates London surface PM2.5 observations "
               "is not established from the repository: its provenance record "
               "(data/metadata/provenance/cams_eac4_reanalysis.planned.json) and the inventory describe it only as a "
               "reanalysis with 0.75 degree cells, and the provider's assimilation inputs are not recorded here.",
     "source": "docs/STUDY_STAGE2A_EXPOSURE_INPUTS.md; docs/STUDY_STAGE2B1_MONITORS.md"},
    {"comparison": "CAMS European air quality reanalysis (0.1 degree, 2023) against the 28 monitors passing the 90 "
                   "percent rule in 2023 (stage 6)",
     "class": "consistency check",
     "reason": "The dataset inventory records that the European reanalysis 'assimilates surface observations', and "
               "the paper states that the monitors are not an independent reference for it. Whether the London "
               "LAQN and AURN sites of the comparison are among the assimilated stations is not established.",
     "source": "docs/technical_notes/london_study_notes.tex (inventory); EMS-Paper/main.tex Section 4.1"},
    {"comparison": "Monitor year factor against the OHID 93867 London and borough values and the CAMS ratio "
                   "(stage 5 A; paper Section 4.6)",
     "class": "consistency check",
     "reason": "Two other model series, not observations: OHID 93867 is the Defra Pollution Climate Mapping (PCM) "
               "1 km background concentration, population weighted (docs/OHID_FINGERTIPS_PM25_STRUCTURE.md); "
               "whether PCM is calibrated to the AURN monitors used here is not established from the repository. The "
               "CAMS ratio comes from EAC4 (see above). Agreement or disagreement is informative about the level but "
               "is not a validation of f(y).",
     "source": "docs/STUDY_STAGE5_SENSITIVITY.md; docs/OHID_FINGERTIPS_PM25_STRUCTURE.md"},
    {"comparison": "OHID PHOF D01 and Dajnak et al. 2021 London burden figures against the study's formulas applied to "
                   "its own deaths and exposure (stage 5 E)",
     "class": "consistency check",
     "reason": "Definitional reconstruction of published model estimates, no observation of the burden; London has "
               "no independent local DALYs (paper Section 3.8).",
     "source": "docs/STUDY_STAGE5_SENSITIVITY.md (E)"},
    {"comparison": "LAEI 2022 Summary Note statement (2022 exposure 24 percent lower than 2019) against f(2019)",
     "class": "consistency check",
     "reason": "A statement of the inventory's own model runs (LAEI 2019 and 2022), not a measurement; it conflicts "
               "with f(2019).",
     "source": "docs/STUDY_STAGE2B2_EXPOSURE.md (Year factors); EMS-Paper/main.tex Section 5.2"},
]


def fields_for(ctx: dict, sdir: Path) -> dict:
    """(comparison, year) -> field A for the decomposition."""
    out = {("b1_eac4", y): ctx["conc"][(y, "pm25_b1_cams")] for y in B1_YEARS}
    eu = pd.read_csv(sdir / "cams_europe_b1" / "exposure_cams_europe_msoa_2023.csv").set_index("msoa_code")
    out[("cams_europe", EUROPE_YEAR)] = eu["pm25_nearest"].reindex(ctx["msoas"]).to_numpy(dtype=float)
    return out


def configs(a: np.ndarray, b: np.ndarray, w: np.ndarray) -> dict:
    ma, mb = S.wmean(a, w), S.wmean(b, w)
    return {"a": a, "b2_pattern_at_a_level": S.level_scaled(b, w, ma), "a_pattern_at_b2_level": S.level_scaled(a, w, mb),
            "a_uniform": np.full(len(a), ma), "b2_uniform": np.full(len(a), mb), "b2": b}


def split(points: dict) -> dict:
    """Both orders and the uniform path for one measure, from the config points."""
    g = points
    total = g["b2"] - g["a"]
    out = {"a": g["a"], "b2": g["b2"], "total_change": total,
           "pattern_first_pattern": g["b2_pattern_at_a_level"] - g["a"],
           "pattern_first_level": g["b2"] - g["b2_pattern_at_a_level"],
           "level_first_level": g["a_pattern_at_b2_level"] - g["a"],
           "level_first_pattern": g["b2"] - g["a_pattern_at_b2_level"],
           "uniform_remove_a_pattern": g["a_uniform"] - g["a"], "uniform_level": g["b2_uniform"] - g["a_uniform"],
           "uniform_add_b2_pattern": g["b2"] - g["b2_uniform"]}
    out["level_share_pattern_first"] = out["pattern_first_level"] / total if total else float("nan")
    out["level_share_level_first"] = out["level_first_level"] / total if total else float("nan")
    out["level_share_uniform_path"] = out["uniform_level"] / total if total else float("nan")
    out["order_difference_level"] = out["level_first_level"] - out["pattern_first_level"]
    out["order_difference_share_points"] = 100 * (out["level_share_level_first"] - out["level_share_pattern_first"])
    return out


def decompose(ctx: dict, a: np.ndarray, b: np.ndarray, year: int, cache: dict | None = None) -> tuple[dict, dict]:
    """Config rows (London point and band) and the split per measure."""
    rows = {}
    for name, x in configs(a, b, ctx["weights"]).items():
        key = (year, np.asarray(x, dtype=float).tobytes())
        if cache is not None and key in cache:
            rows[name] = cache[key]
            continue
        res = R.five(x, year, ctx["primary"], ctx, ctx["draws"])["london"]
        rows[name] = {"london_mean": S.wmean(x, ctx["weights"]), "distinct": int(np.unique(np.round(x, 9)).size),
                      **res}
        if cache is not None:
            cache[key] = rows[name]
    return rows, {m: split({c: rows[c][f"{m}_point"] for c in CONFIGS}) for m in ("ad", "daly")}


def run(root: Path, sdir: Path) -> dict:
    t0 = time.time()
    out_dir = sdir / NAME
    out_dir.mkdir(parents=True, exist_ok=True)
    ctx = R.context(root, sdir)
    w = ctx["weights"]
    checks = {"engine": R.engine_guard(ctx)}
    # 1. Decomposition.
    cfg_rows, dec_rows, dec = [], [], {}
    for (comp, year), a in fields_for(ctx, sdir).items():
        b = ctx["conc"][(year, "pm25_b2")]
        rows, sp = decompose(ctx, a, b, year)
        for name, r in rows.items():
            cfg_rows.append({"comparison": comp, "year": year, "config": name, **r})
        for m, d in sp.items():
            dec_rows.append({"comparison": comp, "year": year, "measure": m,
                             "london_mean_a": rows["a"]["london_mean"], "london_mean_b2": rows["b2"]["london_mean"],
                             **d})
        dec[f"{comp}|{year}"] = sp
    cfg = pd.DataFrame(cfg_rows)
    decomposition = pd.DataFrame(dec_rows)
    checks["reproduction"] = reproduce(cfg, sdir)
    # 2. Plain-Python check.
    pb = P.PlainBurden(sdir)
    plain, worst = {}, 0.0
    europe = dict(zip(ctx["msoas"], fields_for(ctx, sdir)[("cams_europe", EUROPE_YEAR)].tolist()))
    for (comp, year) in [("b1_eac4", y) for y in B1_YEARS] + [("cams_europe", EUROPE_YEAR)]:
        p = P.b1_b2_decomposition(pb, sdir, year, other=europe if comp == "cams_europe" else None)
        plain[f"{comp}|{year}"] = p
        for m in ("ad", "daly"):
            mine = dec[f"{comp}|{year}"][m]
            for k_plain, k_mine in (("total", "total_change"), ("pattern_first_pattern", "pattern_first_pattern"),
                                    ("pattern_first_level", "pattern_first_level"),
                                    ("level_first_level", "level_first_level"),
                                    ("level_first_pattern", "level_first_pattern"),
                                    ("level_share_pattern_first", "level_share_pattern_first"),
                                    ("level_share_level_first", "level_share_level_first")):
                worst = max(worst, abs(p[m][k_plain] - mine[k_mine]))
    checks["plain_python_decomposition_max_abs_diff"] = worst
    # Year-factor reading.
    yf = ctx["up"]["year_factors"]
    main = yf[yf["variant"] == "main"].set_index("year")
    meaning = {}
    for year in B1_YEARS:
        d = dec[f"b1_eac4|{year}"]
        meaning[str(year)] = {"f_monitor": float(main.loc[year, "f_ratio"]), "f_cams": float(main.loc[year, "f_cams"]),
                              "london_b1": float(decomposition[(decomposition["comparison"] == "b1_eac4")
                                                               & (decomposition["year"] == year)]["london_mean_a"].iloc[0]),
                              "london_b2": float(decomposition[(decomposition["comparison"] == "b1_eac4")
                                                               & (decomposition["year"] == year)]["london_mean_b2"].iloc[0]),
                              **{f"{m}_{k}": d[m][k] for m in ("ad", "daly") for k in
                                 ("total_change", "pattern_first_level", "pattern_first_pattern", "level_first_level",
                                  "level_first_pattern", "level_share_pattern_first", "level_share_level_first")}}
        meaning[str(year)]["mean_gap"] = meaning[str(year)]["london_b2"] - meaning[str(year)]["london_b1"]
        meaning[str(year)]["ad_level_per_ug"] = (meaning[str(year)]["ad_pattern_first_level"]
                                                 / meaning[str(year)]["mean_gap"])
    # 3. Anchors.
    ohid = S.load_ohid(root, "concentration")
    fields, _, a_facts = S.year_factor_exposures(ctx, ohid)
    laei = ctx["conc"][(2022, "laei_popweighted_2022")]
    anchor_rows = []
    cache = {}
    for year in ANCHOR_YEARS:
        b1 = ctx["conc"][(year, "pm25_b1_cams")]
        anchors = {"monitor_main": fields[("primary", year)]}
        for r in yf[(yf["year"] == year) & (yf["variant"] != "main")].itertuples():
            if pd.notna(r.f_ratio):
                anchors[f"monitor_{r.variant}"] = laei * float(r.f_ratio)
        for v in ("ohid_level", "ohid_borough", "cams"):
            if (v, year) in fields:
                anchors[{"cams": "cams_ratio"}.get(v, v)] = fields[(v, year)]
        for name, x in anchors.items():
            rows, sp = decompose(ctx, b1, x, year, cache)
            r = rows["b2"]
            anchor_rows.append({"year": year, "anchor": name, "london_mean": r["london_mean"],
                                **{f"{m}_{s}": r[f"{m}_{s}"] for m in ("ad", "daly")
                                   for s in ("point", "p2_5", "p50", "p97_5")},
                                **{f"{m}_{k}": sp[m][k] for m in ("ad", "daly") for k in
                                   ("total_change", "level_share_pattern_first", "level_share_level_first",
                                    "pattern_first_pattern", "level_first_pattern")}})
    anchors_t = pd.DataFrame(anchor_rows)
    checks["anchors"] = {"vs_stage5_year_factor_max_abs_diff": anchor_check(anchors_t, sdir),
                         "ohid_facts": {k: a_facts[k] for k in ("laei_london_mean", "f_monitor", "f_cams")}}
    checks["seconds"] = time.time() - t0
    R.write_csv(cfg, out_dir / "decomposition_configs.csv")
    R.write_csv(decomposition, out_dir / "decomposition.csv")
    R.write_csv(anchors_t, out_dir / "anchors.csv")
    R.write_csv(pd.DataFrame(CLASSIFICATION), out_dir / "monitor_comparisons.csv")
    R.write_json(out_dir / "decomposition.json", {"decomposition": decomposition.to_dict("records"),
                                                  "plain_python": plain})
    result = {"stage": "8b", "seeds": {"monte_carlo": R.burden.SEED, "draws": R.burden.N_DRAWS},
              "decomposition": decomposition.to_dict("records"), "year_factor_meaning": meaning,
              "anchors": anchors_t.to_dict("records"), "monitor_comparisons": CLASSIFICATION, "checks": checks}
    R.write_json(out_dir / "checks.json", checks)
    R.write_json(R.RESULTS_DIR / f"{NAME}.json", result)
    DOC_PATH.write_text(render(decomposition, cfg, meaning, anchors_t, checks))
    return result


def reproduce(cfg: pd.DataFrame, sdir: Path) -> dict:
    """Config rows against stage 5 (B1, 2022 and 2023) and stage 6 (European reanalysis, 2023)."""
    names = {"a": "b1", "b2_pattern_at_a_level": "b1_level_laei_pattern", "a_pattern_at_b2_level": "b1_pattern_b2_level",
             "a_uniform": "b1_level_uniform", "b2_uniform": "b2_level_uniform", "b2": "b2"}
    cols = ["ad_point", "ad_p2_5", "ad_p97_5", "daly_point", "daly_p2_5", "daly_p97_5"]
    s5 = pd.read_csv(sdir / "sensitivity" / "level_pattern_london.csv").set_index(["year", "config"])
    s6 = pd.read_csv(sdir / "cams_europe_b1" / "level_pattern_london_2023.csv")
    s6 = s6[s6["field"] == "cams_europe"].set_index("config")
    d5 = d6 = 0.0
    for r in cfg.itertuples():
        for c in cols:
            if r.comparison == "b1_eac4" and (r.year, names[r.config]) in s5.index:
                d5 = max(d5, abs(getattr(r, c) - s5.loc[(r.year, names[r.config]), c]))
            if r.comparison == "cams_europe":
                d6 = max(d6, abs(getattr(r, c) - s6.loc[names[r.config], c]))
    return {"stage5_level_pattern_max_abs_diff": d5, "stage6_level_pattern_max_abs_diff": d6,
            "note": "stage outputs hold 6 decimals"}


def anchor_check(anchors_t: pd.DataFrame, sdir: Path) -> float:
    s5 = pd.read_csv(sdir / "sensitivity" / "year_factor_london.csv").set_index(["variant", "year"])
    names = {"monitor_main": "primary", "ohid_level": "ohid_level", "ohid_borough": "ohid_borough", "cams_ratio": "cams"}
    worst = 0.0
    for r in anchors_t.itertuples():
        if r.anchor in names:
            for c in ("ad_point", "ad_p2_5", "ad_p97_5", "daly_point"):
                worst = max(worst, abs(getattr(r, c) - s5.loc[(names[r.anchor], r.year), c]))
    return worst


LABELS = {"b1_eac4": "B1 (CAMS EAC4) to B2", "cams_europe": "European reanalysis to B2"}
ANCHOR_LABELS = {"monitor_main": "Monitor f(y), primary", "monitor_ub_suburban_no_fallback": "Monitor f(y), UB and Suburban, no fallback",
                 "monitor_aurn_core": "Monitor f(y), AURN core sites", "monitor_fixed_panel": "Monitor f(y), fixed panel",
                 "monitor_all_types": "Monitor f(y), all site types", "monitor_rule_75": "Monitor f(y), 75 percent rule",
                 "monitor_screening_S2": "Monitor f(y), screening S2", "ohid_level": "OHID 93867 London value",
                 "ohid_borough": "OHID 93867 borough values", "cams_ratio": "CAMS ratio f_CAMS(y)"}


def render(dec: pd.DataFrame, cfg: pd.DataFrame, meaning: dict, anchors_t: pd.DataFrame, checks: dict) -> str:
    n0, n1, f2, f3 = R.n0, R.f1, R.f2, R.f3
    lines = [
        "# Study stage 8b: level and pattern decomposition, exposure anchors and monitor comparisons",
        "",
        "This file is written by `make study-anchors` (`python -m src.study.exposure_anchors` in the study container, no",
        "network). Do not edit it by hand. Outputs: `data/processed/study/anchors/` (`decomposition.csv` and",
        "`decomposition.json` with all digits, `decomposition_configs.csv`, `anchors.csv`, `monitor_comparisons.csv`,",
        "`checks.json`) and `results/study/robustness/anchors.json`. Five causes, primary specification, 10,000 draws",
        "(seed 20263). Components are computed before rounding; the tables below round them for display.",
        "",
        "## Guards",
        "",
        f"- Burden engine against stage 5's five_causes: max abs diff {checks['engine']['engine_vs_stage5_max_abs_diff']:.1e}.",
        f"- Configs against stage 5 (B1, 2022 and 2023) and stage 6 (European reanalysis): max abs diff "
        f"{checks['reproduction']['stage5_level_pattern_max_abs_diff']:.1e} and {checks['reproduction']['stage6_level_pattern_max_abs_diff']:.1e} "
        "(stage outputs hold 6 decimals).",
        f"- Plain-Python recomputation of every component and share (src/study/robustness_plain.py, standard library "
        f"only): max abs diff {checks['plain_python_decomposition_max_abs_diff']:.1e}.",
        f"- Anchor rows against stage 5 year_factor_london.csv: max abs diff {checks['anchors']['vs_stage5_year_factor_max_abs_diff']:.1e}.",
        "",
        "## 1. Decomposition of the change to B2",
        "",
        "Pattern first: A, then the B2 pattern at the London mean of A, then B2. Level first: A, then the A pattern at the",
        "London mean of B2, then B2. Uniform path: A, A's London mean everywhere, B2's London mean everywhere, B2.",
        "",
    ]
    rows = []
    for r in dec.itertuples():
        rows.append([LABELS[r.comparison], str(r.year), "deaths" if r.measure == "ad" else "DALYs", n0(r.a), n0(r.b2),
                     n1(r.total_change), f"{n1(r.pattern_first_level)} / {n1(r.pattern_first_pattern)}",
                     f"{n1(r.level_first_level)} / {n1(r.level_first_pattern)}",
                     f"{100 * r.level_share_pattern_first:.1f}", f"{100 * r.level_share_level_first:.1f}",
                     f"{r.order_difference_share_points:.2f}", f"{100 * r.level_share_uniform_path:.1f}"])
    lines += R.md_table(["Change", "Year", "Measure", "A", "B2", "Total", "Pattern first: level / pattern",
                         "Level first: level / pattern", "Level share, pattern first (%)",
                         "Level share, level first (%)", "Difference of the orders (points)",
                         "Level share, uniform path (%)"], rows)
    lines += ["", "London means (ug/m3): " + "; ".join(
        f"{LABELS[c]} {y}: {f2(p['london_mean_a'].iloc[0])} to {f2(p['london_mean_b2'].iloc[0])}"
        for (c, y), p in dec[dec['measure'] == 'ad'].groupby(['comparison', 'year'])) + ".", ""]
    lines += ["## 2. What the year factor does to the split", ""]
    m = meaning
    lines += R.md_table(["Year", "f(y)", "f_CAMS(y)", "B1 London", "B2 London", "Gap B2 - B1", "AD level (pattern first)",
                         "AD pattern (pattern first)", "AD level per ug/m3", "Level share of AD (two orders, %)"],
                        [[y, f3(v["f_monitor"]), f3(v["f_cams"]), f2(v["london_b1"]), f2(v["london_b2"]),
                          f2(v["mean_gap"]), n1(v["ad_pattern_first_level"]), n1(v["ad_pattern_first_pattern"]),
                          n1(v["ad_level_per_ug"]),
                          f"{100 * v['ad_level_share_pattern_first']:.1f} / {100 * v['ad_level_share_level_first']:.1f}"]
                         for y, v in m.items()])
    lines += ["",
              "The pattern part (the LAEI pattern in place of the EAC4 pattern at a fixed London mean) is about the same in",
              "every year, because the two patterns do not change between years: B1's three values move together and B2 is",
              "L(m) times one number. The level part is the London-mean gap times roughly a constant number of deaths per",
              "ug/m3. In 2022 f(2022) = 1 by construction, so B2's level is the LAEI 2022 level, which differs from the",
              "EAC4 level by a tenth of a ug/m3; the level and pattern parts are then of the same size and the split is",
              "about half and half. In 2023 and 2024 f(y) lowers the B2 level while the CAMS ratio does not, the gap grows",
              "to over 1.5 ug/m3, and the level part dominates. The level share is therefore a property of the year factor,",
              "not of the spatial detail of the LAEI surface.", ""]
    lines += ["## 3. Exposure anchors, 2023 and 2024", "",
              "Each row sets the London level of the LAEI pattern another way (the OHID borough row also changes the",
              "pattern between boroughs). The level share is that of the change from B1 to the anchored field.", ""]
    lines += R.md_table(["Year", "Anchor", "London mean", "AD", "DALY", "Change from B1 (AD)",
                         "Level share of AD (pattern first / level first, %)", "Level share of DALY (%)"],
                        [[str(r.year), ANCHOR_LABELS.get(r.anchor, r.anchor), f2(r.london_mean),
                          f"{n0(r.ad_point)} ({n0(r.ad_p2_5)} to {n0(r.ad_p97_5)})",
                          f"{n0(r.daly_point)} ({n0(r.daly_p2_5)} to {n0(r.daly_p97_5)})", n1(r.ad_total_change),
                          f"{100 * r.ad_level_share_pattern_first:.1f} / {100 * r.ad_level_share_level_first:.1f}",
                          f"{100 * r.daly_level_share_pattern_first:.1f} / {100 * r.daly_level_share_level_first:.1f}"]
                         for r in anchors_t.itertuples()])
    for year in ANCHOR_YEARS:
        p = anchors_t[anchors_t["year"] == year]
        lines.append("")
        lines.append(f"{year}: AD from {n0(p['ad_point'].min())} to {n0(p['ad_point'].max())} across the anchors "
                     f"(primary {n0(p[p['anchor'] == 'monitor_main']['ad_point'].iloc[0])}); the seven monitor variants "
                     f"alone give {n0(p[p['anchor'].str.startswith('monitor')]['ad_point'].min())} to "
                     f"{n0(p[p['anchor'].str.startswith('monitor')]['ad_point'].max())}.")
    lines += ["", "## 4. Monitor comparisons: independent evidence or consistency check", ""]
    lines += R.md_table(["Comparison", "Class", "Reason", "Source in the repository"],
                        [[c["comparison"], c["class"], c["reason"], c["source"]] for c in CLASSIFICATION])
    lines += ["", f"Runtime {checks['seconds']:.0f} s.", ""]
    return "\n".join(lines)


def main() -> None:
    res = run(data_dir(), R.stage_dir())
    print(json.dumps(R.clean(res["year_factor_meaning"]), indent=1))


if __name__ == "__main__":
    main()
