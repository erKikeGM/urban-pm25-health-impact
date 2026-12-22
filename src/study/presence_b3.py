"""Stage 4b of the DALY study: baseline B3, a census-based commuting presence proxy of PM2.5 exposure, scored against
the observed, rounded MSOA death counts together with B0, B1 and B2 with the stage 4 machinery.

Run in the study container with `make study-presence`. Reads ODWP01EW_MSOA.csv inside
ons_census2021_odwp01ew/odwp01ew.zip under DALY_DATA_DIR (read with zipfile, never extracted), the IoD 2025 and the ONS
lookup (src/study/deprivation.py), the stage 1 and 2b-2 outputs under data/processed/study/ of the same checkout and
config/study/burden_parameters.csv. Writes tidy outputs under data/processed/study/evaluation_b3/ (ignored by git) and
the committed summary docs/STUDY_STAGE4B_PRESENCE.md. No network; deterministic (sorted rows, fixed float format,
fixed seeds, the same seeds as stage 4).

B3. For a London residence MSOA m: n_m is every resident aged 16+ in ODWP01EW (all indicators), T(m, j) the residents
of m with indicator 3 (working in the UK, not at or from home) and a workplace in London MSOA j (j = m included),
c_m = sum_j T(m, j) / n_m. A share f of the person-time of these commuters is spent at the workplace MSOA, the rest at
home; everyone else (not in employment, at or from home or no fixed place, offshore or abroad, workplace outside
London) is at the residence MSOA all the time. With C the residence field:
    C3(m) = (1 - f c_m) C(m) + f sum_j T(m, j) C(j) / n_m.
C3 is used for the age bands 25 to 64 and C for the other bands (sensitivity: C3 for every band). The models are the
stage 4 models (src/study/evaluation.py) with a band-specific exposure: the weight of a cell is RR(x)^k with x = C3 or
C by band, normalised over the other MSOAs of the borough and band.
"""
from __future__ import annotations

import csv
import dataclasses
import hashlib
import io
import json
import math
import os
import time
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from src.study import deprivation, evaluation as E, likelihood as L, population, risk
from src.study.attributable import write_csv
from src.study.baseline import md_table
from src.study.population import data_dir

REPO = Path(__file__).resolve().parents[2]
STAGE_DIR = E.STAGE_DIR
OUT_DIR = STAGE_DIR / "evaluation_b3"
STAGE4_DIR = STAGE_DIR / "evaluation"
DOC_PATH = REPO / "docs" / "STUDY_STAGE4B_PRESENCE.md"
ODWP_ZIP = "ons_census2021_odwp01ew/odwp01ew.zip"
ODWP_MEMBER = "ODWP01EW_MSOA.csv"
ODWP_HEADER = ["Middle layer Super Output Areas code", "Middle layer Super Output Areas label", "MSOA of workplace code",
               "MSOA of workplace label", "Place of work indicator (4 categories) code",
               "Place of work indicator (4 categories) label", "Count"]
F_PRIMARY = 8.0 / 24.0 * 5.0 / 7.0
F_SENS = [0.12, 0.30, 0.50]
COMMUTE_SCALE = 1.45
WORK_AGES = (25, 65)  # C3 for bands whose lower age is in [25, 65)
OFFSHORE, ABROAD = "888888888", "999999999"
# London totals from ODWP01EW_MSOA.csv in docs/CENSUS2021_PRESENCE_STRUCTURE.md.
STRUCTURE_TOTALS = {"residents_16_plus": 7_104_006, "not_in_employment": 2_743_906, "in_employment": 4_360_100,
                    "home_or_no_fixed_place": 2_436_674, "offshore_or_abroad": 15_320, "offshore": 2_095,
                    "abroad": 13_225, "travel_uk_workplace": 1_908_106, "workplace_london_msoa": 1_732_803,
                    "workplace_same_msoa": 70_729, "workplace_uk_outside_london": 175_303,
                    "outside_london_all": 190_623, "london_workplace_any_residence": 2_074_749,
                    "london_workplace_resident_outside": 341_946}
CATEGORIES = ["residents_16_plus", "not_in_employment", "home_or_no_fixed_place", "offshore", "abroad",
              "workplace_london_msoa", "workplace_same_msoa", "workplace_uk_outside_london"]
FIELDS = {"b2": "pm25_b2", "b1": "pm25_b1_cams"}
FIELD_LABELS = {"b2": "B2 (LAEI x year factor)", "b1": "B1 (CAMS EAC4)"}
POWER_N = E.SIM_N


# ---------- census flows ----------

@dataclasses.dataclass
class Flows:
    """London residence MSOAs (in the order of `msoas`): n (all residents 16+), T (indicator-3 commuters to each
    London MSOA), per-MSOA category counts, the residence labels and the London totals."""
    n: np.ndarray
    T: np.ndarray
    per_msoa: pd.DataFrame
    totals: dict


def read_odwp(path: Path) -> pd.DataFrame:
    """ODWP01EW_MSOA.csv from the zip: residence, residence_label, workplace, indicator, persons."""
    with zipfile.ZipFile(path) as zf, zf.open(ODWP_MEMBER) as handle:
        frame = pd.read_csv(handle, dtype=str, keep_default_na=False)
    if list(frame.columns) != ODWP_HEADER:
        raise ValueError(f"unexpected ODWP01EW header: {list(frame.columns)}")
    out = pd.DataFrame({"residence": frame[ODWP_HEADER[0]], "residence_label": frame[ODWP_HEADER[1]],
                        "workplace": frame[ODWP_HEADER[2]], "indicator": frame[ODWP_HEADER[4]].astype(int),
                        "persons": frame[ODWP_HEADER[6]].astype(np.int64)})
    if not set(out["indicator"].unique()) <= {-8, 1, 2, 3}:
        raise ValueError("unexpected place of work indicator")
    return out


def flow_tables(odwp: pd.DataFrame, msoas: list[str]) -> Flows:
    """Per London residence MSOA: the category counts, n and the London flow matrix T (indicator 3)."""
    idx = {m: i for i, m in enumerate(msoas)}
    nm = len(msoas)
    res = odwp[odwp["residence"].isin(idx)]
    if res["residence"].nunique() != nm:
        raise ValueError("a London MSOA has no ODWP01EW residence row")
    ri = res["residence"].map(idx).to_numpy(dtype=int)
    wi = res["workplace"].map(idx)
    work_london = wi.notna().to_numpy()
    ind = res["indicator"].to_numpy()
    cnt = res["persons"].to_numpy(dtype=float)

    def per(mask):
        return np.bincount(ri[mask], weights=cnt[mask], minlength=nm)

    t3 = (ind == 3) & work_london
    T = np.bincount(ri[t3] * nm + wi.to_numpy()[t3].astype(int), weights=cnt[t3], minlength=nm * nm).reshape(nm, nm)
    cats = {"residents_16_plus": per(np.ones(len(ind), dtype=bool)), "not_in_employment": per(ind == -8),
            "home_or_no_fixed_place": per(ind == 1),
            "offshore": per((ind == 2) & (res["workplace"] == OFFSHORE).to_numpy()),
            "abroad": per((ind == 2) & (res["workplace"] == ABROAD).to_numpy()),
            "workplace_london_msoa": per(t3), "workplace_same_msoa": per(t3 & (wi.to_numpy() == ri)),
            "workplace_uk_outside_london": per((ind == 3) & ~work_london)}
    if not np.array_equal(per(ind == 2), cats["offshore"] + cats["abroad"]):
        raise ValueError("an indicator 2 row is neither offshore nor abroad")
    per_msoa = pd.DataFrame({"msoa_code": msoas, **{k: v.astype(np.int64) for k, v in cats.items()}})
    labels = res.drop_duplicates("residence").set_index("residence")["residence_label"]
    per_msoa.insert(1, "msoa_label", labels.reindex(msoas).to_numpy())
    n = cats["residents_16_plus"]
    per_msoa["commuting_share"] = cats["workplace_london_msoa"] / n
    totals = {k: int(v.sum()) for k, v in cats.items()}
    totals["in_employment"] = totals["residents_16_plus"] - totals["not_in_employment"]
    totals["offshore_or_abroad"] = totals["offshore"] + totals["abroad"]
    totals["travel_uk_workplace"] = totals["workplace_london_msoa"] + totals["workplace_uk_outside_london"]
    totals["outside_london_all"] = totals["workplace_uk_outside_london"] + totals["offshore_or_abroad"]
    into = odwp[(odwp["indicator"] == 3) & odwp["workplace"].isin(idx)]
    totals["london_workplace_any_residence"] = int(into["persons"].sum())
    totals["london_workplace_resident_outside"] = int(into.loc[~into["residence"].isin(idx), "persons"].sum())
    return Flows(n=n, T=T, per_msoa=per_msoa, totals=totals)


def presence_exposure(C: np.ndarray, T: np.ndarray, n: np.ndarray, f: float, scale: float = 1.0) -> tuple:
    """C3 per residence MSOA and the effective commuting share used (c_m times the scale, capped at 1 so that
    f times the share is at most f)."""
    c = T.sum(axis=1) / n
    share = np.minimum(scale * c, 1.0)
    s = np.where(c > 0, share / np.where(c > 0, c, 1.0), 0.0)
    return (1.0 - f * share) * C + f * s * (T @ C) / n, share


def plain_python_flows(path: Path, msoas: list[str], conc: dict, f: float) -> tuple[dict, dict]:
    """Independent aggregation with the csv module only: category counts per London residence MSOA and C3 from
    the rows (sum of T(m, j) C(j) accumulated row by row)."""
    london = set(msoas)
    per = {m: dict.fromkeys(CATEGORIES, 0) for m in msoas}
    tc = dict.fromkeys(msoas, 0.0)
    inflow_any = inflow_out = 0
    with zipfile.ZipFile(path) as zf, zf.open(ODWP_MEMBER) as raw:
        reader = csv.reader(io.TextIOWrapper(raw, encoding="utf-8", newline=""))
        next(reader)
        for row in reader:
            m, w, ind, k = row[0], row[2], row[4], int(row[6])
            if ind == "3" and w in london:
                inflow_any += k
                if m not in london:
                    inflow_out += k
            if m not in london:
                continue
            p = per[m]
            p["residents_16_plus"] += k
            if ind == "-8":
                p["not_in_employment"] += k
            elif ind == "1":
                p["home_or_no_fixed_place"] += k
            elif ind == "2":
                p["offshore" if w == OFFSHORE else "abroad"] += k
            elif w in london:
                p["workplace_london_msoa"] += k
                tc[m] += k * conc[w]
                if w == m:
                    p["workplace_same_msoa"] += k
            else:
                p["workplace_uk_outside_london"] += k
    c3 = {}
    for m in msoas:
        p = per[m]
        cm = p["workplace_london_msoa"] / p["residents_16_plus"]
        c3[m] = (1.0 - f * cm) * conc[m] + f * tc[m] / p["residents_16_plus"]
    return {"per_msoa": per, "london_workplace_any_residence": inflow_any,
            "london_workplace_resident_outside": inflow_out}, c3


# ---------- evaluation with a band-specific exposure ----------

class BandEvaluator(E.Evaluator):
    """Stage 4 Evaluator whose exposure x is an (MSOAs x 2) array: column 0 for the bands with lower age in
    WORK_AGES, column 1 for the other bands (both columns equal gives the stage 4 model exactly). The weight of a
    cell is k beta max(0, x - C0) + gamma z; z stays per MSOA. Permuting the rows of x keeps the age-band rule."""

    def __init__(self, cells: dict, n_boroughs: int, loo: bool = True, alpha: dict | None = None):
        super().__init__(cells, n_boroughs, loo, alpha)
        self.flat, self.col = {}, {}
        for cause, c in cells.items():
            bands = E.scope_bands(cause)
            work = np.array([WORK_AGES[0] <= risk.band_low(b) < WORK_AGES[1] for b in bands])
            self.col[cause] = np.where(work[c.group % len(bands)], 0, 1)
            self.flat[cause] = dataclasses.replace(c, msoa=np.arange(len(c.pop)))

    def cell_logw(self, cause: str, x=None, k: float = 0.0, z=None, gamma: float = 0.0) -> np.ndarray:
        c = self.cells[cause]
        out = np.zeros(len(c.pop))
        if k != 0.0:
            xc = np.asarray(x, dtype=float)[c.msoa, self.col[cause]]
            out = out + k * c.beta * np.maximum(0.0, xc - risk.C0_PRIMARY)
        if gamma != 0.0:
            out = out + gamma * np.asarray(z, dtype=float)[c.msoa]
        return out

    def mu(self, cause: str, x=None, k: float = 0.0, z=None, gamma: float = 0.0, loo: bool | None = None):
        return E.expected(self.flat[cause], self.cell_logw(cause, x, k, z, gamma), self.loo if loo is None else loo)

    def per_borough(self, cause: str, x=None, k: float = 0.0, z=None, gamma: float = 0.0) -> np.ndarray:
        return E.borough_ll(self.flat[cause], self.nb, self.cell_logw(cause, x, k, z, gamma), self.loo,
                            self.alpha.get(cause))


def profile_x(work: np.ndarray, other: np.ndarray) -> np.ndarray:
    return np.column_stack([work, other])


# ---------- steps ----------

def comparisons(ev: BandEvaluator, x3: np.ndarray, xr: np.ndarray, scenario: str, year: int, field: str,
                meta: dict) -> list[dict]:
    """B3 minus B0, B3 minus the residence model (B2 or B1) and the residence model minus B0, per cause and for the
    five causes, with the stage 4 borough-block bootstrap."""
    per = {"b0": {}, "b3": {}, "res": {}}
    for cause in E.CAUSES:
        per["b0"][cause] = ev.per_borough(cause)
        per["b3"][cause] = ev.per_borough(cause, x3, 1.0)
        per["res"][cause] = ev.per_borough(cause, xr, 1.0)
    rows = []
    for cause in E.CAUSES_OUT:
        causes = E.members(cause)
        eligible = E.eligible_boroughs(ev, causes)
        cells = sum(ev.used(c) for c in causes)
        tot = {m: sum(per[m][c] for c in causes) for m in per}
        for name, a, b in (("b3_minus_b0", "b3", "b0"), ("b3_minus_residence", "b3", "res"),
                           ("residence_minus_b0", "res", "b0")):
            lo, hi, nb = E.boot_interval(tot[a] - tot[b], eligible)
            rows.append({"scenario": scenario, "year": year, "fit": "leave_one_out" if ev.loo else "in_sample",
                         "field": field, **meta, "comparison": name, "cause": cause, "cells_used": cells,
                         "boroughs_resampled": nb, "loglik_model": float(tot[a].sum()),
                         "loglik_reference": float(tot[b].sum()), "diff": float((tot[a] - tot[b]).sum()),
                         "diff_boot_lo": lo, "diff_boot_hi": hi})
    return rows


def power_study(ev: BandEvaluator, x: np.ndarray, n: int = POWER_N) -> list[dict]:
    """As stage 4 (E.power_study), for the band-specific B3 exposure: counts simulated from in-sample B3 with k = 1
    and from B0, Poisson per cell, published with the single-group rule, evaluated as the observed data."""
    rng = np.random.default_rng(E.SIM_SEED)
    rows = []
    for truth, k in (("k1", 1.0), ("k0", 0.0)):
        mu_true = {c: np.nan_to_num(ev.mu(c, x, k, loo=False), nan=0.0) for c in E.CAUSES}
        for rep in range(n):
            sim = BandEvaluator({c: E.simulate_cells(ev.cells[c], mu_true[c], rng) for c in E.CAUSES}, ev.nb)
            gain = {c: sim.total([c], x, 1.0) - sim.total([c]) for c in E.CAUSES}
            gain[E.FIVE] = sum(gain[c] for c in risk.PM_CAUSES)
            lr = {c: E.lr_stat(sim, E.members(c), x) for c in ("all_cause", E.FIVE)}
            for c in E.CAUSES_OUT:
                k_hat, stat = lr.get(c, (math.nan, math.nan))
                rows.append({"truth": truth, "replicate": rep, "cause": c, "gain_b3_minus_b0": gain[c],
                             "k_hat": k_hat, "lr_k": stat})
    return rows


def null_summaries(observed: dict, perm: pd.DataFrame, power: pd.DataFrame) -> dict:
    """Observed B3 minus B0 against the permutation distribution, and the power of the design from the simulations
    (the stage 4 summary for B3)."""
    pv = perm.pivot(index="replicate", columns="cause", values="diff_b3perm_minus_b0")
    pw = {t: g.pivot(index="replicate", columns="cause", values="gain_b3_minus_b0") for t, g in power.groupby("truth")}
    lr = {t: g.pivot(index="replicate", columns="cause", values="lr_k") for t, g in power.groupby("truth")}
    kh = {t: g.pivot(index="replicate", columns="cause", values="k_hat") for t, g in power.groupby("truth")}
    crit = float(stats.chi2.ppf(0.95, 1))
    out = {}
    for cause in E.CAUSES_OUT:
        obs, v = observed[cause], pv[cause].to_numpy()
        q95 = float(np.percentile(v, 95))
        g1, g0 = pw["k1"][cause].to_numpy(), pw["k0"][cause].to_numpy()
        q0 = float(np.percentile(g0, 95))
        r = {"observed": obs, "perm_p2_5": float(np.percentile(v, 2.5)), "perm_p97_5": float(np.percentile(v, 97.5)),
             "perm_q95": q95, "perm_p_value": (1 + int((v >= obs).sum())) / (1 + len(v)),
             "sim1_p2_5": float(np.percentile(g1, 2.5)), "sim1_p97_5": float(np.percentile(g1, 97.5)),
             "sim0_q95": q0, "power_vs_sim_null": float((g1 > q0).mean()),
             "power_vs_perm": float((g1 > q95).mean()), "size_vs_perm": float((g0 > q95).mean())}
        if cause in ("all_cause", E.FIVE):
            r.update({"lr_power": float((lr["k1"][cause] > crit).mean()),
                      "lr_size": float((lr["k0"][cause] > crit).mean()),
                      "k1_khat_p2_5": float(np.percentile(kh["k1"][cause], 2.5)),
                      "k1_khat_p97_5": float(np.percentile(kh["k1"][cause], 97.5))})
        out[cause] = r
    return out


def describe(v: np.ndarray) -> dict:
    p = np.percentile(v, [0, 5, 50, 95, 100])
    return {"min": float(p[0]), "p5": float(p[1]), "median": float(p[2]), "p95": float(p[3]), "max": float(p[4]),
            "mean": float(v.mean()), "sd": float(v.std())}


def within(v: np.ndarray, borough_of: np.ndarray) -> np.ndarray:
    return v - pd.Series(v).groupby(borough_of).transform("mean").to_numpy()


def conservation(ev: BandEvaluator, xs: list[np.ndarray]) -> dict:
    """In sample, the borough-band totals of B3 (k = 1 and 3) against the published count and B0; leave-one-out,
    k = 0 against B0 (exact equality expected)."""
    in_max, k0_max = 0.0, 0.0
    for cause, c in ev.cells.items():
        used_g = E.group_totals(c, c.used_in.astype(float)) > 0
        d_g = np.zeros(c.n_groups)
        d_g[c.group] = np.nan_to_num(c.d)
        t0 = E.group_totals(c, ev.mu(cause, loo=False))
        in_max = max(in_max, float(np.abs(t0 - d_g)[used_g].max()))
        b0 = ev.mu(cause, loo=True)
        for x in xs:
            for k in (1.0, 3.0):
                t = E.group_totals(c, ev.mu(cause, x, k, loo=False))
                in_max = max(in_max, float(np.abs(t - t0)[used_g].max()), float(np.abs(t - d_g)[used_g].max()))
            k0 = ev.mu(cause, x, 0.0, loo=True)
            k0_max = max(k0_max, float(np.abs(k0 - b0)[c.used_loo].max()))
    return {"in_sample_borough_total_max_abs_diff": in_max, "k0_equals_b0_max_abs_diff": k0_max}


def stage4_reproduction(rows: list[dict], stage4_dir: Path) -> dict:
    """B2 minus B0 of this stage against loglik_comparison.csv of stage 4, when that file is present."""
    path = stage4_dir / "loglik_comparison.csv"
    if not path.exists():
        return {"status": "stage 4 loglik_comparison.csv absent"}
    s4 = pd.read_csv(path)
    s4 = s4[(s4["series"] == "b2") & s4["scenario"].isin(["primary", "in_sample", "year_2024", "year_2025"])]
    s4 = s4.set_index(["scenario", "cause"])["diff_model_minus_b0"]
    worst, n = 0.0, 0
    for r in rows:
        if r["comparison"] == "residence_minus_b0" and r["field"] == "b2" and (r["scenario"], r["cause"]) in s4.index:
            worst = max(worst, abs(r["diff"] - float(s4.loc[(r["scenario"], r["cause"])])))
            n += 1
    return {"status": "compared", "rows": n, "max_abs_diff": worst}


def stage4_hashes(stage4_dir: Path) -> dict:
    """SHA-256 of the stage 4 outputs present, against the hashes that stage 4 recorded in its checks.json."""
    path = stage4_dir / "checks.json"
    if not path.exists():
        return {"status": "stage 4 checks.json absent"}
    recorded = json.loads(path.read_text()).get("output_sha256", {})
    now = {}
    for name in sorted(recorded):
        p = stage4_dir / name if name.endswith(".csv") else E.DOC_PATH
        now[name] = hashlib.sha256(p.read_bytes()).hexdigest() if p.exists() else None
    return {"status": "compared", "files": len(now), "identical_to_recorded": now == recorded, "sha256": now}


# ---------- run ----------

def run(root: Path, stage_dir: Path, out_dir: Path, doc_path: Path, params_path: Path = risk.PARAMS_PATH,
        stage4_dir: Path = STAGE4_DIR) -> dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    previous = None
    if (out_dir / "checks.json").exists():
        previous = json.loads((out_dir / "checks.json").read_text()).get("output_sha256")
    up = E.read_upstream(stage_dir)
    params = risk.load_parameters(params_path)
    hr = risk.hazard_ratios(params).set_index("cause").to_dict("index")
    natural = risk.natural_hazard_ratio(params)
    beta = {c: hr[c]["beta"] for c in risk.PM_CAUSES}
    beta["all_cause"] = natural["beta"]

    pop = population.population_for_death_years(up["pop_msoa"], E.YEARS)
    msoas = sorted(pop["msoa_code"].unique())
    lad_of = pop.drop_duplicates("msoa_code").set_index("msoa_code")["lad_code"]
    boroughs = sorted(lad_of.unique())
    nb = len(boroughs)
    borough_of = lad_of[msoas].map({b: i for i, b in enumerate(boroughs)}).to_numpy(dtype=int)
    expo = up["exposure"].set_index(["year", "msoa"])
    conc = {}
    for year in E.YEARS:
        for name, col in FIELDS.items():
            values = expo.loc[year].reindex(msoas)[col].to_numpy(dtype=float)
            if np.isnan(values).any():
                raise ValueError(f"missing {col} for {year}")
            conc[(year, name)] = values

    # Census flows.
    zip_path = root / ODWP_ZIP
    odwp = read_odwp(zip_path)
    flows = flow_tables(odwp, msoas)
    n, T = flows.n, flows.T
    c_m = T.sum(axis=1) / n

    def b3(year, field, f=F_PRIMARY, scale=1.0, denom=None):
        return presence_exposure(conc[(year, field)], T, n if denom is None else denom, f, scale)

    cells = {y: {c: E.build_cells(y, c, beta[c], up, pop, msoas, boroughs) for c in E.CAUSES} for y in E.YEARS}
    ev = {y: BandEvaluator(cells[y], nb) for y in E.YEARS}
    evp = ev[E.PRIMARY_YEAR]
    ev_in = BandEvaluator(cells[E.PRIMARY_YEAR], nb, loo=False)
    yp = E.PRIMARY_YEAR
    C2 = conc[(yp, "b2")]
    C3, _ = b3(yp, "b2")
    x3 = profile_x(C3, C2)
    x2 = profile_x(C2, C2)

    # Age structure of 2023: the 25 to 64 population (denominator sensitivity) and the share aged 65+.
    p23 = pop[pop["year"] == yp]
    tot = p23.groupby("msoa_code")["population"].sum().reindex(msoas).to_numpy()
    old = p23[p23["age_band"].map(risk.band_low) >= 65].groupby("msoa_code")["population"].sum().reindex(msoas)
    work = p23[p23["age_band"].map(lambda b: WORK_AGES[0] <= risk.band_low(b) < WORK_AGES[1])].groupby(
        "msoa_code")["population"].sum().reindex(msoas)
    n2564 = work.to_numpy(dtype=float)
    share65, share2564 = old.to_numpy() / tot, n2564 / tot
    denom = {"denominator_25_64": n2564}

    # Scenarios: (name, evaluator, year, field, f, scale, bands).
    scen = [("primary", evp, yp, "b2", F_PRIMARY, 1.0, "25_64")]
    scen += [(f"f_{f:.2f}", evp, yp, "b2", f, 1.0, "25_64") for f in F_SENS]
    scen += [("commuting_scale_1.45", evp, yp, "b2", F_PRIMARY, COMMUTE_SCALE, "25_64"),
             ("all_bands", evp, yp, "b2", F_PRIMARY, 1.0, "all"),
             ("denominator_25_64", evp, yp, "b2", F_PRIMARY, 1.0, "25_64"),
             ("b1_field", evp, yp, "b1", F_PRIMARY, 1.0, "25_64"),
             ("in_sample", ev_in, yp, "b2", F_PRIMARY, 1.0, "25_64")]
    scen += [(f"year_{y}", ev[y], y, "b2", F_PRIMARY, 1.0, "25_64") for y in E.YEARS[1:]]
    xs_of, cap_counts = {}, {}
    for name, e, y, field, f, scale, bands in scen:
        c3, share = b3(y, field, f, scale, denom.get(name))
        cr = conc[(y, field)]
        xs_of[name] = (profile_x(c3, c3 if bands == "all" else cr), profile_x(cr, cr))
        cap_counts[name] = int((scale * T.sum(axis=1) / denom.get(name, n) > 1.0).sum())

    # 1. Log-likelihood comparisons and 2. k profiles (chi-square) for every scenario.
    ll_rows, slope_rows, grid_rows, slopes = [], [], [], {}
    for name, e, y, field, f, scale, bands in scen:
        xb3, xr = xs_of[name]
        meta = {"f": f, "commuting_scale": scale, "c3_bands": bands,
                "denominator": "population_25_64" if name in denom else "residents_16_plus"}
        ll_rows += comparisons(e, xb3, xr, name, y, field, meta)
        for cause in (E.CAUSES_OUT if name == "primary" else ("all_cause", E.FIVE)):
            p = E.slope_profile(e, cause, xb3)
            if name == "primary":
                slopes[("b2", cause)] = p
                grid_rows += [{"cause": cause, "k": float(k), "loglik_minus_k0": float(v - p["ll_k0"])}
                              for k, v in zip(p["grid"], p["vals"])]
            slope_rows.append({"scenario": name, "year": y, "field": field, **meta, "cause": cause,
                               "cells_used": sum(e.used(c) for c in E.members(cause)), "k_hat": p["hat"],
                               "k_lo_chi2": p["lo"], "k_hi_chi2": p["hi"], "k_at_grid_bound": p["at_grid_bound"],
                               "loglik_k0": p["ll_k0"], "loglik_k1": p["ll_k1"], "loglik_k_hat": p["ll_max"]})

    # Identity: f = 0 gives B2 exactly.
    c3_f0, _ = b3(yp, "b2", 0.0)
    x3_f0 = profile_x(c3_f0, C2)
    identity = {"c3_f0_equals_c": bool(np.array_equal(c3_f0, C2)),
                "loglik_b3_f0_minus_b2_max_abs": max(abs(evp.total([c], x3_f0, k) - evp.total([c], x2, k))
                                                     for c in E.CAUSES for k in (1.0, 5.0))}

    # 3. Deprivation (Income) and the joint model with B3.
    lsoa = deprivation.load_lsoa(root)
    dep = deprivation.aggregate(lsoa)
    if sorted(dep["msoa_code"]) != msoas:
        raise ValueError("the IoD MSOAs are not the stage 1 MSOAs")
    dep = dep.set_index("msoa_code").loc[msoas].reset_index()
    z = dep[f"{E.PRIMARY_INDEX}_z"].to_numpy(dtype=float)
    per_b = E.gamma_grid_ll(evp, z)
    joints, gamma0, dep_rows = {}, {}, []
    for cause in E.CAUSES_OUT:
        fit = E.deprivation_fit(evp, cause, z, per_b[cause])
        gamma0[cause] = fit["loglik_gamma_hat"]
        joints[cause] = E.joint_fit(evp, E.members(cause), x3, z, fit["gamma_hat"])
        dep_rows.append({"index": E.PRIMARY_INDEX, "cause": cause, "gamma_hat": fit["gamma_hat"],
                         "loglik_gamma_hat": fit["loglik_gamma_hat"], "gain_over_b0": fit["gain_over_b0"]})

    # 4. Permutations (the stage 4 seed: the same within-borough index permutations as stage 4, applied to the rows
    # of the B3 exposure). evaluation.lr_targets and permutation_null name the permuted series "b2"; here it is B3.
    targets = E.lr_targets(evp, {"b2": x3}, z, gamma0, slopes, joints)
    gain_rows, lr_rows, perm_checks = E.permutation_null(evp, {"b2": x3}, borough_of, targets)
    cal = E.calibration(targets, lr_rows)
    for r in slope_rows:
        if r["scenario"] == "primary":
            p = slopes[("b2", r["cause"])]
            c = cal[("k", "b2", r["cause"])]
            lo, hi = E.interval_at(p["fn"], p["grid"], p["vals"], p["hat"], p["ll_max"] - c["perm_lr_q95"] / 2.0)
            r.update({"k_lo_perm": lo, "k_hi_perm": hi, **c})
    joint_rows = []
    for cause, j in joints.items():
        c = cal[("joint", "b2", cause)]
        jp = E.joint_fit(evp, E.members(cause), x3, z, j["gamma_hat"], {"perm": c["perm_lr_q95"] / 2.0})
        joint_rows.append({"index": E.PRIMARY_INDEX, "cause": cause,
                           "cells_used": sum(evp.used(cc) for cc in E.members(cause)), "joint_k_hat": j["k_hat"],
                           "joint_gamma_hat": j["gamma_hat"], "joint_k_lo_chi2": j["k_lo_chi2"],
                           "joint_k_hi_chi2": j["k_hi_chi2"], "joint_k_lo_perm": jp["k_lo_perm"],
                           "joint_k_hi_perm": jp["k_hi_perm"], "loglik": j["loglik"], "loglik_k0": j["loglik_k0"],
                           "loglik_k1": j["loglik_k1"], **c})
    perm = E.sort_frame(pd.DataFrame(gain_rows).rename(columns={"diff_b2perm_minus_b0": "diff_b3perm_minus_b0"}),
                        ["replicate", "cause"])
    perm_lr = E.sort_frame(pd.DataFrame(lr_rows).assign(series="b3"), ["kind", "series", "cause", "replicate"])
    power = E.sort_frame(pd.DataFrame(power_study(evp, x3)), ["truth", "replicate", "cause"])

    loglik = E.sort_frame(pd.DataFrame(ll_rows), ["scenario", "comparison", "cause"])
    slope = E.sort_frame(pd.DataFrame(slope_rows), ["scenario", "cause"])
    slope_grid = E.sort_frame(pd.DataFrame(grid_rows), ["cause", "k"])
    joint = E.sort_frame(pd.DataFrame(joint_rows), ["index", "cause"])
    dep_fit = E.sort_frame(pd.DataFrame(dep_rows), ["index", "cause"])
    observed = {c: float(loglik[(loglik["scenario"] == "primary") & (loglik["comparison"] == "b3_minus_b0") &
                                (loglik["cause"] == c)]["diff"].iloc[0]) for c in E.CAUSES_OUT}
    ns = null_summaries(observed, perm, power)

    # Descriptives.
    d3 = C3 - C2
    ratio = n / n2564
    d3_denom = xs_of["denominator_25_64"][0][:, 0] - C2
    income = dep["income_score"].to_numpy(dtype=float)

    def corr(a, b):
        return {"pearson": float(stats.pearsonr(a, b)[0]), "spearman": float(stats.spearmanr(a, b)[0]),
                "pearson_within_borough": float(stats.pearsonr(within(a, borough_of), within(b, borough_of))[0])}

    contrast = {"b3": E.exposure_contrast(C3, borough_of, beta), "b2": E.exposure_contrast(C2, borough_of, beta)}
    for name in ("commuting_scale_1.45", "f_0.50", "denominator_25_64", "b1_field"):
        contrast[name] = E.exposure_contrast(xs_of[name][0][:, 0], borough_of, beta)
    contrast["b1"] = E.exposure_contrast(conc[(yp, "b1")], borough_of, beta)
    msoa_frame = flows.per_msoa.assign(lad_code=lad_of[msoas].to_numpy(), population_25_64_2023=n2564,
                                       residents_16_plus_over_population_25_64=ratio)
    order = np.argsort(-np.abs(d3), kind="mergesort")[:10]
    worst = [{"msoa_code": msoas[i], "msoa_label": msoa_frame["msoa_label"].iloc[i], "lad_code": lad_of[msoas[i]],
              "commuting_share": float(c_m[i]), "pm25_b2": float(C2[i]), "pm25_b3": float(C3[i]),
              "b3_minus_b2": float(d3[i])} for i in order]
    descriptive = {
        "commuting_share": describe(c_m), "b3_minus_b2_2023": describe(d3),
        "b3_2023": describe(C3), "b2_2023": describe(C2),
        "msoas_with_b3_below_b2": int((d3 < 0).sum()), "msoas_with_b3_above_b2": int((d3 > 0).sum()),
        "corr_b3_b2": corr(C3, C2), "corr_b3_income": corr(C3, income), "corr_b2_income": corr(C2, income),
        "corr_b3_minus_b2_income": corr(d3, income), "corr_commuting_share_income": corr(c_m, income),
        "corr_commuting_share_share_65_plus": corr(c_m, share65),
        "corr_b3_minus_b2_share_65_plus": corr(d3, share65),
        "corr_commuting_share_share_25_64": corr(c_m, share2564),
        "corr_b3_minus_b2_commuting_share": corr(d3, c_m),
        "worst_msoas": worst, "within_borough_contrast": contrast,
        "max_commuting_share": float(c_m.max()), "one_over_max_commuting_share": float(1.0 / c_m.max()),
        "msoas_capped_by_scale": cap_counts,
        "residents_16_plus_over_population_25_64": describe(ratio),
        "corr_ratio_share_65_plus": corr(ratio, share65),
        "corr_commuting_share_25_64_denominator_share_65_plus": corr(T.sum(axis=1) / n2564, share65),
        "b3_minus_b2_2023_denominator_25_64": describe(d3_denom),
        "london_home_or_no_fixed_place_share_of_employed": flows.totals["home_or_no_fixed_place"]
        / flows.totals["in_employment"],
    }

    # Exposure table per MSOA and year.
    exp_rows = []
    for y in E.YEARS:
        cols = {"pm25_b2": conc[(y, "b2")], "pm25_b3": b3(y, "b2")[0], "pm25_b1_cams": conc[(y, "b1")],
                "pm25_b3_on_b1": b3(y, "b1")[0]}
        for f in F_SENS:
            cols[f"pm25_b3_f_{f:.2f}"] = b3(y, "b2", f)[0]
        cols["pm25_b3_scale_1.45"] = b3(y, "b2", F_PRIMARY, COMMUTE_SCALE)[0]
        exp_rows.append(pd.DataFrame({"msoa_code": msoas, "lad_code": lad_of[msoas].to_numpy(), "year": y, **cols}))
    exposure = pd.concat(exp_rows).sort_values(["msoa_code", "year"], kind="mergesort").reset_index(drop=True)

    # Checks.
    tf = flows.totals
    plain, c3_plain = plain_python_flows(zip_path, msoas, dict(zip(msoas, C2.tolist())), F_PRIMARY)
    plain_counts = np.array([[plain["per_msoa"][m][k] for k in CATEGORIES] for m in msoas])
    weight_sum = (1.0 - F_PRIMARY * c_m) + F_PRIMARY * T.sum(axis=1) / n
    checks = {
        "inputs": {**{k: int(len(v)) for k, v in up.items()}, "odwp01ew_msoa_rows": int(len(odwp))},
        "years": E.YEARS, "primary_year": yp, "msoas": len(msoas), "boroughs": nb,
        "flows": {"totals": tf, "structure_doc_totals": STRUCTURE_TOTALS,
                  "differences_from_structure_doc": {k: tf[k] - v for k, v in STRUCTURE_TOTALS.items()},
                  "plain_python_counts_max_abs_diff": int(np.abs(plain_counts - flows.per_msoa[CATEGORIES]
                                                                 .to_numpy()).max()),
                  "plain_python_inflow_diff": [plain["london_workplace_any_residence"] -
                                               tf["london_workplace_any_residence"],
                                               plain["london_workplace_resident_outside"] -
                                               tf["london_workplace_resident_outside"]],
                  "plain_python_c3_2023_max_abs_diff": float(max(abs(c3_plain[m] - C3[i])
                                                                 for i, m in enumerate(msoas))),
                  "flow_matrix_total": float(T.sum()),
                  "person_time_weights_sum_max_abs_dev_from_1": float(np.abs(weight_sum - 1.0).max())},
        "identity_f0": identity,
        "conservation": conservation(evp, [x3, xs_of["all_bands"][0], xs_of["commuting_scale_1.45"][0]]),
        "b2_minus_b0_vs_stage4": stage4_reproduction(ll_rows, stage4_dir),
        "stage4_outputs": stage4_hashes(stage4_dir),
        "permutation_maximisation": perm_checks,
        "deprivation_income": {r["cause"]: {"gamma_hat": r["gamma_hat"], "gain_over_b0": r["gain_over_b0"]}
                               for r in dep_rows},
        "descriptive": descriptive,
        "power_summary": ns,
        "excluded": {str(y): {c: cells[y][c].excluded for c in E.CAUSES} for y in E.YEARS},
        "parameters": {"f_primary": F_PRIMARY, "f_sensitivity": F_SENS, "commuting_scale": COMMUTE_SCALE,
                       "c3_age_bands": list(WORK_AGES), "beta": beta, "c0": risk.C0_PRIMARY,
                       "bootstrap": {"n": E.BOOT_N, "seed": E.BOOT_SEED},
                       "permutations": {"n": E.PERM_N, "seed": E.PERM_SEED},
                       "power": {"n": POWER_N, "seed": E.SIM_SEED}, "k_grid": [-E.K_BOUND, E.K_BOUND, E.K_STEP]},
    }
    names = {"loglik_comparison.csv": loglik, "slope_profile.csv": slope, "slope_profile_grid.csv": slope_grid,
             "joint_fit.csv": joint, "deprivation_fit.csv": dep_fit, "negative_control_permutations.csv": perm,
             "permutation_lr.csv": perm_lr, "power_simulation.csv": power, "census_flows_msoa.csv": msoa_frame,
             "exposure_b3_msoa_year.csv": exposure}
    for name, frame in names.items():
        write_csv(frame, name, out_dir)
    doc_path.write_text(render_doc(checks, loglik, slope, joint))
    hashes = E.output_hashes(out_dir, sorted(names))
    hashes[doc_path.name] = hashlib.sha256(doc_path.read_bytes()).hexdigest()
    checks["output_sha256"] = hashes
    if previous is not None:
        checks["previous_run_identical"] = previous == hashes
    (out_dir / "checks.json").write_text(json.dumps(checks, indent=1, sort_keys=True, default=float) + "\n")
    return checks


# ---------- report ----------

f2, f3, interval, inside = E.f2, E.f3, E.interval, E.inside


def render_doc(checks: dict, loglik: pd.DataFrame, slope: pd.DataFrame, joint: pd.DataFrame) -> str:
    ll = loglik.set_index(["scenario", "comparison", "cause"])
    sl = slope.set_index(["scenario", "cause"])
    jt = joint.set_index(["index", "cause"])
    fl, ds, ns = checks["flows"], checks["descriptive"], checks["power_summary"]
    tf, cons, idn = fl["totals"], checks["conservation"], checks["identity_f0"]
    xc, pm = ds["within_borough_contrast"], checks["permutation_maximisation"]
    FIVE, LABELS = E.FIVE, E.LABELS
    fp = F_PRIMARY

    def fmt_of(comparison):
        return f3 if comparison == "b3_minus_residence" else f2

    def diff_text(scenario, comparison, cause):
        r, fm = ll.loc[(scenario, comparison, cause)], fmt_of(comparison)
        return (f"{fm(r['diff'])} (borough-block bootstrap 95 percent interval "
                f"{interval(r['diff_boot_lo'], r['diff_boot_hi'], fm)}, {int(r['boroughs_resampled'])} boroughs)")

    def cell(scenario, comparison, cause):
        r, fm = ll.loc[(scenario, comparison, cause)], fmt_of(comparison)
        return f"{fm(r['diff'])} ({interval(r['diff_boot_lo'], r['diff_boot_hi'], fm)})"

    def slope_text(cause):
        r = sl.loc[("primary", cause)]
        return E.calibrated_text(r, r["k_hat"], r["k_lo_chi2"], r["k_hi_chi2"], r["k_lo_perm"], r["k_hi_perm"])

    def joint_text(cause):
        r = jt.loc[(E.PRIMARY_INDEX, cause)]
        return E.calibrated_text(r, r["joint_k_hat"], r["joint_k_lo_chi2"], r["joint_k_hi_chi2"],
                                 r["joint_k_lo_perm"], r["joint_k_hi_perm"])

    def q(d, fmt="{:.3f}"):
        return (f"minimum {fmt.format(d['min'])}, 5th percentile {fmt.format(d['p5'])}, median "
                f"{fmt.format(d['median'])}, 95th percentile {fmt.format(d['p95'])}, maximum {fmt.format(d['max'])}")

    cm, dd = ds["commuting_share"], ds["b3_minus_b2_2023"]
    rt, cr65 = ds["residents_16_plus_over_population_25_64"], ds["corr_ratio_share_65_plus"]
    dn = ds["b3_minus_b2_2023_denominator_25_64"]
    b3c, b2c = xc["b3"], xc["b2"]
    low = [(LABELS[c].split(" (")[0].lower(), sl.loc[("primary", c), "p_permutation"], sl.loc[("primary", c), "k_hat"])
           for c in E.CAUSES_OUT if sl.loc[("primary", c), "p_permutation"] < 0.05]
    low += [(f"joint {LABELS[c].split(' (')[0].lower()}", jt.loc[(E.PRIMARY_INDEX, c), "p_permutation"],
             jt.loc[(E.PRIMARY_INDEX, c), "joint_k_hat"])
            for c in E.CAUSES_OUT if jt.loc[(E.PRIMARY_INDEX, c), "p_permutation"] < 0.05]
    sep5 = ll.loc[("primary", "b3_minus_residence", FIVE)]
    sepa = ll.loc[("primary", "b3_minus_residence", "all_cause")]
    s4 = checks["b2_minus_b0_vs_stage4"]
    lines = [
        "# Study stage 4b: B3 (census commuting proxy) against the observed MSOA deaths, London",
        "",
        "This file is written by `make study-presence` (`python -m src.study.presence_b3` in the study container, no",
        "network). Do not edit it by hand; change the code and run the stage again. Its text does not depend on any",
        "earlier run of this stage, except the two stage 4 check lines, which read the stage 4 outputs when they are",
        "present. The tidy outputs are under `data/processed/study/evaluation_b3/` (ignored by git;",
        "STUDY_OUT_DIR moves them, but not this file): `loglik_comparison.csv`, `slope_profile.csv`,",
        "`slope_profile_grid.csv`, `joint_fit.csv`, `deprivation_fit.csv`, `negative_control_permutations.csv`,",
        "`permutation_lr.csv`, `power_simulation.csv`, `census_flows_msoa.csv`, `exposure_b3_msoa_year.csv` and",
        "`checks.json`.",
        "",
        "The stage reads `ODWP01EW_MSOA.csv` inside `ons_census2021_odwp01ew/odwp01ew.zip` under DALY_DATA_DIR (read",
        "from the zip, never extracted; layout in `docs/CENSUS2021_PRESENCE_STRUCTURE.md`), the stage 1 outputs and",
        "the stage 2b-2 exposure under `data/processed/study/`, the IoD 2025 and the ONS lookup, and",
        "`config/study/burden_parameters.csv`. It imports the stage 4 code (`src/study/evaluation.py`) unchanged:",
        "the same cells, leave-one-out borough rate, borough-total-preserving weight normalisation, rounding-aware",
        "likelihood, bootstrap and permutations (same seeds); the power simulation follows the stage 4 design with",
        "the same seed, re-implemented for the band-specific exposure.",
        "",
        "## Headline results",
        "",
        "- B3 (census commuting proxy): the protocol's B3 is enhanced exposure plus dynamic presence (a person-time "
        "input); this stage evaluates a static proxy of it built from the Census 2021 commuting flows of Census Day "
        "(21 March 2021, in lockdown). Every B3 below means this proxy; it does not test dynamic, hourly or "
        "crowd-monitoring presence.",
        f"- B3 (census commuting proxy) minus B0, log-likelihood, {E.PRIMARY_YEAR}, five PM2.5 causes together, "
        "leave-one-out: "
        + diff_text("primary", "b3_minus_b0", FIVE) + "; all-cause (secondary, natural-cause HR 1.08): "
        + diff_text("primary", "b3_minus_b0", "all_cause") + ".",
        "- B3 minus B2, five causes: " + diff_text("primary", "b3_minus_residence", FIVE) + "; all-cause: "
        + diff_text("primary", "b3_minus_residence", "all_cause") + ".",
        "- B2 minus B0 reproduced: five causes " + diff_text("primary", "residence_minus_b0", FIVE) + "; all-cause "
        + diff_text("primary", "residence_minus_b0", "all_cause") + "."
        + (f" These equal the stage 4 values within {s4['max_abs_diff']:.1e} ({s4['rows']} rows compared; the "
           "stage 4 file has 6 decimals)."
           if s4.get("status") == "compared" else ""),
        f"- B3 is not separable from B2 in these data: the B3 minus B2 log-likelihood difference is {f3(sep5['diff'])} "
        f"for the five causes and {f3(sepa['diff'])} for all-cause, with bootstrap intervals that include 0, and C3 "
        f"and C have a Pearson correlation of {ds['corr_b3_b2']['pearson']:.4f} over the MSOAs (within boroughs "
        f"{ds['corr_b3_b2']['pearson_within_borough']:.4f})."
        + (" B3 is not separable from B0 either: the B3 minus B0 bootstrap intervals above include 0."
           if all(ll.loc[("primary", "b3_minus_b0", c), "diff_boot_lo"] < 0 < ll.loc[("primary", "b3_minus_b0", c),
                                                                                     "diff_boot_hi"]
                  for c in (FIVE, "all_cause")) else "")
        if (sep5["diff_boot_lo"] < 0 < sep5["diff_boot_hi"] and sepa["diff_boot_lo"] < 0 < sepa["diff_boot_hi"]) else
        f"- B3 minus B2: five causes {f3(sep5['diff'])}, all-cause {f3(sepa['diff'])}; at least one bootstrap "
        "interval excludes 0 (table below); this is a difference in fit, not a causal effect.",
        "- The bootstrap band is an interval over boroughs for the log-likelihood difference; it is not a causal "
        "effect estimate.",
        "- Exposure slope k on the B3 log relative risk, five causes (common k): " + slope_text(FIVE) + ".",
        "- Exposure slope k on B3, all-cause (secondary): " + slope_text("all_cause") + ".",
        f"- Joint model, B3 and the {E.INDEX_LABELS[E.PRIMARY_INDEX]} (gamma profiled out), all-cause: "
        + joint_text("all_cause") + ". Five causes: " + joint_text(FIVE) + ".",
        f"- Of the 14 permutation-calibrated k tests on B3 (per cause and for the five causes, without and with the "
        f"{E.INDEX_LABELS[E.PRIMARY_INDEX]}), {len(low)} have a permutation p below 0.05, against about 0.7 "
        "expected by chance when k = 0 holds everywhere; the stroke results are inherited from stage 4 (C3 is "
        "almost C), and the 14 tests are correlated with each other and with the 21 tests of stage 4 (35 in all; "
        "the same deaths enter several of them), so these counts overstate the independent evidence"
        + ("; they are " + ", ".join(f"{name} (p {p:.3f}, k_hat {k:.1f} times the literature slope)"
                                     for name, p, k in low) if low else "") + ".",
        f"- Within-borough contrast of the exposure, {E.PRIMARY_YEAR} (5th to 95th percentile of the MSOA value minus "
        f"its borough mean): C3 {b3c['within_borough_p5']:.3f} to {b3c['within_borough_p95']:.3f} ug/m3 (SD "
        f"{b3c['within_borough_sd']:.3f}) against B2 {b2c['within_borough_p5']:.3f} to "
        f"{b2c['within_borough_p95']:.3f} (SD {b2c['within_borough_sd']:.3f}); the presence-weighted exposure "
        + ("varies slightly less within a borough than the residence exposure, not more."
           if b3c["within_borough_sd"] < b2c["within_borough_sd"] else
           "varies more within a borough than the residence exposure."),
        f"- Negative control ({E.PERM_N} within-borough permutations of the B3 exposure, k = 1): five causes, observed "
        f"B3 minus B0 {f2(ns[FIVE]['observed'])} against a permutation 95 percent range "
        f"{interval(ns[FIVE]['perm_p2_5'], ns[FIVE]['perm_p97_5'])} (permutation p {ns[FIVE]['perm_p_value']:.3f}); "
        f"all-cause {f2(ns['all_cause']['observed'])} against "
        f"{interval(ns['all_cause']['perm_p2_5'], ns['all_cause']['perm_p97_5'])} "
        f"(p {ns['all_cause']['perm_p_value']:.3f}).",
        f"- Power ({POWER_N} simulated data sets from B3 with k = 1, {POWER_N} from B0): likelihood-ratio test of "
        f"k = 0 at 5 percent, five causes power {ns[FIVE]['lr_power']:.3f} (size {ns[FIVE]['lr_size']:.3f}), all-cause "
        f"power {ns['all_cause']['lr_power']:.3f} (size {ns['all_cause']['lr_size']:.3f}); share of k = 1 replicates "
        f"whose B3 minus B0 gain exceeds the 95th percentile of the k = 0 replicates: five causes "
        f"{ns[FIVE]['power_vs_sim_null']:.3f}, all-cause {ns['all_cause']['power_vs_sim_null']:.3f}.",
        f"- Commuting share c_m over the {checks['msoas']:,} London MSOAs (residents aged 16+ working in a London "
        f"MSOA, not at home, over all residents aged 16+): {q(cm)}. C3 minus C (B2, {E.PRIMARY_YEAR}, f = "
        f"{fp:.3f}): {q(dd)} ug/m3; C3 is below C in {ds['msoas_with_b3_below_b2']:,} MSOAs and above in "
        f"{ds['msoas_with_b3_above_b2']:,}.",
        "- What B3 can tell: whether shifting a census-based share of the working-age exposure to the workplace "
        "MSOA changes the fit of the borough-calibrated allocation. What it cannot tell: the effect of daily "
        "mobility on mortality, any time-varying or hourly presence, or exposure outside London.",
        "",
        "## Inputs",
        "",
        f"- ODWP01EW, MSOA file: {checks['inputs']['odwp01ew_msoa_rows']:,} rows (all of England and Wales), Census "
        "Day 21 March 2021. London residents aged 16+ (1,002 MSOAs): "
        f"{tf['residents_16_plus']:,}; not in employment (indicator -8) {tf['not_in_employment']:,}; in employment "
        f"{tf['in_employment']:,}, of whom mainly at or from home or no fixed place (indicator 1) "
        f"{tf['home_or_no_fixed_place']:,}, travelling to a London MSOA (indicator 3) {tf['workplace_london_msoa']:,} "
        f"(of which in the residence MSOA itself {tf['workplace_same_msoa']:,}), outside London "
        f"{tf['outside_london_all']:,} (UK outside London {tf['workplace_uk_outside_london']:,}; offshore "
        f"{tf['offshore']:,}; outside the UK {tf['abroad']:,}). Workers with a London workplace MSOA, any "
        f"residence: {tf['london_workplace_any_residence']:,}, of whom resident outside London "
        f"{tf['london_workplace_resident_outside']:,} (they are not in the study population and do not enter B3).",
        "- Stage 1 deaths and population, stage 2b-2 exposure (pm25_b2 and pm25_b1_cams), IoD 2025 Income domain, "
        "hazard ratios and C0 = 5.0: as stage 4 (`docs/STUDY_STAGE4_EVALUATION.md`).",
        "",
        "## Method",
        "",
        "B3 definition. For London residence MSOA m: n_m = all residents aged 16+ in the ODWP01EW MSOA file (every "
        "indicator), T(m, j) = residents of m with indicator 3 and workplace London MSOA j (j = m included), "
        "c_m = sum_j T(m, j) / n_m. C3(m) = (1 - f c_m) C(m) + f sum_j T(m, j) C(j) / n_m, with C the B2 field of "
        "the year (and, as a secondary series, the B1 CAMS field). The person-time weights (1 - f c_m) and "
        "f T(m, j) / n_m sum to 1 for every MSOA. Everyone not in indicator 3 with a London workplace stays at the "
        "residence MSOA: residents not in employment (-8), at or from home or with no fixed place (1), offshore or "
        "abroad (2), and those with a UK workplace outside London (3), who get the residence exposure because the "
        "study has no exposure field outside London.",
        "",
        f"Assumptions (not estimates). f = 8/24 x 5/7 = {fp:.3f}: an 8 hour workday, 5 days a week, at the "
        f"workplace; sensitivity f = {', '.join(f'{v:.2f}' for v in F_SENS)}. ODWP01EW has no age breakdown: C3 is "
        "applied to the age bands 25 to 64 and the residence exposure C to the bands 65+ (workers are rare there) "
        "and, for LRI, to the bands under 25; sensitivity: C3 for every band. c_m divides by all residents aged 16+ "
        "(including those aged 65+ and 16 to 24), not by the 25 to 64 population to which it is applied: n_m divided "
        f"by the 2023 population aged 25 to 64 of the MSOA has median {rt['median']:.2f} (5th to 95th percentile "
        f"{rt['p5']:.2f} to {rt['p95']:.2f}; Pearson with the share aged 65+ {cr65['pearson']:.2f}), so c_m "
        f"understates the commuting share of ages 25 to 64 by a factor of about {rt['median']:.1f}, and the factor "
        "varies with the share aged 65+. Part of the correlation of c_m with the share aged 65+ "
        f"({ds['corr_commuting_share_share_65_plus']['pearson']:.3f}) therefore comes from the denominator; with "
        f"the 25 to 64 denominator it is {ds['corr_commuting_share_25_64_denominator_share_65_plus']['pearson']:.3f}. "
        "Sensitivity: the 2023 population aged 25 to 64 as the denominator (a mid-year estimate, not a census "
        f"count); C3 minus C then has median {dn['median']:.3f} and range {dn['min']:.3f} to {dn['max']:.3f} ug/m3. "
        "Census Day fell in a lockdown (England and Wales: 31.2 percent home working against 10.3 percent in 2011, "
        "a ratio of about 3; in London, indicator 1, at or from home or no fixed place of work, covers "
        f"{100 * ds['london_home_or_no_fixed_place_share_of_employed']:.1f} percent of the employed residents, "
        f"{tf['home_or_no_fixed_place']:,} of {tf['in_employment']:,}); sensitivity: commuting shares scaled by "
        f"{COMMUTE_SCALE} (an arbitrary, mild value, bounded by 1 / max c_m = "
        f"{ds['one_over_max_commuting_share']:.2f}), capped so that f c_m <= f "
        f"({ds['msoas_capped_by_scale']['commuting_scale_1.45']} MSOAs capped). While no MSOA is capped, f and the "
        "commuting scale are the same knob: C3 depends on them only through f times the scale, so the f = 0.50 row "
        f"equals a scale of {0.50 / fp:.2f} at the primary f, a stronger change than the x{COMMUTE_SCALE} row.",
        "",
        "Models. As stage 4, with a band-specific exposure: for MSOA m of borough b, band a, mu = max(0, D_b - mid_m) "
        "P_ma RR_ma^k / sum over the other MSOAs j of b of P_ja RR_ja^k, RR_ma = exp(beta max(0, x_ma - C0)), "
        "x_ma = C3(m) for bands 25 to 64 and C(m) otherwise; k = 1 is the literature slope and k = 0 is B0. The "
        "in-sample version preserves the borough total exactly. With f = 0, B3 is B2 exactly. Step 1: "
        f"log-likelihood differences B3 minus B0, B3 minus B2 and B2 minus B0 with the borough-block bootstrap "
        f"({E.BOOT_N:,} resamples, seed {E.BOOT_SEED}). Step 2: profile over k (grid {-E.K_BOUND:g} to "
        f"{E.K_BOUND:g}, step {E.K_STEP:g}, refined by Brent); likelihood-ratio statistic for k = 0 calibrated by "
        f"{E.PERM_N} within-borough permutations (seed {E.PERM_SEED}, the same index permutations as stage 4): the "
        "MSOA's whole B3 exposure profile (C3 and C) moves to another MSOA of the borough, so the age-band rule is "
        "kept. The joint model adds the Income domain z-score (exp(gamma z)) as in stage 4, gamma profiled out. "
        f"Step 3: power, {POWER_N} data sets drawn from in-sample B3 with k = 1 and {POWER_N} from B0 (seed "
        f"{E.SIM_SEED}), Poisson per cell, published with the single-group rule, evaluated as the observed data. "
        "Step 4: sensitivity rows (chi-square k intervals only).",
        "",
        "## Census flows and B3 exposure, 2023",
        "",
    ]
    rows = [["Commuting share c_m", f"{cm['min']:.3f}", f"{cm['p5']:.3f}", f"{cm['median']:.3f}", f"{cm['p95']:.3f}",
             f"{cm['max']:.3f}", f"{cm['mean']:.3f}"]]
    for key, label in (("b2_2023", "B2 (C), ug/m3"), ("b3_2023", "B3 (C3), ug/m3"),
                       ("b3_minus_b2_2023", "C3 minus C, ug/m3"),
                       ("residents_16_plus_over_population_25_64", "n_m / 2023 population aged 25 to 64"),
                       ("b3_minus_b2_2023_denominator_25_64", "C3 minus C, 25 to 64 denominator, ug/m3")):
        d = ds[key]
        rows.append([label] + [f"{d[k]:.3f}" for k in ("min", "p5", "median", "p95", "max", "mean")])
    lines += md_table(["Quantity over the 1,002 MSOAs", "Minimum", "5th pct", "Median", "95th pct", "Maximum", "Mean"],
                      rows)
    lines += ["", "Correlations over the 1,002 MSOAs (Income is the IoD 2025 Income domain score; age structure is the "
              "share of the 2023 population aged 65+ or 25 to 64):", ""]
    rows = []
    for key, label in (("corr_b3_b2", "C3 and C (B2)"), ("corr_b3_income", "C3 and Income"),
                       ("corr_b2_income", "C (B2) and Income"), ("corr_b3_minus_b2_income", "C3 minus C and Income"),
                       ("corr_commuting_share_income", "c_m and Income"),
                       ("corr_commuting_share_share_65_plus", "c_m and share aged 65+"),
                       ("corr_commuting_share_share_25_64", "c_m and share aged 25 to 64"),
                       ("corr_b3_minus_b2_share_65_plus", "C3 minus C and share aged 65+"),
                       ("corr_b3_minus_b2_commuting_share", "C3 minus C and c_m")):
        c = ds[key]
        rows.append([label, f"{c['pearson']:.4f}", f"{c['spearman']:.4f}", f"{c['pearson_within_borough']:.4f}"])
    lines += md_table(["Pair", "Pearson", "Spearman", "Pearson within boroughs"], rows)
    lines += ["", "Within-borough contrast (MSOA value minus its borough mean, 5th to 95th percentile, SD) and the "
              "literature RR ratio between those percentiles:", ""]
    rows = []
    for key, label in (("b2", "B2 (C)"), ("b3", f"B3, f = {fp:.3f}, primary"), ("f_0.50", "B3, f = 0.50"),
                       ("commuting_scale_1.45", "B3, commuting scale 1.45"),
                       ("denominator_25_64", "B3, 25 to 64 denominator"), ("b1", "B1 (CAMS)"), ("b1_field", "B3 on B1")):
        r = xc[key]
        rows.append([label, f"{r['within_borough_p5']:.3f} to {r['within_borough_p95']:.3f}",
                     f"{r['within_borough_sd']:.3f}", f"{r['rr_ratio_p95_over_p5']['ihd']:.4f}",
                     f"{r['rr_ratio_p95_over_p5']['all_cause']:.4f}"])
    lines += md_table(["Exposure", "Within-borough 5th to 95th pct, ug/m3", "Within-borough SD",
                       "RR ratio, IHD", "RR ratio, all-cause"], rows)
    lines += ["", "MSOAs with the largest absolute C3 minus C (B2, 2023, primary f):", ""]
    rows = [[w["msoa_code"], w["msoa_label"], w["lad_code"], f"{w['commuting_share']:.3f}", f"{w['pm25_b2']:.2f}",
             f"{w['pm25_b3']:.2f}", f"{w['b3_minus_b2']:.3f}"] for w in ds["worst_msoas"]]
    lines += md_table(["MSOA", "Name", "Borough", "c_m", "C (B2)", "C3", "C3 minus C"], rows)
    lines += ["", f"## Log-likelihood, {E.PRIMARY_YEAR}, leave-one-out", ""]
    rows = []
    for cause in E.CAUSES_OUT:
        r = ll.loc[("primary", "b3_minus_b0", cause)]
        rows.append([LABELS[cause], f"{int(r['cells_used']):,}", E.f1(r["loglik_reference"]),
                     cell("primary", "b3_minus_b0", cause), cell("primary", "b3_minus_residence", cause),
                     cell("primary", "residence_minus_b0", cause)])
    lines += md_table(["Cause", "Cells used", "Log-lik B0", "B3 minus B0 (bootstrap 95%)",
                       "B3 minus B2 (bootstrap 95%)", "B2 minus B0 (bootstrap 95%)"], rows)
    lines += ["", f"## Exposure slope k on B3, {E.PRIMARY_YEAR}, leave-one-out", ""]
    rows = []
    for cause in E.CAUSES_OUT:
        r = sl.loc[("primary", cause)]
        rows.append([LABELS[cause], f2(r["k_hat"]), f2(r["observed_lr"]), f"{r['p_nominal']:.4f}",
                     f"{r['p_permutation']:.3f}", f2(r["perm_lr_q95"]), f"{r['perm_share_above_3_84']:.2f}",
                     interval(r["k_lo_perm"], r["k_hi_perm"]), interval(r["k_lo_chi2"], r["k_hi_chi2"]),
                     inside(1.0, r["k_lo_perm"], r["k_hi_perm"])])
    lines += md_table(["Cause", "k_hat", "LR for k = 0", "Nominal p", "Permutation p", "Permuted 95th pct of LR",
                       "Share of permutations with LR above 3.84", "Permutation-calibrated interval",
                       "Chi-square interval", "k = 1 in calibrated interval"], rows)
    lines += ["", "\"not reached\" means the log-likelihood did not fall far enough below its maximum within k from "
              f"{-E.K_BOUND:g} to {E.K_BOUND:g}.", "",
              f"## Joint model: B3 and the {E.INDEX_LABELS[E.PRIMARY_INDEX]}, {E.PRIMARY_YEAR}, leave-one-out", ""]
    rows = []
    for (index, cause), r in jt.iterrows():
        rows.append([LABELS[cause], f2(r["joint_k_hat"]), f3(r["joint_gamma_hat"]), f2(r["observed_lr"]),
                     f"{r['p_permutation']:.3f}", f2(r["perm_lr_q95"]),
                     interval(r["joint_k_lo_perm"], r["joint_k_hi_perm"]),
                     interval(r["joint_k_lo_chi2"], r["joint_k_hi_chi2"])])
    lines += md_table(["Cause", "Joint k_hat", "Joint gamma_hat", "LR for k = 0", "Permutation p",
                       "Permuted 95th pct of LR", "Permutation-calibrated k interval", "Chi-square k interval"], rows)
    lines += ["", f"## Negative control and power, {E.PRIMARY_YEAR}, B3, leave-one-out", ""]
    rows = []
    for cause in E.CAUSES_OUT:
        n = ns[cause]
        rows.append([LABELS[cause], f2(n["observed"]), interval(n["perm_p2_5"], n["perm_p97_5"]),
                     f"{n['perm_p_value']:.3f}", interval(n["sim1_p2_5"], n["sim1_p97_5"]), f2(n["sim0_q95"]),
                     f"{n['power_vs_sim_null']:.3f}", f"{n['power_vs_perm']:.3f}", f"{n['size_vs_perm']:.3f}"])
    lines += md_table(["Cause", "Observed B3 minus B0", "Permutation 2.5 to 97.5 pct", "Permutation p",
                       "Simulated gain, k = 1, 2.5 to 97.5 pct", "95th pct of gain, k = 0", "Power vs k = 0 sims",
                       "Power vs permutations", "Share of k = 0 sims above permutation 95th pct"], rows)
    lines += ["", "Likelihood-ratio test of k = 0 (chi-square 1 df, 5 percent) on the simulated data: "
              + "; ".join(f"{LABELS[c]}: power {ns[c]['lr_power']:.3f}, size {ns[c]['lr_size']:.3f}, k_hat under "
                          f"k = 1 from {f2(ns[c]['k1_khat_p2_5'])} to {f2(ns[c]['k1_khat_p97_5'])} (2.5 to 97.5 pct)"
                          for c in ("all_cause", FIVE)) + ".", "", "## Sensitivity", ""]
    sens = [("primary", f"{E.PRIMARY_YEAR}, f = {fp:.3f}, bands 25 to 64, B2 field (primary)")]
    sens += [(f"f_{f:.2f}", f"f = {f:.2f}") for f in F_SENS]
    sens += [("commuting_scale_1.45", f"Commuting shares x {COMMUTE_SCALE} (capped)"),
             ("all_bands", "C3 for every age band"),
             ("denominator_25_64", "Denominator: 2023 population aged 25 to 64"), ("b1_field", "B1 CAMS field (B3 on B1; reference B1)"),
             ("year_2024", "2024"), ("year_2025", "2025"), ("in_sample", "In-sample B0, B2 and B3")]
    rows = []
    for scenario, label in sens:
        k5, ka = sl.loc[(scenario, FIVE)], sl.loc[(scenario, "all_cause")]
        rows.append([label, cell(scenario, "b3_minus_b0", FIVE), cell(scenario, "b3_minus_residence", FIVE),
                     f"{f2(k5['k_hat'])} ({interval(k5['k_lo_chi2'], k5['k_hi_chi2'])})",
                     cell(scenario, "b3_minus_b0", "all_cause"), cell(scenario, "b3_minus_residence", "all_cause"),
                     f"{f2(ka['k_hat'])} ({interval(ka['k_lo_chi2'], ka['k_hi_chi2'])})"])
    lines += md_table(["Scenario", "Five causes: B3 minus B0", "Five causes: B3 minus residence model",
                       "Five causes: k_hat (chi-square 95%)", "All-cause: B3 minus B0",
                       "All-cause: B3 minus residence model", "All-cause: k_hat (chi-square 95%)"], rows)
    lines += ["", "The residence model is B2, except in the B1 row (B1). Chi-square k intervals assume independent "
              "Poisson cells and are anti-conservative where the permuted 95th percentile of the statistic is above "
              "3.84 (primary table).", "", "## Checks", ""]
    diffs = fl["differences_from_structure_doc"]
    s4h = checks["stage4_outputs"]
    lines += [
        "- Flows against `docs/CENSUS2021_PRESENCE_STRUCTURE.md`: " + ", ".join(
            f"{k} {tf[k]:,} (difference {diffs[k]})" for k in STRUCTURE_TOTALS) + ".",
        f"- Independent plain-Python aggregation of the zip (csv module, row by row): per-MSOA category counts "
        f"largest absolute difference {fl['plain_python_counts_max_abs_diff']}, inflow totals differences "
        f"{fl['plain_python_inflow_diff'][0]} and {fl['plain_python_inflow_diff'][1]}, C3 (2023) largest absolute "
        f"difference {fl['plain_python_c3_2023_max_abs_diff']:.1e} ug/m3.",
        f"- Person-time conservation: the residence and workplace weights of every MSOA sum to 1 within "
        f"{fl['person_time_weights_sum_max_abs_dev_from_1']:.1e}; the flow matrix holds "
        f"{fl['flow_matrix_total']:,.0f} persons, the indicator-3 London total.",
        f"- Identity: with f = 0, C3 equals C exactly ({idn['c3_f0_equals_c']}), and the B3 log-likelihood equals "
        f"the B2 log-likelihood within {idn['loglik_b3_f0_minus_b2_max_abs']:.1e} (k = 1 and 5, every cause).",
        f"- Conservation: in sample, the borough-band totals of B0 and B3 (k = 1 and 3; primary, all bands and "
        f"scaled commuting) equal the published borough count within "
        f"{cons['in_sample_borough_total_max_abs_diff']:.1e}; leave-one-out, k = 0 equals B0 within "
        f"{cons['k0_equals_b0_max_abs_diff']:.1e}.",
        "- B2 minus B0 against stage 4: "
        + (f"{s4['rows']} rows (primary, in-sample, 2024, 2025) equal the stage 4 `loglik_comparison.csv` within "
           f"{s4['max_abs_diff']:.1e} (that file has 6 decimals)." if s4.get("status") == "compared" else f"{s4['status']}."),
        "- Stage 4 outputs: "
        + (f"the {s4h['files']} files listed in the stage 4 `checks.json` "
           f"{'match' if s4h['identical_to_recorded'] else 'do not match'} the hashes recorded there; this stage "
           "imports `evaluation.py` and writes nothing under `evaluation/`." if s4h.get("status") == "compared"
           else f"{s4h['status']}."),
        f"- Permutation maximisation: the fixed-Hessian Newton steps reproduce the profile likelihood-ratio "
        f"statistics within {max(pm['fast_vs_profile_lr_abs_diff'].values()):.1e}; the fallback optimiser ran "
        f"{pm['fallbacks']} times in {E.PERM_N * len(pm['fast_vs_profile_lr_abs_diff']):,} permuted fits.",
        "- Byte-identical rerun: `checks.json` holds the SHA-256 of every CSV and of this file, and, when an earlier "
        "run's `checks.json` is present in the output directory, whether they are unchanged "
        "(`previous_run_identical`).",
        "",
        "## Conventions",
        "",
        "- Log-likelihoods are natural logs summed over cells; a positive difference means a higher likelihood for "
        "the first model.",
        "- Percentiles: numpy percentile with linear interpolation. Floats are written with 6 decimals.",
        "- Cells, causes, years and exclusions are those of stage 4 (2023 primary; 2024 and 2025 robustness; "
        "all-cause and the four adult causes at 25+, LRI at all ages).",
        "",
        "## Known limits",
        "",
        "- Census Day (21 March 2021) fell in a national lockdown: ONS reports 31.2 percent home working against "
        "10.3 percent in 2011 (England and Wales; in London indicator 1 covers "
        f"{100 * ds['london_home_or_no_fixed_place_share_of_employed']:.1f} percent of the employed residents); "
        "furloughed people were asked about their usual travel, but ONS cannot tell how they "
        "answered; travel data below region level are noisy and carry cell key perturbation; workplace addresses "
        "were not collected for home workers, who are counted at home in one category with people who have no "
        "fixed place of work.",
        "- Only residents aged 16+ in employment can move; children (not in ODWP01EW) and everyone aged 16+ not in "
        "employment are at the residence MSOA all the time.",
        "- Static: one date, not time-varying and not hourly; the same flows are used for 2023, 2024 and 2025.",
        f"- f = {fp:.3f} is an assumption, not an estimate; the sensitivity rows show how the results move with f.",
        "- Workplaces outside London (UK, offshore and abroad) are treated as home, because the study has no "
        "exposure field outside London.",
        "- The age rule (C3 for the bands 25 to 64, C otherwise) is an assumption; the commuting share is "
        "computed over all residents aged 16+, not over the 25 to 64 population, which understates it for ages 25 "
        f"to 64 by a factor of about {rt['median']:.1f} that varies with the share aged 65+ (sensitivity row above).",
        "- The workplace MSOA exposure uses the same B2 field as the residence, so errors in the field are shared "
        "between C and C3 and the comparison of B3 with B2 is not independent of B2.",
        "- The workplace exposure C(j) is the residence-weighted B2 MSOA mean (LAEI weighted by the GHS-POP "
        "residential population), not an exposure weighted by where people work.",
        "- B3 here is a static, lockdown-dated census proxy of the protocol's B3 (enhanced exposure plus dynamic "
        "presence). Its null result does not test dynamic, hourly or crowd-monitoring presence; it is not the "
        "crowd-monitoring presence of Paper 1 and uses no crowd or mobile data. The stage 4 statement that B3 is not "
        "available now refers only to dynamic presence.",
        "- The evaluation is ecological and cross-sectional at MSOA level, exposure is correlated with deprivation, "
        f"and the design has low power, as in stage 4: the likelihood-ratio test of k = 0 has power "
        f"{ns[FIVE]['lr_power']:.3f} (five causes) and {ns['all_cause']['lr_power']:.3f} (all-cause) against B3 with "
        "k = 1 in the simulation above; the permutation-calibrated intervals are the ones to read.",
        "- There is no external validation set: the MSOA counts are for the same years as the borough counts that "
        "calibrate every model.",
        "",
    ]
    return "\n".join(lines)


def main() -> None:
    start = time.time()
    root = data_dir()
    out_dir = Path(os.environ.get("STUDY_OUT_DIR", OUT_DIR))
    checks = run(root, STAGE_DIR, out_dir, DOC_PATH)
    print(f"wrote {out_dir} and {DOC_PATH}")
    print(json.dumps({k: checks.get(k) for k in ("flows", "identity_f0", "conservation", "b2_minus_b0_vs_stage4",
                                                 "permutation_maximisation", "output_sha256",
                                                 "previous_run_identical")}, indent=1, default=float))
    print(f"run time {time.time() - start:.0f} s")


if __name__ == "__main__":
    main()
