"""Shared machinery of stage 7 (robustness of the stage 4 outcome evaluation): the inputs read from any stage-output
directory, cell-level exposure weights, and the evaluators compared in stages 7a to 7c.

Every evaluator offers the interface of src/study/evaluation.Evaluator that the stage 4 and 4c functions use
(per_borough, total, used, cells, nb, loo), so E.profile, E.slope_profile, E.joint_fit, E.compare-like steps and the
pooled wrapper of stage 4c (pooled.Pooled) run on any of them. The weight of a cell is
    log w = k beta max(0, x - C0) + gamma z_m,
with x the exposure of the MSOA (a vector over MSOAs) or, for B3, an (MSOAs x 2) array whose column 0 is used in the
bands with lower age in presence_b3.WORK_AGES and column 1 in the other bands (stage 4b's rule).

Evaluators (cell = MSOA x cause x age band of one year; D the published borough count, [lo, hi] the published set):
- MidpointLOO: stage 4 exactly, mu_m = max(0, D - s_m) P_m w_m / sum over the other MSOAs of P_j w_j, with s_m the
  middle of the MSOA's own set (shift "mid"; "lo" and "hi" subtract the ends of the set instead, the bounds of the
  correction).
- JointMultinomial: the exact probability of every published value of a borough and band, MSOA sets and the borough
  set together, under y_j independent Poisson(theta pi_j), pi_j = P_j w_j / sum P w (all MSOAs of the borough):
      P(data) = sum over t in the borough set of Poisson(t; theta) Q_t(pi),
      Q_t(pi) = P(y_j in S_j for every j | sum y = t), multinomial(t, pi),
  with the level theta of each borough and band profiled out (for an exact borough count the maximum is
  Poisson(D; D) Q_D, the same for every weight model). No MSOA count is predicted from itself.
- OtherYears: mu_m = Dbar P_m w_m / sum over all MSOAs of P_j w_j, with Dbar the borough-band rate of the other
  evaluation years (published borough counts summed over those years divided by their borough population) times
  the population of the year scored. Uses no count of the year scored.
- OthersOnly: mu_m = theta_m P_m w_m with theta_m the maximum-likelihood rate of the borough and band from the other
  MSOAs' published sets alone (interval-censored Poisson; no borough count). Degenerate (theta_m = 0) wherever every
  other MSOA is published 0, which is the rule for the cause-specific cells; run for all-cause only.
"""
from __future__ import annotations

import dataclasses
import json
import math
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import gammaln

from src.study import evaluation as E, likelihood as L, pooled as P, risk
from src.study.presence_b3 import WORK_AGES

YEARS = E.YEARS
FOUR = "pm25_four_causes"
FOUR_CAUSES = ["ihd", "stroke", "copd", "lung_cancer"]
EURO_FILE = "cams_europe_b1/exposure_cams_europe_msoa_2023.csv"
EURO_COLUMN = "pm25_nearest"
EURO_YEAR = 2023
B3_FILE = "evaluation_b3/exposure_b3_msoa_year.csv"


def stage_dir_from_env() -> Path:
    """Stage-output directory read by stage 7: STUDY_STAGE_DIR, default data/processed/study of this checkout."""
    return Path(os.environ.get("STUDY_STAGE_DIR", E.STAGE_DIR))


def members(target: str) -> list[str]:
    if target == FOUR:
        return list(FOUR_CAUSES)
    return E.members(target)


# ---------- inputs ----------

def load_context(root: Path, stage_dir: Path, params_path: Path = risk.PARAMS_PATH) -> dict:
    """The stage 4c context (stage 1 deaths, populations through population.py, B1 and B2 fields, IoD Income z) plus
    the European reanalysis field of 2023 and the B3 band fields where their stage outputs exist, and the published
    borough sets per year, cause and borough-band group."""
    ctx = P.load_context(root, stage_dir, params_path)
    msoas = ctx["msoas"]
    euro_path = stage_dir / EURO_FILE
    if euro_path.exists():
        t = pd.read_csv(euro_path).set_index("msoa_code").reindex(msoas)
        v = t[EURO_COLUMN].to_numpy(dtype=float)
        if np.isnan(v).any():
            raise ValueError("missing European reanalysis value for an MSOA")
        ctx["x"]["euro"] = {EURO_YEAR: v}
    b3_path = stage_dir / B3_FILE
    if b3_path.exists():
        t = pd.read_csv(b3_path).set_index(["year", "msoa_code"])
        ctx["x"]["b3"] = {}
        for y in YEARS:
            part = t.loc[y].reindex(msoas)
            arr = np.column_stack([part["pm25_b3"].to_numpy(float), part["pm25_b2"].to_numpy(float)])
            if np.isnan(arr).any():
                raise ValueError(f"missing B3 value for {y}")
            ctx["x"]["b3"][y] = arr
    ctx["dsets"] = {y: {c: borough_sets(ctx["up"], ctx["cells"][y][c], y, c, ctx["boroughs"]) for c in E.CAUSES}
                    for y in YEARS}
    ctx["stage_dir"] = str(stage_dir)
    return ctx


def borough_sets(up: dict, c: E.Cells, year: int, cause: str, boroughs: list[str]) -> tuple[np.ndarray, np.ndarray]:
    """(lo, hi) of the published borough set per group of c (NaN where missing)."""
    bands = E.scope_bands(cause)
    db = up["deaths_borough"]
    db = db[(db["year"] == year) & (db["cause"] == cause)].set_index(["lad_code", "age_band"])
    lo = np.full(c.n_groups, np.nan)
    hi = np.full(c.n_groups, np.nan)
    for bi, b in enumerate(boroughs):
        for ai, a in enumerate(bands):
            if (b, a) in db.index:
                r = db.loc[(b, a)]
                if not bool(r["missing"]):
                    lo[bi * len(bands) + ai] = float(r["deaths_lo"])
                    hi[bi * len(bands) + ai] = float(r["deaths_hi"])
    return lo, hi


# ---------- weights ----------

def work_column(c: E.Cells) -> np.ndarray:
    """0 for cells whose band's lower age is in WORK_AGES (B3 column), 1 otherwise."""
    bands = E.scope_bands(c.cause)
    work = np.array([WORK_AGES[0] <= risk.band_low(b) < WORK_AGES[1] for b in bands])
    return np.where(work[c.group % len(bands)], 0, 1)


def cell_logw(c: E.Cells, col: np.ndarray, x=None, k: float = 0.0, z=None, gamma: float = 0.0) -> np.ndarray:
    out = np.zeros(len(c.pop))
    if k != 0.0:
        xv = np.asarray(x, dtype=float)
        xc = xv[c.msoa] if xv.ndim == 1 else xv[c.msoa, col]
        out = out + k * c.beta * np.maximum(0.0, xc - risk.C0_PRIMARY)
    if gamma != 0.0:
        out = out + gamma * np.asarray(z, dtype=float)[c.msoa]
    return out


def flat(c: E.Cells) -> E.Cells:
    """The cells with one weight per cell (msoa index = cell index), for E.expected with cell-level weights."""
    return dataclasses.replace(c, msoa=np.arange(len(c.pop)))


class Base:
    """Common part: per-cell weights, per-borough sums, used cells (the stage 4 leave-one-out cells)."""
    loo = True
    name = "base"

    def __init__(self, cells: dict, n_boroughs: int):
        self.cells, self.nb, self.alpha = cells, n_boroughs, {}
        self.col = {cause: work_column(c) for cause, c in cells.items()}

    def logw(self, cause, x=None, k=0.0, z=None, gamma=0.0) -> np.ndarray:
        return cell_logw(self.cells[cause], self.col[cause], x, k, z, gamma)

    def cell_ll(self, cause: str, logw: np.ndarray) -> np.ndarray:
        raise NotImplementedError

    def per_borough(self, cause: str, x=None, k: float = 0.0, z=None, gamma: float = 0.0) -> np.ndarray:
        c = self.cells[cause]
        return np.bincount(c.borough, weights=self.cell_ll(cause, self.logw(cause, x, k, z, gamma)),
                           minlength=self.nb)

    def total(self, causes, x=None, k: float = 0.0, z=None, gamma: float = 0.0) -> float:
        return float(sum(self.per_borough(c, x, k, z, gamma).sum() for c in causes))

    def used(self, cause: str) -> int:
        return int(self.cells[cause].used_loo.sum())


class MidpointLOO(Base):
    """Stage 4 leave-one-out (shift 'mid'); 'lo' and 'hi' subtract the lower or upper end of the own set."""
    name = "midpoint_loo"

    def __init__(self, cells: dict, n_boroughs: int, shift: str = "mid"):
        super().__init__(cells, n_boroughs)
        self.shift = shift
        self.flat = {}
        for cause, c in cells.items():
            s = {"mid": c.mid, "lo": c.lo, "hi": c.hi}[shift]
            self.flat[cause] = dataclasses.replace(flat(c), mid=s)

    def mu(self, cause: str, logw: np.ndarray) -> np.ndarray:
        return E.expected(self.flat[cause], logw, True)

    def cell_ll(self, cause, logw):
        return E.cell_loglik(self.flat[cause], self.mu(cause, logw), True)


class OtherYears(Base):
    """Borough-band rate of the other evaluation years times the population of the year, shared by weight among all
    MSOAs of the borough (in-sample share). rate_other[cause] is the per-group rate (NaN where not available)."""
    name = "other_years"

    def __init__(self, cells: dict, n_boroughs: int, rate_other: dict):
        super().__init__(cells, n_boroughs)
        self.flat, self.dbar, self.ok = {}, {}, {}
        for cause, c in cells.items():
            p_g = np.bincount(c.group, weights=c.pop, minlength=c.n_groups)
            r = rate_other[cause]
            self.dbar[cause] = r * p_g
            self.ok[cause] = c.used_loo & np.isfinite(r[c.group])
            self.flat[cause] = flat(c)

    def mu(self, cause, logw):
        c = self.cells[cause]
        pw = c.pop * np.exp(logw)
        s = np.bincount(c.group, weights=pw, minlength=c.n_groups)[c.group]
        d = np.nan_to_num(self.dbar[cause][c.group])
        return np.where(self.ok[cause], d * pw / np.where(s > 0, s, 1.0), np.nan)

    def cell_ll(self, cause, logw):
        c = self.cells[cause]
        ok = self.ok[cause]
        ll = c.obs.loglik(np.where(ok, self.mu(cause, logw), 1.0))
        return np.where(ok, ll, 0.0)

    def used(self, cause):
        return int(self.ok[cause].sum())


def other_year_rates(cells_by_year: dict, dsets_by_year: dict, year: int) -> dict:
    """Per cause: per-group rate of the other years (published borough point values summed over the other years
    divided by the borough population summed over the same years); NaN where a borough cell of those years is
    missing or the population is 0. cells_by_year: {year: {cause: Cells}}, dsets_by_year: {year: {cause: (lo, hi)}}."""
    out = {}
    for cause in next(iter(cells_by_year.values())):
        num, den, bad = 0.0, 0.0, None
        for y, by_cause in cells_by_year.items():
            if y == year:
                continue
            c = by_cause[cause]
            lo, _ = dsets_by_year[y][cause]
            d_g = np.full(c.n_groups, np.nan)
            d_g[c.group] = c.d
            p_g = np.bincount(c.group, weights=c.pop, minlength=c.n_groups)
            miss = np.isnan(lo) | np.isnan(d_g)
            bad = miss if bad is None else (bad | miss)
            num = num + np.nan_to_num(d_g)
            den = den + p_g
        out[cause] = np.where(bad | (den <= 0), np.nan, num / np.where(den > 0, den, 1.0))
    return out


# ---------- joint multinomial ----------

THETA_GRID = np.geomspace(1e-3, 80.0, 120)
MAX_W = 5  # widest MSOA set: 0 to 4 or 3 to 7 (LRI), offsets 0..4


def log_pois(t, mu):
    t = np.asarray(t, dtype=float)
    mu = np.maximum(np.asarray(mu, dtype=float), L.MU_FLOOR)
    return t * np.log(mu) - mu - gammaln(t + 1.0)


@dataclasses.dataclass
class JointPrep:
    gid: np.ndarray        # used group ids
    gpos: np.ndarray       # group id -> row in gid (-1 if unused)
    in_used: np.ndarray    # per cell: its group is used
    slo: np.ndarray        # per used group: sum of member lower bounds
    tvals: np.ndarray      # (used groups, MAX_W) feasible borough totals, -1 padded
    exact: np.ndarray      # per used group: one feasible total
    theta: np.ndarray      # per used group: Poisson level used to build the conditional
    rounded: np.ndarray    # (used groups, max rounded members) cell index, -1 padded
    width: np.ndarray      # per cell
    length: int
    inconsistent: int
    borough: np.ndarray    # per used group


def joint_prep(c: E.Cells, dlo: np.ndarray, dhi: np.ndarray) -> JointPrep:
    width = (c.hi - c.lo).astype(int)
    n_members = np.bincount(c.group, minlength=c.n_groups)
    n_used = np.bincount(c.group, weights=c.used_in.astype(float), minlength=c.n_groups)
    ok = (n_members > 0) & (n_used == n_members) & np.isfinite(dlo) & np.isfinite(dhi)
    slo = np.bincount(c.group, weights=c.lo, minlength=c.n_groups)
    sw = np.bincount(c.group, weights=width, minlength=c.n_groups)
    tlo = np.maximum(np.nan_to_num(dlo), slo)
    thi = np.minimum(np.nan_to_num(dhi), slo + sw)
    inconsistent = ok & (tlo > thi)
    ok &= ~inconsistent
    gid = np.nonzero(ok)[0]
    gpos = np.full(c.n_groups, -1)
    gpos[gid] = np.arange(len(gid))
    nt = (thi - tlo + 1).astype(int)
    if (nt[gid] > MAX_W).any():
        raise ValueError("borough set wider than five values")
    tvals = np.full((len(gid), MAX_W), -1.0)
    for i in range(MAX_W):
        sel = nt[gid] > i
        tvals[sel, i] = tlo[gid][sel] + i
    in_used = ok[c.group]
    rnd = np.nonzero(in_used & (width > 0))[0]
    rows = gpos[c.group[rnd]]
    order = np.lexsort((rnd, rows))
    rnd, rows = rnd[order], rows[order]
    counts = np.bincount(rows, minlength=len(gid))
    rank = np.arange(len(rnd)) - np.repeat(np.cumsum(counts) - counts, counts)
    rounded = np.full((len(gid), int(counts.max()) if len(counts) else 0), -1)
    rounded[rows, rank] = rnd
    length = int((thi[gid] - slo[gid]).max()) + 1 if len(gid) else 1
    theta = np.maximum((tlo[gid] + thi[gid]) / 2.0, 0.5)
    borough = np.zeros(c.n_groups, dtype=int)
    borough[c.group] = c.borough
    return JointPrep(gid=gid, gpos=gpos, in_used=in_used, slo=slo[gid], tvals=tvals, exact=(nt[gid] == 1),
                     theta=theta, rounded=rounded, width=width, length=length, inconsistent=int(inconsistent.sum()),
                     borough=borough[gid])


def conditional_logq(c: E.Cells, prep: JointPrep, logw: np.ndarray, obs=None) -> np.ndarray:
    """(used groups, MAX_W) log Q_t for the feasible totals t (NaN for padding). obs (default c.obs) gives
    log P(S_j) per cell and must accept a mean vector."""
    obs = obs or c.obs
    a = c.pop * np.exp(logw)
    a_g = np.bincount(c.group, weights=a, minlength=c.n_groups)
    pos = prep.gpos[c.group]
    theta_c = np.where(prep.in_used, prep.theta[np.maximum(pos, 0)], 1.0)
    mu = np.where(prep.in_used, theta_c * a / np.where(a_g[c.group] > 0, a_g[c.group], 1.0), 1.0)
    mu = np.maximum(mu, L.MU_FLOOR)
    lp = obs.loglik(mu)
    sum_lp = np.bincount(np.maximum(pos, 0), weights=np.where(prep.in_used, lp, 0.0), minlength=len(prep.gid))
    dist = np.zeros((len(prep.gid), prep.length))
    dist[:, 0] = 1.0
    if prep.rounded.shape[1]:
        mask = prep.rounded >= 0
        rnd = prep.rounded[mask]
        kw = int(prep.width[rnd].max()) + 1
        steps = np.arange(kw)
        kk = c.lo[rnd][:, None] + steps[None, :]
        ker = np.exp(kk * np.log(mu[rnd])[:, None] - mu[rnd][:, None] - gammaln(kk + 1.0) - lp[rnd][:, None])
        ker = np.where(steps[None, :] <= prep.width[rnd][:, None], ker, 0.0)
        ker = np.vstack([ker, np.eye(1, kw)])          # last row: identity (no member at this rank)
        rpos = np.full(prep.rounded.shape, len(rnd))
        rpos[mask] = np.arange(len(rnd))
        for r in range(prep.rounded.shape[1]):
            kr = ker[rpos[:, r]]
            new = dist * kr[:, [0]]
            for i in range(1, min(kw, prep.length)):
                new[:, i:] += dist[:, :-i] * kr[:, [i]]
            dist = new
    off = (prep.tvals - prep.slo[:, None]).astype(int)
    valid = prep.tvals >= 0
    val = np.take_along_axis(dist, np.clip(off, 0, prep.length - 1), axis=1)
    with np.errstate(divide="ignore"):
        logq = sum_lp[:, None] + np.log(val) - log_pois(np.maximum(prep.tvals, 0.0), prep.theta[:, None])
    return np.where(valid, logq, np.nan)


def profile_theta(logq: np.ndarray, tvals: np.ndarray, exact: np.ndarray) -> np.ndarray:
    """max over theta of log sum_t Poisson(t; theta) exp(logq_t) per group (closed form for one feasible total)."""
    out = np.empty(len(logq))
    t0 = tvals[:, 0]
    out[exact] = log_pois(t0[exact], np.maximum(t0[exact], L.MU_FLOOR)) + logq[exact, 0]
    out[exact & (t0 == 0)] = logq[exact & (t0 == 0), 0]
    r = np.nonzero(~exact)[0]
    if r.size:
        tv = np.maximum(tvals[r], 0.0)
        valid = tvals[r] >= 0
        base = np.where(valid, logq[r] - gammaln(tv + 1.0), -np.inf)

        def weights(phi):
            lp = tv * phi[:, None] - np.exp(phi)[:, None] + base
            top = lp.max(axis=1)
            e = np.exp(lp - top[:, None])
            s_ = e.sum(axis=1)
            return top + np.log(s_), e / s_[:, None]
        lo_phi, hi_phi = math.log(THETA_GRID[0]), math.log(THETA_GRID[-1])
        # start: the mean feasible total weighted by Q_t; then EM (theta <- E_w[t], monotone in f) and Newton steps
        # in log theta (f' = E_w[t] - theta, f'' = Var_w[t] - theta) accepted only when they increase f.
        q = np.where(valid, np.exp(logq[r] - np.nanmax(np.where(valid, logq[r], -np.inf), axis=1)[:, None]), 0.0)
        phi = np.log(np.clip((q * tv).sum(axis=1) / q.sum(axis=1), THETA_GRID[0], THETA_GRID[-1]))
        for _ in range(30):
            _, w = weights(phi)
            phi = np.log(np.clip((w * tv).sum(axis=1), THETA_GRID[0], THETA_GRID[-1]))
        fval, w = weights(phi)
        for _ in range(8):
            m1 = (w * tv).sum(axis=1)
            var = (w * tv ** 2).sum(axis=1) - m1 ** 2
            th = np.exp(phi)
            g, h = m1 - th, var - th
            step = np.where(h < 0, np.clip(-g / np.where(h < 0, h, -1.0), -1.0, 1.0), 0.0)
            cand = np.clip(phi + step, lo_phi, hi_phi)
            fc, wc = weights(cand)
            better = fc > fval
            phi = np.where(better, cand, phi)
            fval = np.where(better, fc, fval)
            w = np.where(better[:, None], wc, w)
        out[r] = fval
    return out


class JointMultinomial(Base):
    """Exact likelihood of the published MSOA and borough sets of every borough and band (theta profiled out)."""
    name = "joint_multinomial"

    def __init__(self, cells: dict, n_boroughs: int, dsets: dict, obs: dict | None = None):
        super().__init__(cells, n_boroughs)
        self.prep = {cause: joint_prep(c, *dsets[cause]) for cause, c in cells.items()}
        self.obs = obs or {}

    def group_ll(self, cause: str, logw: np.ndarray) -> np.ndarray:
        c, p = self.cells[cause], self.prep[cause]
        return profile_theta(conditional_logq(c, p, logw, self.obs.get(cause)), p.tvals, p.exact)

    def per_borough(self, cause, x=None, k=0.0, z=None, gamma=0.0):
        p = self.prep[cause]
        return np.bincount(p.borough, weights=self.group_ll(cause, self.logw(cause, x, k, z, gamma)),
                           minlength=self.nb)

    def used(self, cause):
        return int(self.prep[cause].in_used.sum())


# ---------- others only ----------

class OthersOnly(Base):
    """mu_m = theta_m P_m w_m, theta_m the interval-censored Poisson MLE of the borough-band rate from the other
    MSOAs' published sets (no borough count), found by bisection of the score in log theta."""
    name = "others_only"

    def __init__(self, cells: dict, n_boroughs: int, iters: int = 60):
        super().__init__(cells, n_boroughs)
        self.iters = iters
        self.mat = {}
        for cause, c in cells.items():
            n = np.bincount(c.group, minlength=c.n_groups)
            order = np.argsort(c.group, kind="mergesort")
            start = np.cumsum(n) - n
            rank = np.empty(len(c.pop), dtype=int)
            rank[order] = np.arange(len(c.pop)) - start[c.group[order]]
            m = np.full((c.n_groups, int(n.max())), -1)
            m[c.group, rank] = np.arange(len(c.pop))
            self.mat[cause] = m

    def theta_others(self, cause: str, logw: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Per cell: the MLE of the rate from the other cells of its group, and whether it is at 0 (every other
        set contains 0 and the likelihood increases as theta falls)."""
        c = self.cells[cause]
        a = c.pop * np.exp(logw)
        mat = self.mat[cause][c.group]                      # (cells, members) of the cell's group
        other = (mat >= 0) & (mat != np.arange(len(c.pop))[:, None]) & c.used_in[np.maximum(mat, 0)]
        idx = np.maximum(mat, 0)
        lo, hi, aa = c.lo[idx], c.hi[idx], a[idx]
        sets = L.RoundedCells(lo.ravel(), hi.ravel())

        def score(phi):
            """d/d log theta of the log-likelihood of the other sets: sum mu (p(lo - 1) - p(hi)) / P(set)."""
            mu = np.maximum(np.exp(phi)[:, None] * aa, L.MU_FLOOR)
            p_lo1 = np.where(lo > 0, np.exp(log_pois(np.maximum(lo - 1, 0), mu)), 0.0)
            p_hi = np.exp(log_pois(hi, mu))
            lp = sets.loglik(mu.ravel()).reshape(mu.shape)
            s = mu * (p_lo1 - p_hi) * np.exp(-lp)
            return np.where(other, s, 0.0).sum(axis=1)

        lo_phi = np.full(len(c.pop), math.log(1e-9))
        hi_phi = np.full(len(c.pop), math.log(1e3))
        at_zero = score(lo_phi) <= 0
        for _ in range(self.iters):
            mid = (lo_phi + hi_phi) / 2.0
            up = score(mid) > 0
            lo_phi = np.where(up, mid, lo_phi)
            hi_phi = np.where(up, hi_phi, mid)
        theta = np.where(at_zero, 0.0, np.exp((lo_phi + hi_phi) / 2.0))
        return theta, at_zero

    def mu(self, cause, logw):
        c = self.cells[cause]
        theta, _ = self.theta_others(cause, logw)
        return np.where(c.used_loo, theta * c.pop * np.exp(logw), np.nan)

    def cell_ll(self, cause, logw):
        c = self.cells[cause]
        return E.cell_loglik(c, self.mu(cause, logw), True)


# ---------- misc ----------

def json_default(v):
    if isinstance(v, (np.integer,)):
        return int(v)
    if isinstance(v, (np.floating,)):
        return float(v)
    if isinstance(v, np.ndarray):
        return v.tolist()
    if isinstance(v, (np.bool_,)):
        return bool(v)
    raise TypeError(type(v))


def clean(v):
    """NaN and numpy scalars to JSON values (NaN -> null, floats to 10 significant digits), recursively."""
    if isinstance(v, dict):
        return {str(k): clean(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [clean(x) for x in v]
    if isinstance(v, np.ndarray):
        return [clean(x) for x in v.tolist()]
    if isinstance(v, (np.bool_, bool)):
        return bool(v)
    if isinstance(v, (np.integer,)):
        return int(v)
    if isinstance(v, (float, np.floating)):
        return None if math.isnan(float(v)) else float(f"{float(v):.10g}")
    return v


def write_json(path: Path, data: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(clean(data), indent=1, sort_keys=True, default=json_default) + "\n")


# ---------- profiles, permutation calibration (any evaluator, one year or pooled) ----------

def permute_field(x, perm: np.ndarray):
    """The same MSOA permutation for a vector, an (MSOAs x 2) array or a {year: field} dict."""
    if isinstance(x, dict):
        return {y: np.asarray(v)[perm] for y, v in x.items()}
    return np.asarray(x)[perm]


def slope_fit(ev, causes: list, x) -> dict:
    """Profile of k (no deprivation) on the stage 4 grid with the chi-square interval."""
    fn = lambda k: ev.total(causes, x, k)  # noqa: E731
    out = E.profile(fn, E.k_grid())
    out.update({"ll_k0": fn(0.0), "ll_k1": fn(1.0), "fn": fn})
    return out


def k_target(ev, causes: list, x, s: dict, label: dict) -> dict:
    make = lambda xx, causes=causes: (lambda p: ev.total(causes, xx, float(p[0])))  # noqa: E731
    h, hess = E.scaled_hessian(make(x), np.array([s["hat"]]), np.array([0.5]))
    return {**label, "kind": "k", "make": make, "x": x, "h": h, "hess": hess, "p0": np.array([s["hat"]]),
            "base": s["ll_k0"], "observed_lr": 2.0 * max(0.0, s["ll_max"] - s["ll_k0"])}


def joint_target(ev, causes: list, x, z, j: dict, base: float, label: dict) -> dict:
    make = lambda xx, causes=causes: (lambda p: ev.total(causes, xx, float(p[0]), z, float(p[1])))  # noqa: E731
    p_hat = np.array([j["k_hat"], j["gamma_hat"]])
    h, hess = E.scaled_hessian(make(x), p_hat, np.array([0.5, 0.002]))
    return {**label, "kind": "joint", "make": make, "x": x, "h": h, "hess": hess, "p0": p_hat, "base": base,
            "observed_lr": 2.0 * max(0.0, j["loglik"] - base)}


def gain_target(ev, causes: list, x, label: dict) -> dict:
    """B (exposure at k = 1) minus B0: the negative-control statistic."""
    base = ev.total(causes)
    return {**label, "kind": "gain", "make": lambda xx: (lambda p: ev.total(causes, xx, 1.0)), "x": x,
            "base": base, "observed": ev.total(causes, x, 1.0) - base}


_PSTATE: dict = {}


def _perm_worker(rep: int) -> list:
    perm = _PSTATE["perms"][rep]
    rows = []
    for i, t in enumerate(_PSTATE["targets"]):
        f = t["make"](permute_field(t["x"], perm))
        if t["kind"] == "gain":
            rows.append((rep, i, f(None) - t["base"], math.nan, 0))
            continue
        p, top, fell = E.maximise(f, np.r_[0.0, t["p0"][1:]], t["h"], t["hess"])
        rows.append((rep, i, 2.0 * max(0.0, top - t["base"]), float(p[0]), int(fell)))
    return rows


def run_permutations(targets: list, perms: list) -> tuple[list, int]:
    """Statistic of every target under every permutation (fork workers via stage 4c's parallel_map)."""
    _PSTATE.update({"targets": targets, "perms": perms})
    parts = P.parallel_map(_perm_worker, list(range(len(perms))), {})
    rows = [r for part in parts for r in part]
    return rows, int(sum(r[4] for r in rows))


def calibrate(t: dict, values: np.ndarray) -> dict:
    crit = float(E.stats.chi2.ppf(0.95, 1))
    if t["kind"] == "gain":
        return {"observed": t["observed"], "p_permutation": (1 + int((values >= t["observed"] - 1e-12).sum()))
                / (1 + len(values)), "perm_p2_5": float(np.percentile(values, 2.5)),
                "perm_p97_5": float(np.percentile(values, 97.5))}
    obs = t["observed_lr"]
    return {"observed_lr": obs, "p_nominal": float(E.stats.chi2.sf(obs, 1)),
            "p_permutation": (1 + int((values >= obs - 1e-9).sum())) / (1 + len(values)),
            "perm_lr_q95": float(np.percentile(values, 95)), "perm_share_above_3_84": float((values > crit).mean())}


# ---------- simulation of published data ----------

def lri_split_borough(root: Path, boroughs: list[str], years=YEARS) -> dict:
    """Share of J09-J18 in LRI per age band: published borough values of J09-J18 over those of J09-J18 plus
    J20-J22, London boroughs, the given years (bands with no published LRI death get the all-band share)."""
    from src.study import mortality
    la = mortality.load_deaths("la", root)
    la = la[la["year"].isin(years) & la["area_code"].isin(boroughs) & ~la["missing"]]
    g = la[la["nomis_cause"].isin(["J09-J18", "J20-J22"])].pivot_table(
        index="age_band", columns="nomis_cause", values="deaths", aggfunc="sum")
    tot = g["J09-J18"] + g["J20-J22"]
    overall = float(g["J09-J18"].sum() / tot.sum())
    return {"by_band": {b: (float(g.loc[b, "J09-J18"] / tot[b]) if tot.get(b, 0) > 0 else overall)
                        for b in g.index}, "overall": overall}


@dataclasses.dataclass
class Published:
    cells: E.Cells          # MSOA sets of the simulated counts, borough point value d
    dlo: np.ndarray          # borough set per group
    dhi: np.ndarray
    y: np.ndarray            # true MSOA counts
    t: np.ndarray            # true borough totals per group


def publish(c: E.Cells, y: np.ndarray, split: np.ndarray | None = None, rng=None) -> Published:
    """Publish simulated true counts as Nomis does: MSOA and borough cells rounded with the single-group rule;
    for LRI (split given: per-cell share of J09-J18) the counts are split binomially into the two ICD groups, each
    group is rounded at MSOA and borough level, and the bounds and values of the two groups add."""
    if split is None:
        t = np.bincount(c.group, weights=y, minlength=c.n_groups)
        pb, blo, bhi = L.nomis_round(t)
        _, lo, hi = L.nomis_round(y)
    else:
        y1 = rng.binomial(y.astype(np.int64), split).astype(float)
        y2 = y - y1
        t1 = np.bincount(c.group, weights=y1, minlength=c.n_groups)
        t2 = np.bincount(c.group, weights=y2, minlength=c.n_groups)
        t = t1 + t2
        p1, l1, h1 = L.nomis_round(t1)
        p2, l2, h2 = L.nomis_round(t2)
        pb, blo, bhi = p1 + p2, l1 + l2, h1 + h2
        _, a1, b1 = L.nomis_round(y1)
        _, a2, b2 = L.nomis_round(y2)
        lo, hi = a1 + a2, b1 + b2
    cells = dataclasses.replace(c, d=pb[c.group], lo=lo, hi=hi, mid=(lo + hi) / 2.0, obs=L.RoundedCells(lo, hi))
    return Published(cells=cells, dlo=blo, dhi=bhi, y=y, t=t)


def oracle_cells(pub: Published) -> E.Cells:
    """Cells whose leave-one-out remainder is the true count of the other MSOAs (d = true total, mid = own count)."""
    c = pub.cells
    return dataclasses.replace(c, d=pub.t[c.group], mid=pub.y.astype(float))


def in_sample_means(c: E.Cells, logw_msoa: np.ndarray) -> np.ndarray:
    """Stage 4's simulation truth: D_b P_m w_m / sum over all MSOAs of the borough (0 where the cell is unused)."""
    return np.nan_to_num(E.expected(c, logw_msoa, loo=False), nan=0.0)
