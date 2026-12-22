"""Independent plain-Python check of the stage 8 burden numbers (standard library only: csv, gzip, math).

It recomputes, from the stage 1 to 3b output files and the parameter files, the London five-cause attributable
deaths (AD) and DALYs at central parameters for any MSOA exposure field:

    E(m, c, a)   = D(b, c, a) / sum of Pop(j, a) over the MSOAs j of borough b  x  Pop(m, a)
    PAF(m, c)    = 1 - exp(-ln(HR_c) / 10 x max(0, C_m - 5))
    AD           = sum over m, c and the bands a in scope of PAF(m, c) x E(m, c, a)
    DALY         = sum of PAF(m, c) x (E(m, c, a) x WHO loss(a) + expected YLD(m, c, a))

with the expected YLD of stage 3b (expected YLL with the WHO loss times the WHO GHE YLD to YLL ratio, file
daly/expected_yld_msoa_age.csv.gz), the bands in scope from age 25 (LRI at all ages), the hazard ratios of
config/study/burden_parameters.csv and the WHO loss of config/study/who_ghe_standard_loss.csv. Deaths of year Y take
the MSOA population of mid-Y, or of the latest earlier mid-year when mid-Y is not published (as
population.population_year_for does). It shares no code with the pipeline, so it runs on the host too
(tests/test_robustness_plain.py) and inside the stages, which compare it with their own numbers.

It also recomputes, from these points, the level and pattern decomposition of the change from one field to another.
"""
from __future__ import annotations

import csv
import gzip
import math
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
PARAMS = REPO / "config" / "study" / "burden_parameters.csv"
WHO = REPO / "config" / "study" / "who_ghe_standard_loss.csv"
LABELS = {"ihd": "IHD", "stroke": "cerebrovascular_stroke", "copd": "COPD", "lung_cancer": "lung_cancer",
          "lri": "ALRI"}
LOWEST = {"ihd": 25, "stroke": 25, "copd": 25, "lung_cancer": 25, "lri": 0}
BANDS = ["under 1", "1-4"] + [f"{a}-{a + 4}" for a in range(5, 90, 5)] + ["90+"]
C0 = 5.0


def band_low(band: str) -> int:
    return 0 if band == "under 1" else int(band.rstrip("+").split("-")[0])


class PlainBurden:
    """Expected deaths, expected YLL and expected YLD in scope per (year, MSOA, cause), from the stage files."""

    def __init__(self, stage_dir: Path, years=(2022, 2023, 2024, 2025)):
        stage_dir = Path(stage_dir)
        self.years = list(years)
        deaths = {}
        with open(stage_dir / "deaths_borough_cause_age.csv", newline="") as fh:
            for r in csv.DictReader(fh):
                if r["cause"] in LABELS and r["deaths"] != "" and int(r["year"]) in self.years:
                    deaths[(int(r["year"]), r["lad_code"], r["cause"], r["age_band"])] = float(r["deaths"])
        pop, self.lad_of = {}, {}
        with open(stage_dir / "population_msoa_age.csv", newline="") as fh:
            for r in csv.DictReader(fh):
                pop[(int(r["year"]), r["msoa_code"], r["age_band"])] = float(r["population"])
                self.lad_of[r["msoa_code"]] = r["lad_code"]
        available = sorted({k[0] for k in pop})
        self.msoas = sorted(self.lad_of)
        bpop = {}
        for (y, m, b), p in pop.items():
            bpop[(y, self.lad_of[m], b)] = bpop.get((y, self.lad_of[m], b), 0.0) + p
        with open(WHO, newline="") as fh:
            raw = {r["age_range"]: float(r["standard_life_expectancy"])
                   for r in csv.DictReader(line for line in fh if not line.startswith("#"))}
        who = {b: raw.get(b) for b in BANDS}
        who["under 1"] = (raw["neonatal"] + raw["postneonatal"]) / 2
        who["85-89"] = who["90+"] = raw["85+"]
        yld = {}
        with gzip.open(stage_dir / "daly" / "expected_yld_msoa_age.csv.gz", "rt", newline="") as fh:
            for r in csv.DictReader(fh):
                if r["cause"] in LABELS and int(r["year"]) in self.years and r["expected_yld"] != "":
                    yld[(int(r["year"]), r["msoa_code"], r["cause"], r["age_band"])] = float(r["expected_yld"])
        self.hr = {}
        with open(PARAMS, newline="") as fh:
            for r in csv.DictReader(fh):
                if r["parameter"] == "HR_per_10ug_PM25":
                    self.hr[r["cause"]] = float(r["value"]) if r["value"] else None
        self.scope = {}  # (year, msoa, cause) -> (expected deaths, expected YLL WHO, expected YLD)
        for year in self.years:
            py = max(y for y in available if y <= year)
            for m in self.msoas:
                lad = self.lad_of[m]
                for cause in LABELS:
                    e_sum = y_sum = q_sum = 0.0
                    for b in BANDS:
                        if band_low(b) < LOWEST[cause]:
                            continue
                        d = deaths.get((year, lad, cause, b))
                        bp = bpop.get((py, lad, b), 0.0)
                        if d is None or bp == 0:
                            continue
                        e = d / bp * pop[(py, m, b)]
                        e_sum += e
                        y_sum += e * who[b]
                        q_sum += yld.get((year, m, cause, b), 0.0)
                    self.scope[(year, m, cause)] = (e_sum, y_sum, q_sum)

    def points(self, year: int, conc: dict) -> dict:
        """London five-cause AD, YLL, YLD and DALY at central parameters for conc: MSOA -> exposure."""
        ad = yll = yld = 0.0
        for m in self.msoas:
            for cause, label in LABELS.items():
                beta = math.log(self.hr[label]) / 10.0
                paf = 1.0 - math.exp(-beta * max(0.0, conc[m] - C0))
                e, y_, q = self.scope[(year, m, cause)]
                ad += paf * e
                yll += paf * y_
                yld += paf * q
        return {"ad": ad, "yll": yll, "yld": yld, "daly": yll + yld}


def read_fields(path: Path, key: str = "msoa", value: str = "pm25") -> dict:
    """field -> MSOA -> value from a long CSV with columns field, msoa (key) and the value column."""
    out: dict = {}
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh):
            out.setdefault(r["field"], {})[r[key]] = float(r[value])
    return out


def wmean(conc: dict, weights: dict) -> float:
    return sum(conc[m] * weights[m] for m in weights) / sum(weights.values())


def scaled(conc: dict, weights: dict, target: float) -> dict:
    """conc scaled so that its weighted mean equals target."""
    f = target / wmean(conc, weights)
    return {m: v * f for m, v in conc.items()}


def decomposition(points: dict) -> dict:
    """Level and pattern split of the change from field A to field B, from the points of A, B, the pattern of B at
    the level of A (B_at_A) and the pattern of A at the level of B (A_at_B):
    pattern first: pattern = B_at_A - A, level = B - B_at_A; level first: level = A_at_B - A, pattern = B - A_at_B."""
    total = points["B"] - points["A"]
    pf_pattern, pf_level = points["B_at_A"] - points["A"], points["B"] - points["B_at_A"]
    lf_level, lf_pattern = points["A_at_B"] - points["A"], points["B"] - points["A_at_B"]
    return {"total": total, "pattern_first_pattern": pf_pattern, "pattern_first_level": pf_level,
            "level_first_level": lf_level, "level_first_pattern": lf_pattern,
            "level_share_pattern_first": pf_level / total if total else math.nan,
            "level_share_level_first": lf_level / total if total else math.nan}


def weights_2022(stage_dir: Path) -> dict:
    """ONS mid-2022 MSOA population, all ages."""
    out: dict = {}
    with open(Path(stage_dir) / "population_msoa_age.csv", newline="") as fh:
        for r in csv.DictReader(fh):
            if r["year"] == "2022":
                out[r["msoa_code"]] = out.get(r["msoa_code"], 0.0) + float(r["population"])
    return out


def exposure_columns(stage_dir: Path, year: int) -> dict:
    """pm25_b2, pm25_b1_cams, laei_popweighted_2022 and pm25_b2_cams_ratio per MSOA for the year (stage 2b-2)."""
    cols = ("pm25_b2", "pm25_b1_cams", "laei_popweighted_2022", "pm25_b2_cams_ratio")
    out: dict = {c: {} for c in cols}
    with open(Path(stage_dir) / "exposure_b2" / "exposure_b2_msoa_year.csv", newline="") as fh:
        for r in csv.DictReader(fh):
            if int(r["year"]) == year:
                for c in cols:
                    out[c][r["msoa"]] = float(r[c])
    return out


def b1_b2_decomposition(pb: PlainBurden, stage_dir: Path, year: int, other: dict | None = None) -> dict:
    """The level and pattern split of the change from B1 (or the field other) to B2 for AD and DALY, recomputed in
    plain Python. The LAEI pattern is laei_popweighted_2022."""
    w = weights_2022(stage_dir)
    cols = exposure_columns(stage_dir, year)
    a = other if other is not None else cols["pm25_b1_cams"]
    b2, laei = cols["pm25_b2"], cols["laei_popweighted_2022"]
    fields = {"A": a, "B": b2, "B_at_A": scaled(laei, w, wmean(a, w)), "A_at_B": scaled(a, w, wmean(b2, w))}
    pts = {k: pb.points(year, v) for k, v in fields.items()}
    return {meas: decomposition({k: pts[k][meas] for k in fields}) for meas in ("ad", "daly")} | {
        "london_mean_a": wmean(a, w), "london_mean_b2": wmean(b2, w)}
