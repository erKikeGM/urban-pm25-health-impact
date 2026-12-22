"""Stage 2b-1 monitors: the LAQN and AURN readers, screening, the 18 of 24 daily rule, the 90 percent
annual rule, deduplication, the time-shift detection and the validation statistics on synthetic data,
and observed facts of the landed files."""
from __future__ import annotations

import gzip
import json
import math
import tempfile
import unittest
from pathlib import Path

from tests.study._stage1 import needs_study, require

try:
    import numpy as np
    import pandas as pd

    from src.study import exposure_cams as C
    from src.study import monitors_v2 as W
    from src.study import monitors_v2_inputs as I
    from src.study import validate_cams_v2 as VV
except ImportError:
    np = pd = C = W = I = VV = None

AURN_HEADER = [
    "Data supplied by UK-AIR on 1/5/2026",
    "All Data GMT hour ending ",
    "Status: R =Ratified P=Provisional,P*=As supplied",
    ",,London Test Site,,,,,,,,,",
    'Date,time,"Nitric oxide",status,unit,"Non-volatile PM<sub>2.5</sub> (Hourly measured)",status,unit,'
    '"PM<sub>2.5</sub> particulate matter (Hourly measured)",status,unit',
    " ",
]


def hours(source: str, site: str, start: str, values, status="R") -> pd.DataFrame:
    """Hourly rows from a start time, one per value."""
    return pd.DataFrame({"source": source, "source_site": site,
                         "start": pd.date_range(start, periods=len(values), freq="h"),
                         "value": np.asarray(values, dtype="float64"), "status": status})


@needs_study
class ReaderTests(unittest.TestCase):
    def test_laqn_empty_values(self):
        doc = {"RawAQData": {"@SiteCode": "XX1", "@SpeciesCode": "PM25", "Data": [
            {"@MeasurementDateGMT": "2020-02-29 00:00:00", "@Value": "11"},
            {"@MeasurementDateGMT": "2020-02-29 01:00:00", "@Value": ""},
            {"@MeasurementDateGMT": "2020-02-29 02:00:00", "@Value": "-1.5"}]}}
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "laqn_XX1_PM25_2020-01-01_2021-01-01.json"
            path.write_text(json.dumps(doc))
            frame, info = W.read_laqn(path)
        self.assertEqual(info, {"site_code": "XX1", "records": 3, "with_value": 2})
        self.assertEqual(frame["value"].tolist(), [11.0, -1.5])
        self.assertEqual(frame["start"].tolist(), [pd.Timestamp("2020-02-29 00:00"), pd.Timestamp("2020-02-29 02:00")])
        self.assertEqual(set(frame["source"]), {W.LAQN})

    def test_aurn_header_status_and_empty_cells(self):
        rows = ["31-12-2023,23:00,1.0,R,ugm-3,2.0,R,ugm-3,5.500,R,ugm-3 (Ref.eq)",
                "31-12-2023,24:00,1.0,R,ugm-3,2.0,R,ugm-3,6.000,P,ugm-3 (Ref.eq)",
                "01-01-2024,01:00,1.0,R,ugm-3,,,,,,",
                "01-01-2024,02:00,1.0,R,ugm-3,2.0,R,ugm-3,7.250,P*,ugm-3 (Ref.eq)"]
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "TST_2023.csv"
            path.write_text("\n".join(AURN_HEADER + rows) + "\n")
            frame, info = W.read_aurn(path)
            no_pm = Path(tmp) / "NOP_2023.csv"
            no_pm.write_text("\n".join(AURN_HEADER[:4] + ['Date,time,"Nitric oxide",status,unit', " "]
                                       + ["01-01-2023,01:00,1.0,R,ugm-3"]) + "\n")
            empty, info_no = W.read_aurn(no_pm)
        self.assertEqual((info["site_code"], info["site_name"], info["records"], info["with_value"]),
                         ("TST", "London Test Site", 4, 3))
        self.assertEqual(frame["value"].tolist(), [5.5, 6.0, 7.25])  # the PM2.5 column, not the non-volatile one
        self.assertEqual(frame["status"].tolist(), ["R", "P", "P*"])
        # hour ending: 23:00 is the hour from 22:00; 24:00 of 31 December is the hour from 23:00 of that date
        self.assertEqual(frame["start"].tolist(), [pd.Timestamp("2023-12-31 22:00"), pd.Timestamp("2023-12-31 23:00"),
                                                   pd.Timestamp("2024-01-01 01:00")])
        self.assertFalse(info_no["has_pm25"])
        self.assertTrue(empty.empty)

    def test_aurn_requires_hour_ending_statement(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "TST_2023.csv"
            path.write_text("\n".join([AURN_HEADER[0], "All Data GMT hour beginning"] + AURN_HEADER[2:]) + "\n")
            with self.assertRaises(ValueError):
                W.read_aurn(path)


@needs_study
class ScreeningTests(unittest.TestCase):
    def test_thresholds_and_counts(self):
        frame = pd.concat([hours(W.LAQN, "A", "2021-01-01", [-0.1, 0.0, 500.0, 500.1], status=""),
                           hours(W.AURN, "B", "2021-01-01", [10.0, 11.0, 12.0, -3.0], status=["R", "P", "P*", "P"])],
                          ignore_index=True)
        reasons = W.screen_reasons(frame)
        self.assertEqual(reasons.tolist(), ["below_0", "", "", "above_500", "", "aurn_provisional", "aurn_as_supplied",
                                            "below_0"])
        self.assertEqual([int(W.kept(reasons, s).sum()) for s in W.SCENARIOS], [8, 5, 3])
        self.assertEqual(frame.loc[W.kept(reasons, "S2"), "value"].tolist(), [0.0, 500.0, 10.0])
        self.assertEqual((W.LOWER_LIMIT, W.UPPER_LIMIT), (0.0, 500.0))

    def test_daily_18_of_24(self):
        frame = pd.concat([hours(W.LAQN, "A", "2021-03-01", np.arange(18.0)),
                           hours(W.LAQN, "A", "2021-03-02", np.ones(17)),
                           hours(W.AURN, "B", "2021-03-01", np.ones(24), status=["R"] * 23 + ["P"])],
                          ignore_index=True)
        out = W.daily_means(frame).set_index(["source_site", "date"])
        self.assertEqual(out.loc[("A", "2021-03-01"), "n_hours"], 18)
        self.assertTrue(out.loc[("A", "2021-03-01"), "valid"])
        self.assertAlmostEqual(out.loc[("A", "2021-03-01"), "value"], 8.5)
        self.assertFalse(out.loc[("A", "2021-03-02"), "valid"])
        self.assertFalse(out.loc[("B", "2021-03-01"), "ratified"])
        # a UTC day is the hours starting 00:00 to 23:00: hour 23:00 belongs to the day, 24:00 to the next
        split = W.daily_means(hours(W.LAQN, "C", "2021-03-01 23:00", [1.0, 3.0]))
        self.assertEqual(split["date"].tolist(), ["2021-03-01", "2021-03-02"])

    def test_annual_90_percent_and_leap_year(self):
        def days(year, n):
            return pd.DataFrame({"site": "A", "date": pd.date_range(f"{year}-01-01", periods=n).strftime("%Y-%m-%d"),
                                 "source": W.LAQN, "value": 2.0, "valid": True, "primary": "LAQN A",
                                 "primary_by": "precedence", "from_primary": True})
        frame = pd.concat([days(2019, 329), days(2020, 329), days(2021, 328)], ignore_index=True)
        frame.loc[0, "value"] = 331.0
        out = W.annual(frame, ["A", "B"], years=(2019, 2020, 2021)).set_index(["site", "year"])
        self.assertTrue(out.loc[("A", 2019), "passes_90"])  # 0.9 * 365 = 328.5
        self.assertFalse(out.loc[("A", 2020), "passes_90"])  # 0.9 * 366 = 329.4
        self.assertTrue(out.loc[("A", 2020), "passes_75"])
        self.assertFalse(out.loc[("A", 2021), "passes_90"])
        self.assertAlmostEqual(out.loc[("A", 2019), "pm25"], (331 + 2 * 328) / 329)
        self.assertEqual(out.loc[("A", 2019), "source_mix"], W.LAQN)
        self.assertEqual(out.loc[("B", 2019), "valid_days"], 0)
        self.assertTrue(math.isnan(out.loc[("B", 2019), "pm25"]))
        leap = days(2020, 330)
        self.assertTrue(W.annual(leap, ["A"], years=(2020,))["passes_90"].iloc[0])


@needs_study
class DeduplicationTests(unittest.TestCase):
    def test_precedence(self):
        mapping = pd.DataFrame({"source": [W.AURN, W.LAQN, W.OPENAQ], "source_site": ["X", "L", "9"],
                                "site": ["L", "L", "L"]})

        def row(source, date, value, valid=True, ratified=False):
            return {"source": source, "source_site": {W.AURN: "X", W.LAQN: "L", W.OPENAQ: "9"}[source],
                    "date": date, "n_hours": 24, "value": value, "ratified": ratified, "valid": valid}
        daily = pd.DataFrame([
            row(W.AURN, "2022-01-01", 1.0, ratified=True), row(W.LAQN, "2022-01-01", 2.0), row(W.OPENAQ, "2022-01-01", 3.0),
            row(W.AURN, "2022-01-02", 1.0, ratified=False), row(W.LAQN, "2022-01-02", 2.0),
            row(W.AURN, "2022-01-03", 1.0, ratified=False), row(W.OPENAQ, "2022-01-03", 3.0),
            row(W.AURN, "2022-01-04", 1.0, valid=False, ratified=True), row(W.OPENAQ, "2022-01-04", 3.0),
            row(W.AURN, "2022-01-05", 1.0, valid=False, ratified=True), row(W.LAQN, "2022-01-05", 2.0, valid=False),
        ])
        out = W.composite(daily, mapping, "all").set_index("date")
        self.assertEqual(out["source"].tolist(), [W.AURN, W.LAQN, W.AURN, W.OPENAQ, W.AURN])
        self.assertEqual(out["valid"].tolist(), [True, True, True, True, False])
        self.assertEqual(set(out["site"]), {"L"})

    def test_site_map_50_m(self):
        meta = pd.DataFrame({"site_code": ["L1", "L2", "MY"], "site_name": ["a", "b", "c"],
                             "site_type": ["Roadside", "Kerbside", "Kerbside"], "lat": [51.5, 51.6, 51.4],
                             "lon": [-0.1, -0.2, -0.3], "date_closed": ""})
        east, north = C.TO_BNG.transform(-0.1, 51.5)
        lon30, lat30 = C.TO_WGS84.transform(east + 30.0, north)
        lon80, lat80 = C.TO_WGS84.transform(east + 80.0, north)
        aurn = pd.DataFrame({"site_code": ["L2", "AN", "FAR", "NOC"], "lat": [51.6, lat30, lat80, np.nan],
                             "lon": [-0.2, lon30, lon80, np.nan]})
        openaq = pd.DataFrame({"location_id": [5, 6], "lat": [lat80, 51.0], "lon": [lon80, 0.0]})
        out = W.site_map(["L1", "L2"], aurn, openaq, meta).set_index(["source", "source_site"])["site"]
        alias = W.site_map(["L1", "CR8"], pd.DataFrame({"site_code": ["LONM"], "lat": [np.nan], "lon": [np.nan]}),
                           openaq.iloc[:0], meta.assign(site_code=["L1", "CR8", "MY"]))
        self.assertEqual(alias.set_index("source_site").loc["LONM", ["site", "rule"]].tolist(), ["CR8", "name_alias"])
        self.assertEqual(out[(W.AURN, "L2")], "L2")  # same code
        self.assertEqual(out[(W.AURN, "AN")], "L1")  # 30 m from L1
        self.assertEqual(out[(W.AURN, "FAR")], "FAR")  # 80 m: its own site
        self.assertEqual(out[(W.AURN, "NOC")], "NOC")  # no coordinates
        self.assertEqual(out[(W.OPENAQ, "5")], "FAR")  # nearest site within 50 m, an AURN site
        self.assertEqual(out[(W.OPENAQ, "6")], "OAQ6")

    def test_unmatched_aurn_duplicate_merged_and_other_kept_apart(self):
        rng = np.random.default_rng(3)
        laqn = rng.uniform(1, 40, 4000).round(1)
        hourly = pd.concat([
            hours(W.LAQN, "L1", "2021-11-01", laqn, status=""),
            hours(W.AURN, "AX", "2021-11-01", laqn[:1200] + 0.02),  # repeats L1 within 0.05 over 1,200 hours
            hours(W.AURN, "AY", "2021-11-01", rng.uniform(1, 40, 3000)),  # not a duplicate
            # identical in 2021 (1,464 hours), scaled by 0.9 in 2022: below half identical overall, joined by 2021
            hours(W.AURN, "AZ", "2021-11-01", np.concatenate([laqn[:1464], laqn[1464:] * 0.9])),
        ], ignore_index=True)
        matches = W.identical_matches(hourly).set_index("aurn")
        self.assertEqual(matches.loc["AX", "share_identical"], 1.0)
        self.assertLess(matches.loc["AY", "share_identical"], 0.5)
        self.assertLess(matches.loc["AZ", "share_identical"], 0.5)
        self.assertEqual((matches.loc["AZ", "best_year"], matches.loc["AZ", "best_year_share"]), (2021, 1.0))
        duplicates = W.duplicate_of(matches.reset_index())
        self.assertEqual(duplicates, {"AX": "L1", "AZ": "L1"})
        # 999 identical hours are not enough (MIN_COMMON_HOURS 1,000)
        short = pd.concat([hours(W.LAQN, "L1", "2021-01-01", laqn[:999], status=""),
                           hours(W.AURN, "AS", "2021-01-01", laqn[:999])], ignore_index=True)
        self.assertEqual(W.duplicate_of(W.identical_matches(short)), {})
        meta = pd.DataFrame({"site_code": ["L1"], "site_name": ["a"], "site_type": ["Roadside"], "lat": [51.5],
                             "lon": [-0.1], "date_closed": ""})
        aurn = pd.DataFrame({"site_code": ["AX", "AY", "AZ"], "lat": np.nan, "lon": np.nan})
        out = W.site_map(["L1"], aurn, pd.DataFrame(columns=["location_id", "lat", "lon"]), meta, duplicates)
        out = out.set_index("source_site")
        self.assertEqual(out.loc[["AX", "AY", "AZ"], "site"].tolist(), ["L1", "AY", "L1"])
        self.assertEqual(out.loc["AX", "rule"], "identical_values")
        self.assertEqual(out.loc["AY", "rule"], "own")

    def test_coincident_laqn_series(self):
        east, north = C.TO_BNG.transform(-0.1, 51.5)
        lon5, lat5 = C.TO_WGS84.transform(east + 5.0, north)
        lon20, lat20 = C.TO_WGS84.transform(east + 20.0, north)
        meta = pd.DataFrame({"site_code": ["B1", "A1", "C1"], "lat": [lat5, 51.5, lat20], "lon": [lon5, -0.1, lon20]})
        self.assertEqual(W.laqn_stations(["A1", "B1", "C1"], meta), {"A1": "A1", "B1": "A1", "C1": "C1"})
        self.assertEqual(W.laqn_stations(["A1", "B1", "C1"], meta, -1.0), {"A1": "A1", "B1": "B1", "C1": "C1"})

    def test_aurn_coordinates(self):
        meta = pd.DataFrame({"site_code": ["MY1"], "lat": [51.52], "lon": [-0.15]})
        locations = [{"id": 2, "name": "London Hillingdon - UKA00266", "coordinates": {"latitude": 51.49, "longitude": -0.46}},
                     {"id": 3, "name": "Bexley - Slade Green", "coordinates": {"latitude": 51.46, "longitude": 0.18}},
                     {"id": 4, "name": "Bexley - Belvedere", "coordinates": {"latitude": 51.49, "longitude": 0.15}}]
        sites = pd.DataFrame({"site_code": ["MY1", "HX1", "BEX", "CA1", "THUR"],
                              "site_name": ["London Marylebone Road", "London Hillingdon", "London Bexley",
                                            "Camden Kerbside", "Thurrock"]})
        out = W.aurn_coordinates(sites, meta, locations).set_index("site_code")
        self.assertEqual(out["resolved_by"].tolist(),
                         ["laqn_code", "openaq_name", "unresolved", "unresolved", "ukair_record"])
        self.assertEqual((out.loc["HX1", "lat"], out.loc["HX1", "lon"]), (51.49, -0.46))
        self.assertEqual((out.loc["THUR", "lat"], out.loc["THUR", "lon"]), (51.477070, 0.317969))
        self.assertTrue(out.loc["BEX", "matched"].startswith("ambiguous"))
        self.assertTrue(math.isnan(out.loc["CA1", "lat"]))
        self.assertEqual(W.name_tokens("London Harlington - UKA00472"), frozenset({"harlington"}))


@needs_study
class FillRuleTests(unittest.TestCase):
    def daily(self, offset: float) -> pd.DataFrame:
        """LAQN L has 300 valid days of 10 in 2022; OpenAQ 9 has 100 days, 80 of them common with L, at 10 + offset."""
        laqn_days = pd.date_range("2022-01-01", periods=300).strftime("%Y-%m-%d")
        oaq_days = pd.date_range("2022-08-09", periods=100).strftime("%Y-%m-%d")
        return pd.concat([
            pd.DataFrame({"source": W.LAQN, "source_site": "L", "date": laqn_days, "n_hours": 24, "value": 10.0,
                          "ratified": False, "valid": True}),
            pd.DataFrame({"source": W.OPENAQ, "source_site": "9", "date": oaq_days, "n_hours": np.nan,
                          "value": 10.0 + offset, "ratified": False, "valid": True})], ignore_index=True)

    def test_fill_agreement_both_ways(self):
        mapping = pd.DataFrame({"source": [W.LAQN, W.OPENAQ], "source_site": ["L", "9"], "site": ["L", "L"]})
        for offset, allowed in ((0.5, True), (2.0, False)):
            daily = self.daily(offset)
            out = W.composite(daily, mapping)
            yearly = W.annual(out, ["L"], years=(2022,)).iloc[0]
            self.assertEqual(yearly["primary"], "LAQN L")
            self.assertEqual(yearly["valid_days"], 320 if allowed else 300, offset)
            self.assertEqual(yearly["days_other_series"], 20 if allowed else 0, offset)
            self.assertEqual(W.annual(W.composite(daily, mapping, "all"), ["L"], years=(2022,))["valid_days"].iloc[0], 320)
            self.assertEqual(W.annual(W.composite(daily, mapping, "none"), ["L"], years=(2022,))["valid_days"].iloc[0],
                             300)

    def test_fill_threshold_is_strict(self):
        mapping = pd.DataFrame({"source": [W.LAQN, W.OPENAQ], "source_site": ["L", "9"], "site": ["L", "L"]})
        out = W.annual(W.composite(self.daily(1.0), mapping), ["L"], years=(2022,)).iloc[0]
        self.assertEqual(out["days_other_series"], 0)  # a mean difference of exactly 1.0 is not below 1.0

    def test_primary_by_precedence_with_60_days(self):
        def rows(source, site, start, n, ratified=False):
            return pd.DataFrame({"source": source, "source_site": site, "site": "S", "year": 2022,
                                 "date": pd.date_range(start, periods=n).strftime("%Y-%m-%d"), "value": 10.0,
                                 "ratified": ratified, "valid": True})
        laqn = rows(W.LAQN, "L", "2022-01-01", 300)
        self.assertEqual(W.PRIMARY_MIN_DAYS, 60)
        n = W.PRIMARY_MIN_DAYS
        cases = [(rows(W.AURN, "A", "2022-01-01", n, True), "A", "precedence"),  # ratified AURN with enough days wins
                 (rows(W.AURN, "A", "2022-01-01", n - 1, True), "L", "precedence"),  # one day short: LAQN
                 (rows(W.OPENAQ, "9", "2022-01-01", 310), "L", "precedence")]  # more days do not beat precedence
        for other, expected, how in cases:
            out = W.series_years(pd.concat([laqn, other], ignore_index=True), "none")
            primary = out[out["primary"]].iloc[0]
            self.assertEqual((primary["source_site"], primary["primary_by"]), (expected, how))
        few = W.series_years(pd.concat([rows(W.LAQN, "L", "2022-01-01", 30), rows(W.OPENAQ, "9", "2022-01-01", 40)],
                                       ignore_index=True), "none")
        self.assertEqual(few.loc[few["primary"], ["source_site", "primary_by"]].iloc[0].tolist(), ["9", "most_days"])

    def test_fill_needs_enough_common_days(self):
        daily = self.daily(0.0)
        self.assertEqual(W.FILL_MIN_COMMON_DAYS, 60)

        def keep_common(frame, n):
            """Drop the first OpenAQ days so that n of its days remain common with L (80 are common)."""
            cut = (pd.Timestamp("2022-08-09") + pd.Timedelta(days=80 - n)).strftime("%Y-%m-%d")
            return frame[~((frame["source"] == W.OPENAQ) & (frame["date"] < cut))]
        daily = keep_common(daily, W.FILL_MIN_COMMON_DAYS)  # exactly enough common days
        self.assertTrue(W.series_years(daily.assign(site="L", year=2022), "agreement")["allowed"].all())
        short = keep_common(daily, W.FILL_MIN_COMMON_DAYS - 1)  # one common day short
        self.assertEqual(W.series_years(short.assign(site="L", year=2022), "agreement")["allowed"].tolist(),
                         [True, False])


@needs_study
class AgreementTests(unittest.TestCase):
    def test_shift_detection(self):
        rng = np.random.default_rng(7)
        values = rng.uniform(1, 30, 200).round(1)
        aurn = pd.Series(values, index=pd.date_range("2022-05-01", periods=200, freq="h"))
        laqn = pd.Series(values, index=aurn.index - pd.Timedelta(hours=1))  # stamped one hour early
        table = W.shift_table(laqn, aurn)
        self.assertEqual(W.best_shift(table), 1)
        self.assertEqual(table.set_index("shift_hours").loc[1, "share_identical"], 1.0)
        self.assertEqual(W.best_shift(W.shift_table(aurn, aurn)), 0)

    def test_agreement_by_hand(self):
        out = W.agreement([10.0, 20.0, 30.0, 40.0], [10.04, 20.0, 31.0, 38.0])
        # differences 0.04, 0, 1, 2: MAD 3.04 / 4; two within 0.05
        self.assertEqual(out["n"], 4)
        self.assertAlmostEqual(out["mad"], 3.04 / 4)
        self.assertEqual(out["share_identical"], 0.5)
        self.assertAlmostEqual(out["mean_b"], 99.04 / 4)
        self.assertAlmostEqual(out["r"], np.corrcoef([10, 20, 30, 40], [10.04, 20, 31, 38])[0, 1])
        self.assertTrue(math.isnan(W.agreement([], [])["mad"]))


@needs_study
class ValidationTests(unittest.TestCase):
    def test_summarise_thresholds_and_statistics(self):
        pairs = pd.DataFrame({"site": ["a", "a", "b", "c", "d", "e", "f"], "pm25": [10.0, 20.0, 30.0, 1, 2, 3, 4],
                              "pm25_nearest": [12.0, 18.0, 33.0, 1, 2, 3, 4], "pm25_bilinear": [10.0, 20.0, 30.0, 1, 2, 3, 4],
                              "site_type": ["Kerbside"] * 3 + ["Roadside"] * 4})
        by_pairs = pd.DataFrame(VV.summarise(pairs, VV.V.type_groups(pairs), {"period": "x"}, 4, "pairs"))
        self.assertEqual(sorted(set(by_pairs["site_type"])), ["Roadside", "all"])
        by_sites = pd.DataFrame(VV.summarise(pairs, VV.V.type_groups(pairs), {"period": "x"}, 4, "sites"))
        self.assertEqual(sorted(set(by_sites["site_type"])), ["Roadside", "all"])
        kerb = pd.DataFrame(VV.summarise(pairs, VV.V.type_groups(pairs), {"period": "x"}, 3, "pairs")).set_index(
            ["site_type", "method"]).loc[("Kerbside", "nearest")]
        # differences 2, -2, 3: bias 1, MAE 7/3, RMSE sqrt(17/3), slope 210/200, r 210/sqrt(200*234)
        self.assertEqual((kerb["n"], kerb["n_monitors"]), (3, 2))
        self.assertAlmostEqual(kerb["bias"], 1.0)
        self.assertAlmostEqual(kerb["mae"], 7 / 3)
        self.assertAlmostEqual(kerb["rmse"], math.sqrt(17 / 3))
        self.assertAlmostEqual(kerb["slope"], 1.05)
        self.assertAlmostEqual(kerb["r"], 210 / math.sqrt(200 * 234))

    def test_inside_grid(self):
        sites = pd.DataFrame({"lat": [51.5, 52.0, np.nan], "lon": [0.0, 0.0, np.nan]})
        self.assertEqual(VV.inside_grid(sites, [51.0, 51.75], [-0.75, 0.75]).tolist(), [True, False, False])

    def test_gzip_is_deterministic(self):
        frame = pd.DataFrame({"site": ["A"], "date": ["2020-01-01"], "value": [1.0 / 3]})
        with tempfile.TemporaryDirectory() as tmp:
            I.write_csv_gz(frame, "a.csv.gz", Path(tmp))
            first = (Path(tmp) / "a.csv.gz").read_bytes()
            I.write_csv_gz(frame, "a.csv.gz", Path(tmp))
            second = (Path(tmp) / "a.csv.gz").read_bytes()
        self.assertEqual(first, second)
        self.assertEqual(first[4:8], b"\x00\x00\x00\x00")  # gzip mtime field
        self.assertEqual(gzip.decompress(first).decode(), "site,date,value\nA,2020-01-01,0.333333\n")


@needs_study
class RealMonitorTests(unittest.TestCase):
    """Facts observed on the landed files on 15 October 2026."""

    data = None

    def load(self):
        require(self, f"{W.LAQN_DIR}/laqn_sites_london.json")
        require(self, f"{W.AURN_DIR}/MY1_2023.csv")
        require(self, "openaq_measurements/openaq_locations_london.json")
        if RealMonitorTests.data is None:
            RealMonitorTests.data = W.load_monitors_v2()
        return RealMonitorTests.data

    def test_laqn_files(self):
        data = self.load()
        files = data["laqn_files"]
        self.assertEqual(len(files), 504)
        self.assertEqual(files["site_code"].nunique(), 72)
        self.assertEqual(int((files["with_value"] == 0).sum()), 209)
        self.assertEqual(sorted(files["records"].unique()), [8760, 8784])
        values = data["hourly"].loc[data["hourly"]["source"] == W.LAQN, "value"]
        self.assertEqual(len(values), 1_881_816)
        self.assertEqual((int((values < 0).sum()), int((values == 0).sum())), (13_249, 8_338))
        self.assertEqual((float(values.min()), float(values.max())), (-23.9, 909.0))

    def test_aurn_files(self):
        data = self.load()
        files = data["aurn_files"]
        self.assertEqual(len(files), 114)
        self.assertEqual(int(files["has_pm25"].sum()), 78)
        self.assertEqual(sorted(data["aurn"].loc[~data["aurn"]["has_pm25"], "site_code"]), ["EA8", "HG1", "SK5"])
        status = data["hourly"].loc[data["hourly"]["source"] == W.AURN, "status"].value_counts().to_dict()
        self.assertEqual(status, {"R": 599_990, "P": 683})
        unresolved = data["aurn"][(data["aurn"]["resolved_by"] == "unresolved") & data["aurn"]["has_pm25"]]
        self.assertEqual(sorted(unresolved["site_code"]), ["BDMP", "BEX", "CA1", "CLL2", "HORS", "LONM"])

    def test_sites_and_monitor_years(self):
        data = self.load()
        self.assertEqual(len(data["sites"]), 77)
        self.assertEqual(int((data["mapping"]["source"] == W.OPENAQ).sum()), 68)
        totals = {s: (int(v["annual"]["passes_90"].sum()), int(v["annual"]["passes_75"].sum()))
                  for s, v in data["scenarios"].items()}
        self.assertEqual(totals, {"S0": (165, 211), "S1": (158, 211), "S2": (158, 211)})
        fills = {k: int(v["annual"]["passes_90"].sum()) for k, v in data["fills"].items()}
        self.assertEqual(fills, {"agreement": 158, "all": 166, "none": 153, "unmerged_all": 175})
        counts = I.double_counts(data)
        self.assertEqual((counts["before"], counts["double_counted"], counts["gained"], counts["lost"], counts["after"]),
                         (175, 14, ["BQ9 2019", "BQ9 2020", "CR8 2025", "MR8 2020", "MR8 2022"], [], 166))

    def test_fill_thresholds_pinned(self):
        """Depends on FILL_MAX_MAD, its strict inequality, PRIMARY_MIN_DAYS and FILL_MIN_COMMON_DAYS on
        the real files."""
        data = self.load()
        yearly = data["scenarios"]["S1"]["annual"].set_index(["site", "year"])
        # WM0 2022: ratified AURN HORS is primary by precedence; raw LAQN WM0 differs by 1.0284 on average over 295
        # common valid days, so it may not fill
        daily = data["scenarios"]["S1"]["daily_sources"]
        valid = daily[daily["valid"] & daily["date"].str.startswith("2022")].set_index(["source_site", "date"])["value"]
        hors, wm0 = valid.loc["HORS"], valid.loc["WM0"]
        common = hors.index.intersection(wm0.index)
        self.assertEqual(len(common), 295)
        self.assertAlmostEqual(float((hors[common] - wm0[common]).abs().mean()), 1.0283526, places=6)
        wm = yearly.loc[("WM0", 2022)]
        self.assertEqual((wm["primary"], wm["valid_days"], bool(wm["passes_90"])), ("AURN HORS", 295, False))
        self.assertAlmostEqual(wm["pm25"], 9.0459121, places=6)
        bq = yearly.loc[("BQ9", 2025)]
        self.assertEqual((bq["primary"], bq["valid_days"], bool(bq["passes_90"])), ("AURN BEX", 359, True))
        self.assertAlmostEqual(bq["pm25"], 9.7488180, places=6)
        passing = yearly[yearly["passes_90"]]
        self.assertEqual(len(passing), 158)
        self.assertAlmostEqual(float(passing["pm25"].sum()), 1513.9107165, places=6)
        effect = I.fill_effect(data).set_index(["fill_rule", "period"]).loc[("agreement", "2019-2025")]
        self.assertEqual((effect["pass_90_with_other_series_days"], effect["other_series_days_in_pass_90"]), (46, 248))
        self.assertAlmostEqual(effect["mean_change_vs_none"], 0.0013112503, places=9)

    def test_station_merges(self):
        data = self.load()
        aurn = data["mapping"][data["mapping"]["source"] == W.AURN].set_index("source_site")
        self.assertEqual(aurn["site"].to_dict(), {
            "BDMP": "BDMP", "BEX": "BQ9", "CA1": "CD1", "CLL2": "BL0", "HG4": "HG4", "HIL": "HIL", "HORS": "WM0",
            "HP1": "HP1", "HRL": "LH0", "KC1": "KF1", "LOFS": "CT2", "LONM": "CR8", "MY1": "MR8", "TED2": "TD5",
            "THUR": "THUR"})
        self.assertEqual(aurn.loc[["BEX", "CA1", "CLL2", "HORS", "TED2"], "rule"].unique().tolist(), ["identical_values"])
        coincident = data["mapping"][data["mapping"]["rule"] == "coincident_laqn"]
        self.assertEqual(dict(zip(coincident["source_site"], coincident["site"])), {"BX9": "BQ9", "MY7": "MR8"})
        sites = data["sites"].set_index("site")
        self.assertEqual(sites.loc["TD5", "coordinates_from"], "laqn_site_list")
        self.assertTrue(math.isnan(sites.loc["BDMP", "lat"]))

    def test_time_shift_at_shared_sites(self):
        data = self.load()
        hourly = data["hourly"]
        series = {key: part.set_index("start")["value"] for key, part in hourly.groupby(["source", "source_site"])}
        for aurn, laqn in (("HP1", "HP1"), ("HRL", "LH0"), ("KC1", "KF1"), ("MY1", "MY7")):
            table = W.shift_table(series[(W.LAQN, laqn)], series[(W.AURN, aurn)])
            self.assertEqual(W.best_shift(table), 0, f"{aurn}/{laqn}")


if __name__ == "__main__":
    unittest.main()
