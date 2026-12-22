"""OHID PHOF PM2.5 indicators 93867 and 93861 (Fingertips API).

The loader tests run offline (a fake transport answers; no network). The file tests check the
CSVs fetched on 30 October 2026 and are skipped when a file is absent from DALY_DATA_DIR
(london_ohid_fingertips_phof_pm25/). See docs/OHID_FINGERTIPS_PM25_STRUCTURE.md.
"""
from __future__ import annotations

import csv
import json
import tempfile
import unittest
from pathlib import Path

from src.data_acquisition.loaders import LOADERS
from src.data_acquisition.loaders.http import USER_AGENT
from src.data_acquisition.loaders.phof import FingertipsPhofPm25Loader
from tests.study._stage1 import require
from tests.study.loader_fixtures import context, ok

API = "https://fingertips.phe.org.uk/api"
ROBOTS_URL = "https://fingertips.phe.org.uk/robots.txt"
# robots.txt as read on 2026-10-30 (51 bytes).
FINGERTIPS_ROBOTS = "User-agent: *\r\nDisallow: /Views/\r\nDisallow: /bin/\r\n"
AREA_TYPES = API + "/area_types"
DATA = API + "/all_data/csv/by_indicator_id?indicator_ids={}&child_area_type_id=502&parent_area_type_id=6" \
             "&parent_area_code=E12000007"
META = API + "/indicator_metadata/csv/by_indicator_id?indicator_ids=93867,93861"
ROW = {"source_url": "https://fingertips.phe.org.uk/profile/public-health-outcomes-framework",
       "provider": "Office for Health Improvement and Disparities", "license_or_terms": "Open Government Licence"}


def area_types(child_field: str = "Short") -> str:
    child = {"Id": 502, "Name": "Upper tier local authorities (post 4/23)", "Short": "Upper tier LAs (post 4/23)"}
    child[child_field] = "Counties & UAs (from Apr 2023)"
    return json.dumps([{"Id": 6, "Name": "Regions (statistical)", "Short": "Regions"}, child,
                       {"Id": 501, "Name": "Districts & UAs (from Apr 2023)", "Short": "Lower tier LAs (post 4/23)"}])


class PhofLoaderTests(unittest.TestCase):
    def test_registered_and_resolves_ids_from_the_area_type_listing(self) -> None:
        self.assertIs(LOADERS["london_ohid_fingertips_phof_pm25"], FingertipsPhofPm25Loader)
        for field in ("Name", "Short"):
            ctx, transport = context(Path("/nonexistent"), {
                ("GET", ROBOTS_URL): ok(FINGERTIPS_ROBOTS, "text/plain"),
                ("GET", AREA_TYPES): ok(area_types(field), "application/json")})
            targets = FingertipsPhofPm25Loader(ROW, ctx).resolve()
            self.assertEqual([t.url for t in targets], [DATA.format(93867), DATA.format(93861), META])
            self.assertEqual([t.filename for t in targets], [
                "fingertips_phof_93867_pm25_concentration_utla_london.csv",
                "fingertips_phof_93861_pm25_attributable_fraction_utla_london.csv",
                "fingertips_phof_pm25_indicator_metadata.csv"])
            self.assertTrue(all(t.method == "GET" and not t.head_ok and t.landing_url == ROW["source_url"]
                                for t in targets))
            self.assertEqual([u for _, u, _ in transport.calls], [ROBOTS_URL, AREA_TYPES])

    def test_missing_or_ambiguous_area_type_is_a_failed_resolution_without_data_request(self) -> None:
        listings = (json.dumps([{"Id": 6, "Name": "Regions (statistical)"}]),
                    json.dumps([{"Id": 6, "Name": "Regions (statistical)"},
                                {"Id": 502, "Name": "Counties & UAs (from Apr 2023)"},
                                {"Id": 202, "Short": "Counties & UAs (from Apr 2023)"}]))
        for listing in listings:
            with tempfile.TemporaryDirectory() as tmp:
                ctx, transport = context(Path(tmp), {("GET", ROBOTS_URL): ok(FINGERTIPS_ROBOTS, "text/plain"),
                                                     ("GET", AREA_TYPES): ok(listing, "application/json")})
                [out] = FingertipsPhofPm25Loader(ROW, ctx).fetch()
                self.assertEqual((out.file, out.status), ("_resolution", "failed"))
                self.assertIn("Counties & UAs (from Apr 2023)", out.error)
                self.assertEqual([u for _, u, _ in transport.calls], [ROBOTS_URL, AREA_TYPES])

    def test_non_integer_area_type_id_is_refused_without_data_request(self) -> None:
        for bad in ("502&parent_area_code=E92000001", 502.0, -502, True):
            listing = json.dumps([{"Id": 6, "Name": "Regions (statistical)"},
                                  {"Id": bad, "Name": "Counties & UAs (from Apr 2023)"}])
            with tempfile.TemporaryDirectory() as tmp:
                ctx, transport = context(Path(tmp), {("GET", ROBOTS_URL): ok(FINGERTIPS_ROBOTS, "text/plain"),
                                                     ("GET", AREA_TYPES): ok(listing, "application/json")})
                [out] = FingertipsPhofPm25Loader(ROW, ctx).fetch()
                self.assertEqual((out.file, out.status), ("_resolution", "failed"))
                self.assertEqual([u for _, u, _ in transport.calls], [ROBOTS_URL, AREA_TYPES])

    def test_fetch_lands_three_files_with_provenance_and_skips_them_on_rerun(self) -> None:
        bodies = {DATA.format(93867): "Indicator ID,Value\r\n93867,8.2927\r\n",
                  DATA.format(93861): "Indicator ID,Value\r\n93861,6.18275\r\n",
                  META: "Indicator ID,Indicator\r\n93861,x\r\n93867,y\r\n"}
        routes = {("GET", ROBOTS_URL): ok(FINGERTIPS_ROBOTS, "text/plain"),
                  ("GET", AREA_TYPES): ok(area_types(), "application/json")}
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            ctx, transport = context(root, {**routes, **{("GET", u): ok(b, "text/csv; charset=utf-8")
                                                         for u, b in bodies.items()}})
            outs = FingertipsPhofPm25Loader(ROW, ctx).fetch()
            self.assertEqual([o.status for o in outs], ["ok", "ok", "ok"])
            self.assertEqual([u for _, u, _ in transport.calls], [ROBOTS_URL, AREA_TYPES, *bodies])
            for _, _, headers in transport.calls:
                self.assertEqual(headers["User-Agent"], USER_AGENT)
                self.assertNotIn("range", {k.lower() for k in headers})
            landing = root / "data/landing/london_ohid_fingertips_phof_pm25"
            raw = root / "data/raw/london_ohid_fingertips_phof_pm25"
            for out in outs:
                self.assertEqual((landing / out.file).read_bytes(), bodies[out.url].encode())
                self.assertTrue((raw / "provenance" / f"{out.file}.json").is_file())
            with (raw / "MANIFEST.csv").open(newline="") as fh:
                rows = list(csv.DictReader(fh))
            self.assertEqual(sorted(r["url"] for r in rows), sorted(bodies))
            self.assertEqual({r["licence"] for r in rows}, {ROW["license_or_terms"]})
            # A second run resolves again but finds every file and sends no download request.
            ctx, transport = context(root, routes)
            self.assertEqual([o.status for o in FingertipsPhofPm25Loader(ROW, ctx).fetch()], ["skipped"] * 3)
            self.assertEqual([u for _, u, _ in transport.calls], [ROBOTS_URL, AREA_TYPES])


def rows(case: unittest.TestCase, indicator: int, label: str) -> dict[tuple[str, str], str]:
    path = require(case, f"london_ohid_fingertips_phof_pm25/fingertips_phof_{indicator}_{label}_utla_london.csv")
    with path.open(encoding="utf-8-sig", newline="") as fh:
        return {(r["Area Code"], r["Time period"]): r["Value"] for r in csv.DictReader(fh) if not r["Category Type"]}


YEARS = [str(y) for y in range(2018, 2025)]


class PhofFileTests(unittest.TestCase):
    def test_areas_years_and_bib_values(self) -> None:
        conc = rows(self, 93867, "pm25_concentration")
        frac = rows(self, 93861, "pm25_attributable_fraction")
        for data in (conc, frac):
            boroughs = {a for a, _ in data if a.startswith("E09")}
            self.assertEqual(len(boroughs), 33)
            self.assertEqual(set(data), {(a, y) for a in boroughs | {"E92000001", "E12000007"} for y in YEARS})
        # EMS-Paper/references.bib, OHID_PHOF_PM25 verification field (read 2026-10-26).
        self.assertEqual((frac["E12000007", "2023"], frac["E12000007", "2024"]), ("6.18275", "6.6166"))
        self.assertEqual(conc["E12000007", "2023"], "8.2927")

    def test_fraction_is_the_stated_function_of_the_concentration(self) -> None:
        conc = rows(self, 93867, "pm25_concentration")
        frac = rows(self, 93861, "pm25_attributable_fraction")
        self.assertEqual(set(conc), set(frac))
        for key, x in conc.items():
            rr = 1.08 ** (float(x) / 10)
            self.assertAlmostEqual(100 * (rr - 1) / rr, float(frac[key]), delta=1e-4, msg=str(key))


if __name__ == "__main__":
    unittest.main()
