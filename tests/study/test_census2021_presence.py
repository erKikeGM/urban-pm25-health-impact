"""Census 2021 presence inputs (ODWP01EW and WD001 from the Nomis bulk path).

The loader tests run offline (a fake transport answers; no network). The file tests check the
zips fetched on 19 October 2026 and are skipped when a file is absent from DALY_DATA_DIR
(ons_census2021_odwp01ew/, ons_census2021_wd001/ and london_ons_oa_lsoa_msoa_lad_2021_lookup/).
See docs/CENSUS2021_PRESENCE_STRUCTURE.md.
"""
from __future__ import annotations

import collections
import csv
import io
import tempfile
import unittest
import zipfile
from pathlib import Path

from src.data_acquisition.loaders import LOADERS
from src.data_acquisition.loaders.burden import london_msoa_codes
from src.data_acquisition.loaders.census import (NOMIS_BULK, CensusOdwp01ewLoader, CensusWd001Loader,
                                                 nomis_bulk_url)
from src.data_acquisition.loaders.http import USER_AGENT, Response
from tests.study._stage1 import require
from tests.study.loader_fixtures import context, ok

ROBOTS_URL = "https://www.nomisweb.co.uk/robots.txt"
# robots.txt as read on 2026-10-19 (168 bytes).
NOMIS_ROBOTS = ("User-agent: *\nDisallow: /query/\nDisallow: /api/v01/dataset/\nDisallow: /api/v01/codelist/\n"
                "Disallow: /api/v01/concept/\nSITEMAP: http://www.nomisweb.co.uk/sitemap.xml")
ROW = {"source_url": "https://www.nomisweb.co.uk/sources/census_2021_od", "provider": "Office for National Statistics",
       "license_or_terms": "OGL v3.0"}


class CensusLoaderTests(unittest.TestCase):
    def test_registered_with_bulk_targets(self) -> None:
        self.assertIs(LOADERS["ons_census2021_odwp01ew"], CensusOdwp01ewLoader)
        self.assertIs(LOADERS["ons_census2021_wd001"], CensusWd001Loader)
        for cls, name, date in ((CensusOdwp01ewLoader, "odwp01ew.zip", "2023-10-26"),
                                (CensusWd001Loader, "wd001.zip", "2023-10-10")):
            ctx, transport = context(Path("/nonexistent"), {})
            [target] = cls(ROW, ctx).resolve()
            self.assertEqual((target.url, target.filename, target.release_date, target.landing_url, target.method),
                             (NOMIS_BULK + name, name, date, ROW["source_url"], "GET"))
            self.assertEqual(transport.calls, [])  # resolution sends nothing

    def test_api_paths_and_other_urls_are_refused(self) -> None:
        for url in ("https://www.nomisweb.co.uk/query/construct/summary.asp",
                    "https://www.nomisweb.co.uk/api/v01/dataset/NM_2075_1.data.csv",
                    "https://www.nomisweb.co.uk/API/v01/codelist/x.xml",
                    "https://www.nomisweb.co.uk/api/v01/concept/geography.def.sdmx.json",
                    "https://www.nomisweb.co.uk/%61pi/v01/dataset/x",
                    "https://www.nomisweb.co.uk/output/census/2021/../../../api/v01/dataset/x",
                    "https://www.nomisweb.co.uk/output/census/2021/wd001.zip?x=1",
                    "http://www.nomisweb.co.uk/output/census/2021/wd001.zip",
                    "https://example.org/output/census/2021/wd001.zip",
                    "https://www.nomisweb.co.uk/output/census/2021/%2e%2e/%2e%2e/%2e%2e/api/v01/dataset/x",
                    "https://www.nomisweb.co.uk/output/census/2021/.%2E/.%2e/.%2e/query/x",
                    "https://www.nomisweb.co.uk/output/census/2021/%2E%2E%2F%2E%2E%2F%2E%2E%2Fapi%2Fv01%2Fdataset%2Fx",
                    "https://www.nomisweb.co.uk:8080/output/census/2021/wd001.zip",
                    "https://evil@www.nomisweb.co.uk/output/census/2021/wd001.zip",
                    "https://www.nomisweb.co.uk/output/census/2021/wd001.zip#x",
                    "https://www.nomisweb.co.uk/output/census/2021/wd001.zip?",
                    "https://www.nomisweb.co.uk/output/census/2021/",
                    "https://www.nomisweb.co.uk/output/census/2021/%252e%252e%252f%252e%252e%252fapi%252fv01%252fdataset%252fx.zip",
                    "https://www.nomisweb.co.uk:/output/census/2021/wd001.zip",
                    "https://:@www.nomisweb.co.uk/output/census/2021/wd001.zip"):
            with self.subTest(url=url), self.assertRaises(ValueError):
                nomis_bulk_url(url)
        self.assertEqual(nomis_bulk_url(NOMIS_BULK + "wd001.zip"), NOMIS_BULK + "wd001.zip")

    def test_refused_target_is_a_failed_resolution_without_request(self) -> None:
        class ApiLoader(CensusWd001Loader):
            filename = "../../../api/v01/dataset/NM_1.data.csv"

        with tempfile.TemporaryDirectory() as tmp:
            ctx, transport = context(Path(tmp), {})
            [out] = ApiLoader(ROW, ctx).fetch()
            self.assertEqual((out.file, out.status), ("_resolution", "failed"))
            self.assertIn("refused", out.error)
            self.assertEqual(transport.calls, [])

    def test_fetch_reads_robots_once_then_one_get_and_writes_provenance(self) -> None:
        url = NOMIS_BULK + "wd001.zip"
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            ctx, transport = context(root, {("GET", ROBOTS_URL): ok(NOMIS_ROBOTS, "text/plain"),
                                            ("GET", url): ok(b"PK\x03\x04 zip", "application/zip")})
            [out] = CensusWd001Loader(ROW, ctx).fetch()
            self.assertEqual((out.status, out.http_status, out.bytes), ("ok", 200, 8))
            self.assertEqual([(m, u) for m, u, _ in transport.calls], [("GET", ROBOTS_URL), ("GET", url)])
            headers = transport.calls[1][2]
            self.assertEqual(headers["User-Agent"], USER_AGENT)
            self.assertNotIn("range", {k.lower() for k in headers})
            self.assertEqual((root / "data/landing/ons_census2021_wd001/wd001.zip").read_bytes(), b"PK\x03\x04 zip")
            self.assertTrue((root / "data/raw/ons_census2021_wd001/provenance/wd001.zip.json").is_file())
            with (root / "data/raw/ons_census2021_wd001/MANIFEST.csv").open(newline="") as fh:
                [row] = list(csv.DictReader(fh))
            self.assertEqual((row["url"], row["release_date"], row["sha256"], row["landing_url"]),
                             (url, "2023-10-10", out.sha256, ROW["source_url"]))
            # A second run finds the file and its provenance and sends no download request.
            ctx, transport = context(root, {("GET", ROBOTS_URL): ok(NOMIS_ROBOTS, "text/plain")})
            [again] = CensusWd001Loader(ROW, ctx).fetch()
            self.assertEqual(again.status, "skipped")
            self.assertEqual(transport.calls, [])

    def test_short_body_is_discarded(self) -> None:
        url = NOMIS_BULK + "odwp01ew.zip"
        short = Response(200, {"content-type": "application/zip", "content-length": "100"}, b"PK\x03\x04")
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            ctx, _ = context(root, {("GET", ROBOTS_URL): ok(NOMIS_ROBOTS, "text/plain"), ("GET", url): short})
            [out] = CensusOdwp01ewLoader(ROW, ctx).fetch()
            self.assertEqual(out.status, "failed")
            self.assertIn("short body", out.error)
            self.assertEqual(list((root / "data/landing/ons_census2021_odwp01ew").iterdir()), [])

    def test_redirect_into_an_api_path_is_never_requested(self) -> None:
        url = NOMIS_BULK + "wd001.zip"
        api = "https://www.nomisweb.co.uk/api/v01/dataset/NM_2075_1.data.csv"
        moved = Response(302, {"location": api}, b"")
        with tempfile.TemporaryDirectory() as tmp:
            ctx, transport = context(Path(tmp), {("GET", ROBOTS_URL): ok(NOMIS_ROBOTS, "text/plain"),
                                                 ("GET", url): moved})
            [out] = CensusWd001Loader(ROW, ctx).fetch()
            self.assertEqual(out.status, "skipped_robots")
            self.assertNotIn(api, [u for _, u, _ in transport.calls])


def london_codes(case: unittest.TestCase) -> set[str]:
    return set(london_msoa_codes(require(
        case, "london_ons_oa_lsoa_msoa_lad_2021_lookup/OA21_LSOA21_MSOA21_LAD22_EW_LU_V3_london.csv")))


class CensusFileTests(unittest.TestCase):
    def test_odwp01ew_msoa_london(self) -> None:
        path = require(self, "ons_census2021_odwp01ew/odwp01ew.zip")
        london = london_codes(self)
        self.assertEqual(len(london), 1002)
        with zipfile.ZipFile(path) as zf:
            self.assertEqual(sorted(zf.namelist()), ["ODWP01EW_LTLA.csv", "ODWP01EW_MSOA.csv", "ODWP01EW_OA.csv",
                                                     "ODWP01EW_RGN.csv", "ODWP01EW_UTLA.csv",
                                                     "ODWP01EW_metadata.xlsx"])
            with zf.open("ODWP01EW_MSOA.csv") as fh:
                reader = csv.reader(io.TextIOWrapper(fh, encoding="utf-8", newline=""))
                self.assertEqual(next(reader), [
                    "Middle layer Super Output Areas code", "Middle layer Super Output Areas label",
                    "MSOA of workplace code", "MSOA of workplace label", "Place of work indicator (4 categories) code",
                    "Place of work indicator (4 categories) label", "Count"])
                rows = residences = 0
                res_codes, wp_codes = set(), set()
                by_pwi: collections.Counter[str] = collections.Counter()
                outside = 0
                for res, _, wp, _, pwi, _, count in reader:
                    rows += 1
                    res_codes.add(res)
                    wp_codes.add(wp)
                    if res in london:
                        residences += 1
                        by_pwi[pwi] += int(count)
                        if pwi == "2" or (pwi == "3" and wp not in london):
                            outside += int(count)
                        if pwi == "1":
                            self.assertEqual(wp, res)  # home or no fixed place: counted at the residence
        self.assertEqual(rows, 1_856_456)
        self.assertEqual(len(res_codes), 7264)
        self.assertEqual({c[:3] for c in res_codes}, {"E02", "W02"})
        self.assertLessEqual(london, res_codes)
        self.assertLessEqual(london, wp_codes)
        self.assertEqual(residences, 392_102)
        self.assertEqual(dict(by_pwi), {"-8": 2_743_906, "1": 2_436_674, "2": 15_320, "3": 1_908_106})
        self.assertEqual(outside, 15_320 + 175_303)

    def test_wd001_msoa_london(self) -> None:
        path = require(self, "ons_census2021_wd001/wd001.zip")
        london = london_codes(self)
        with zipfile.ZipFile(path) as zf:
            self.assertIn("WD001_msoa.csv", zf.namelist())
            with zf.open("WD001_msoa.csv") as fh:
                rows = list(csv.reader(io.TextIOWrapper(fh, encoding="utf-8", newline="")))
        self.assertEqual(rows[0], ["Middle layer Super Output Areas Code", "Middle layer Super Output Areas Label",
                                   "Population Density"])
        codes = {r[0]: float(r[2]) for r in rows[1:]}
        self.assertEqual(len(rows) - 1, 7264)
        self.assertEqual(len(codes), 7264)
        self.assertLessEqual(london, set(codes))
        self.assertEqual((min(codes[c] for c in london), max(codes[c] for c in london)), (332.3, 42163.8))


if __name__ == "__main__":
    unittest.main()
