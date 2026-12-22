"""Census 2021 presence inputs for baseline B3: two Nomis bulk zips (ODWP01EW, WD001).

Both files come from the Nomis bulk path ``/output/census/2021/``. The Nomis API paths
(``/query/``, ``/api/v01/dataset/``, ``/api/v01/codelist/``, ``/api/v01/concept/``) are
disallowed by robots.txt; these loaders refuse any URL under them before a request is
made, whatever the robots setting, and a redirect into them is stopped by the robots.txt
check of the session. The download of both files was approved on 2026-10-19.
"""
from __future__ import annotations

import re
import urllib.parse

from .base import Loader, Outcome, Target

NOMIS_HOST = "www.nomisweb.co.uk"
NOMIS_BULK = f"https://{NOMIS_HOST}/output/census/2021/"
NOMIS_API_PATHS = ("/query/", "/api/v01/dataset/", "/api/v01/codelist/", "/api/v01/concept/")


def nomis_bulk_url(url: str) -> str:
    """Return ``url`` if it is a zip file on the Nomis Census 2021 bulk path; raise ValueError otherwise,
    in particular for any URL under a Nomis API path, however the path is spelled."""
    parts = urllib.parse.urlsplit(url)
    path = urllib.parse.unquote(parts.path).lower()
    if any(path.startswith(api) for api in NOMIS_API_PATHS) or any(api in path for api in NOMIS_API_PATHS):
        raise ValueError(f"refused: {parts.path} is under a Nomis API path disallowed by robots.txt")
    if url != f"https://{NOMIS_HOST}{parts.path}" or parts.query or parts.fragment or "?" in url or "#" in url \
            or ".." in path or "//" in path or "\\" in path or not path.startswith("/output/census/2021/") \
            or not path.endswith(".zip") or path.count("/") != 4 or "%" in parts.path \
            or not re.fullmatch(r"/output/census/2021/[a-z0-9_]+\.zip", parts.path, re.IGNORECASE):
        raise ValueError(f"refused: {url} is not a zip file on the Nomis Census 2021 bulk path")
    return url


class NomisCensusBulkLoader(Loader):
    """One Nomis Census 2021 bulk zip; subclasses set source_id, filename, release_date and resolution."""

    filename = ""
    release_date = ""
    resolution = ""

    def plan(self) -> list[str]:
        return [f"GET {NOMIS_BULK}{self.filename} (bulk path only; Nomis API paths are refused)"]

    def resolve(self) -> list[Target | Outcome]:
        return [Target(url=nomis_bulk_url(NOMIS_BULK + self.filename), filename=self.filename,
                       release_date=self.release_date, landing_url=self.row["source_url"],
                       resolution=self.resolution, years="2021")]


class CensusOdwp01ewLoader(NomisCensusBulkLoader):
    """ONS Census 2021 ODWP01EW, location of usual residence and place of work (Nomis bulk zip)."""

    source_id = "ons_census2021_odwp01ew"
    filename = "odwp01ew.zip"
    release_date = "2023-10-26"
    resolution = "residence to workplace, OA, MSOA, LTLA, UTLA and region 2021"


class CensusWd001Loader(NomisCensusBulkLoader):
    """ONS Census 2021 WD001, workday population by population density (Nomis bulk zip)."""

    source_id = "ons_census2021_wd001"
    filename = "wd001.zip"
    release_date = "2023-10-10"
    resolution = "OA, LSOA, MSOA, LTLA, UTLA, region and country 2021"
