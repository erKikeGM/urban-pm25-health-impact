"""London loaders. Each docstring states the resolution rule; constants record the probe date.

Every URL constant below was requested live on 2026-10-14 and answered HTTP 200 unless the
comment says otherwise. Data URLs are not hard-coded: they are resolved at run time from the
landing page or API named in the rule and written to provenance.
"""
from __future__ import annotations

import datetime as dt
import json
import re
import urllib.parse
from typing import Any

from .base import Loader, Outcome, Target

GOVUK = "https://www.gov.uk"
GOVUK_ASSETS = "https://assets.publishing.service.gov.uk/"


def gov_uk_content_api(page_url: str) -> str:
    """Map a GOV.UK page URL to its Content API URL (same path under /api/content)."""
    return GOVUK + "/api/content" + urllib.parse.urlsplit(page_url).path.rstrip("/")


class JsonLoader(Loader):
    def json(self, url: str) -> Any:
        return json.loads(self.ctx.session.get_text(url))


class Iod2025Loader(JsonLoader):
    """IoD 2025: every attachment of the GOV.UK statistics page, via the Content API.

    Rule: GET /api/content/<page path>; keep details.attachments[].url on
    assets.publishing.service.gov.uk; release_date = first_published_at. On 2026-10-14 this
    gave 15 files (about 51 MB) and first_published_at 2025-10-30. The asset URL is used
    exactly as published (the peer manifest shows that appending the filename twice 404s).
    """

    source_id = "london_iod_2025"

    def plan(self) -> list[str]:
        return [f"GET {gov_uk_content_api(self.row['source_url'])}",
                "targets: details.attachments[].url on assets.publishing.service.gov.uk",
                "release_date: first_published_at"]

    def resolve(self) -> list[Target | Outcome]:
        doc = self.json(gov_uk_content_api(self.row["source_url"]))
        release = (doc.get("first_published_at") or "")[:10] or None
        return [Target(url=a["url"], filename=a["url"].rsplit("/", 1)[1], expected_bytes=a.get("file_size"),
                       release_date=release, landing_url=self.row["source_url"],
                       resolution="LSOA 2021 and summaries", years="2025 edition")
                for a in doc["details"].get("attachments", []) if a.get("url", "").startswith(GOVUK_ASSETS)]


FINGERTIPS = "https://fingertips.phe.org.uk"


ONS = "https://www.ons.gov.uk"


class OnsLsoaMidyearLoader(JsonLoader):
    """ONS LSOA mid-year estimates by single year of age and sex: the two newest editions.

    Rule: GET <dataset page>/data (ONS page JSON); datasets[] is newest first; for the
    first ``editions`` entries GET <edition uri>/data and take downloads[].file, served at
    /file?uri=<edition uri>/<file>; release_date = description.releaseDate. On 2026-10-14
    the two newest editions were mid2022revisednov2025tomid2024 (released 2025-11-07) and
    mid2019tomid2022, covering mid-2019 to mid-2024.
    """

    source_id = "london_ons_lsoa_midyear_population"
    page = (ONS + "/peoplepopulationandcommunity/populationandmigration/populationestimates/"
            "datasets/lowersuperoutputareamidyearpopulationestimates")
    editions = 2

    def plan(self) -> list[str]:
        return [f"GET {self.page}/data", f"first {self.editions} datasets[] entries -> <uri>/data -> downloads[].file",
                "target: https://www.ons.gov.uk/file?uri=<edition uri>/<file>"]

    def resolve(self) -> list[Target | Outcome]:
        targets: list[Target | Outcome] = []
        for edition in self.json(self.page + "/data")["datasets"][: self.editions]:
            uri = edition["uri"]
            meta = self.json(ONS + uri + "/data")
            release = (meta["description"].get("releaseDate") or "")[:10] or None
            for f in meta.get("downloads", []):
                targets.append(Target(url=f"{ONS}/file?uri={uri}/{f['file']}", filename=f["file"],
                                      release_date=release, landing_url=self.page, resolution="LSOA",
                                      years=uri.rsplit("/", 1)[1]))
        return targets


class LondonDatastoreLoader(JsonLoader):
    """Resources of one London Datastore dataset, through the v2 dataset API.

    Rule: GET https://data.london.gov.uk/api/v2/dataset/<slug> where <slug> is the last
    path segment of the registry source_url; keep resources whose title contains one of
    ``title_patterns``; expected size from check_size; release_date = dataset updatedAt
    (the record update date). Targets are ordered smallest first so the byte budget is
    spent on the supporting files before a large archive.
    """

    title_patterns: tuple[str, ...] = ()
    api = "https://data.london.gov.uk/api/v2/dataset/"

    def slug(self) -> str:
        return urllib.parse.urlsplit(self.row["source_url"]).path.rstrip("/").rsplit("/", 1)[1]

    def plan(self) -> list[str]:
        return [f"GET {self.api}{self.slug()}", f"resources whose title contains: {', '.join(self.title_patterns)}"]

    def resolve(self) -> list[Target | Outcome]:
        ds = self.json(self.api + self.slug())
        release = (ds.get("updatedAt") or "")[:10] or None
        licence = ds.get("licence")
        targets = []
        for res in ds.get("resources", {}).values():
            if any(p in res["title"] for p in self.title_patterns):
                note = f"Datastore check_timestamp {res.get('check_timestamp')}; API licence field {licence!r}"
                targets.append(Target(url=res["url"], filename=urllib.parse.unquote(res["url"].rsplit("/", 1)[1]),
                                      expected_bytes=res.get("check_size"), release_date=release,
                                      landing_url=self.row["source_url"], note=note))
        return sorted(targets, key=lambda t: t.expected_bytes or 0)


class Laei2022Loader(LondonDatastoreLoader):
    """LAEI 2022 concentrations (CSV archive) plus the methodology report and May 2026 note.

    On 2026-10-14 the registry slug redirected to dataset 2lg5g; the concentrations CSV zip
    was 188,904,001 bytes, last modified 2025-12-17; with the two PDFs the total is 196,965,820
    bytes, inside the 200,000,000-byte budget when no other source runs in the same invocation.
    """

    source_id = "london_laei_2022"
    title_patterns = ("Concentrations-Data-CSV", "Methodology Report", "Summary Note")


LAQN_API = "https://api.erg.ic.ac.uk/AirQuality"


class LaqnLoader(JsonLoader):
    """LAQN (ERG API): site, species and site-species metadata, then per-site series.

    Rule: metadata targets are the three Information calls for GroupName=London. With
    --start and --end, every site whose ``species`` series overlaps [start, end) gets one
    Data/SiteSpecies call per calendar-year chunk (EndDate is exclusive: 2025-06-01 to
    2025-06-02 returned 24 hourly values for BL0 on 2026-10-14). Caveat from the London
    record: the API is tied to one IP and still under development; values change after
    ratification, so pulls are dated and re-run per project (use --refresh).
    """

    source_id = "london_laqn_monitors"
    species = "PM25"
    group = "London"

    def plan(self) -> list[str]:
        return [f"targets: {LAQN_API}/Information/MonitoringSites|Species|MonitoringSiteSpecies (GroupName={self.group})",
                f"with --start/--end: {LAQN_API}/Data/SiteSpecies/SiteCode=<code>/SpeciesCode={self.species}/"
                "StartDate=<a>/EndDate=<b>/Json per site and calendar year"]

    def resolve(self) -> list[Target | Outcome]:
        info = f"{LAQN_API}/Information"
        # The ERG API answered HEAD with 405 on 2026-10-14, so these targets are not HEAD-probed;
        # the site-species GET below (with a window) exercises the API instead.
        targets: list[Target | Outcome] = [
            Target(url=f"{info}/MonitoringSites/GroupName={self.group}/Json", filename="laqn_sites_london.json",
                   head_ok=False),
            Target(url=f"{info}/Species/Json", filename="laqn_species.json", head_ok=False),
            Target(url=f"{info}/MonitoringSiteSpecies/GroupName={self.group}/Json",
                   filename="laqn_site_species_london.json", head_ok=False),
        ]
        sites = self.json(targets[2].url)["Sites"]["Site"]  # also proves the API answers GET
        start, end = self.ctx.start, self.ctx.end
        if not (start and end):
            return targets
        for code in sites_measuring(sites, self.species, start, end):
            for a, b in year_chunks(start, end):
                targets.append(Target(
                    url=f"{LAQN_API}/Data/SiteSpecies/SiteCode={code}/SpeciesCode={self.species}/"
                        f"StartDate={a}/EndDate={b}/Json",
                    filename=f"laqn_{code}_{self.species}_{a}_{b}.json", resolution="site, hourly",
                    years=f"{a}..{b}", note="end date exclusive; values change after ratification", head_ok=False))
        return targets


def _as_list(value: Any) -> list[Any]:
    return value if isinstance(value, list) else [value]


def sites_measuring(sites: list[dict[str, Any]], species: str, start: dt.date, end: dt.date) -> list[str]:
    """Site codes whose ``species`` series overlaps [start, end)."""
    codes = []
    for site in sites:
        for sp in _as_list(site.get("Species", [])):
            if sp.get("@SpeciesCode") != species:
                continue
            began = dt.date.fromisoformat(sp["@DateMeasurementStarted"][:10])
            ended_s = sp.get("@DateMeasurementFinished") or ""
            ended = dt.date.fromisoformat(ended_s[:10]) if ended_s else dt.date.max
            if began < end and ended > start:
                codes.append(site["@SiteCode"])
                break
    return codes


def year_chunks(start: dt.date, end: dt.date) -> list[tuple[dt.date, dt.date]]:
    """Split [start, end) at calendar-year boundaries."""
    chunks, a = [], start
    while a < end:
        b = min(dt.date(a.year + 1, 1, 1), end)
        chunks.append((a, b))
        a = b
    return chunks


UKAIR = "https://uk-air.defra.gov.uk"


class AurnLoader(Loader):
    """DEFRA AURN pre-formatted yearly site files for sites inside the city bbox.

    Rule: (1) the AURN site search (group_id=4, open sites) HTML lists each site's UK-AIR
    ID and location; keep sites inside the city bbox (19 for London on 2026-10-14). (2) The
    site-info page gives the short site code only through the site photo file name
    ``site-photos/<CODE>_site.jpg`` (17 of 17 Greater London sites resolved on 2026-10-14);
    a site without it is recorded as failed. (3) The flat_files page for the code links
    ``datastore/data_files/site_data/<CODE>_<YEAR>.csv``; keep years in the window
    (default: the previous calendar year). These files carry R (ratified) and P
    (provisional) status flags per value. The interactive Data Selector is a manual step.
    UK-AIR robots.txt disallows /datastore/, so the data files are skipped unless
    --ignore-robots is passed.
    """

    source_id = "london_defra_aurn"
    search = (UKAIR + "/networks/find-sites?site_name=&pollutant=9999&group_id=4&closed=false&country_id=9999"
              "&region_id=9999&location_type=9999&search=Search+Network&view=advanced&action=results")

    def plan(self) -> list[str]:
        return [f"GET {self.search}", f"GET {UKAIR}/networks/site-info?uka_id=<id> per site in bbox",
                f"GET {UKAIR}/data/flat_files?site_id=<code>; targets: datastore/data_files/site_data/<code>_<year>.csv",
                "manual: the Data Selector (interactive) for other averaging periods"]

    def resolve(self) -> list[Target | Outcome]:
        get = self.ctx.session.get_text
        years = set(self.years([dt.date.today().year - 1]))
        items: list[Target | Outcome] = []
        for uka in sites_in_bbox(get(self.search), self.ctx.city.bbox):
            info_url = f"{UKAIR}/networks/site-info?uka_id={uka}"
            m = re.search(r"site-photos/([A-Z0-9]+)_site\.jpg", get(info_url))
            if not m:
                items.append(Outcome(f"_site_{uka}", info_url, "failed", error="site code not found on site-info page"))
                continue
            code = m.group(1)
            page = f"{UKAIR}/data/flat_files?site_id={code}"
            pattern = rf'href="({re.escape(UKAIR)}/datastore/data_files/site_data/{code}_(\d{{4}})\.csv[^"]*)"'
            for url, year in sorted(set(re.findall(pattern, get(page)))):
                if int(year) in years:
                    items.append(Target(url=url, filename=f"{code}_{year}.csv", landing_url=page,
                                        resolution="site, hourly", years=year,
                                        note=f"UK-AIR ID {uka}; status flags R ratified, P provisional"))
        return items


def sites_in_bbox(search_html: str, bbox: tuple[float, float, float, float]) -> list[str]:
    """UK-AIR IDs from the site-search HTML whose location falls inside bbox (W, S, E, N)."""
    west, south, east, north = bbox
    rows = re.findall(r'UK-AIR ID: (UKA\d+)</div>\s*<div class="smalltext">Location: ([-\d.]+),([-\d.]+)',
                      search_html)
    return [uka for uka, lat, lon in rows if west <= float(lon) <= east and south <= float(lat) <= north]


NOMIS = "https://www.nomisweb.co.uk/api/v01/dataset"
NOMIS_GUEST_CELLS = 25_000


class NomisMortalityLoader(JsonLoader):
    """Nomis NM_161_1 deaths by underlying cause, age band, LA and MSOA 2021, for London.

    Rule: find the dataset whose name starts with ``dataset_name``; resolve England, then
    London (region), then the geography types by description; count the areas in each type
    so that every query stays within the guest limit of 25,000 cells (a larger query is
    silently truncated to 25,000 rows, observed 2026-10-14); one query per year, level and
    cause chunk; each CSV must have exactly the expected number of data rows. On
    2026-10-14 London had 33 LAs and 1,002 MSOAs and data were returned for 2013 to 2025.
    Nomis robots.txt disallows /api/v01/dataset/, so this loader needs --ignore-robots.
    """

    source_id = "london_nomis_mortality"
    dataset_name = "Mortality statistics - underlying cause, sex and age"
    region = "London"
    levels = {"la": "local authorities: district / unitary (as of April 2023)",
              "msoa": "2021 super output areas - middle layer"}
    # Nomis CAUSE_OF_DEATH codes (codelist read 2026-10-14) for all causes and the GBD
    # PM2.5 outcomes; each returned 1,002 MSOA rows for 2023.
    causes = {0: "all causes", 1030: "I20-I25", 1060: "I60-I69", 9850: "J40-J44", 9730: "C33-C34",
              1110: "J09-J18", 1120: "J20-J22", 10511: "E11"}
    ages = (1, 20)  # 'Aged under 1' .. 'Aged 90 and over'
    select = ("date_name,geography_code,geography_name,cause_of_death_code,cause_of_death_name,"
              "gender_name,age_name,measure_name,obs_value,obs_status_name")

    def plan(self) -> list[str]:
        return [f"GET {NOMIS}/def.sdmx.json?search=*mortality* -> '{self.dataset_name}'",
                f"geography: {self.region} x {', '.join(self.levels.values())}",
                f"causes {sorted(self.causes)}; ages {self.ages[0]}..{self.ages[1]}; gender total; "
                f"chunks of at most {NOMIS_GUEST_CELLS} cells"]

    def codes(self, url: str) -> list[dict[str, Any]]:
        return self.json(url)["structure"]["codelists"]["codelist"][0]["code"]

    def resolve(self) -> list[Target | Outcome]:
        found = self.json(f"{NOMIS}/def.sdmx.json?search=*mortality*")["structure"]["keyfamilies"]["keyfamily"]
        ds = next(k["id"] for k in found if k["name"]["value"].startswith(self.dataset_name))
        geo = f"{NOMIS}/{ds}/geography"
        england = next(c["value"] for c in self.codes(f"{geo}.def.sdmx.json") if c["description"]["value"] == "England")
        types = {c["description"]["value"]: str(c["value"]) for c in self.codes(f"{geo}/{england}.def.sdmx.json")}
        region_type = next(v for k, v in types.items() if k.startswith("regions"))
        london = next(c["value"] for c in self.codes(f"{geo}/{region_type}.def.sdmx.json")
                      if c["description"]["value"] == self.region)
        n_ages = self.ages[1] - self.ages[0] + 1
        targets: list[Target | Outcome] = []
        for level, label in self.levels.items():
            gtype = next(v for k, v in types.items() if k.startswith(label)).replace(str(england), "")
            geography = f"{london}{gtype}"
            n_geo = len(self.codes(f"{geo}/{geography}.def.sdmx.json"))
            for year in self.years(range(2019, 2024)):
                for chunk in cause_chunks(list(self.causes), n_geo * n_ages, NOMIS_GUEST_CELLS):
                    query = urllib.parse.urlencode({
                        "geography": geography, "cause_of_death": ",".join(map(str, chunk)), "gender": 0,
                        "age": f"{self.ages[0]}...{self.ages[1]}", "measure": 1, "measures": 20100,
                        "time": year, "select": self.select}, safe=",.")
                    targets.append(Target(
                        url=f"{NOMIS}/{ds}.data.csv?{query}",
                        filename=f"nomis_{ds}_{level}_{year}_causes_{'-'.join(map(str, chunk))}.csv",
                        expected_rows=n_geo * n_ages * len(chunk), resolution=level, years=str(year),
                        note=f"{n_geo} areas x {len(chunk)} causes x {n_ages} ages"))
        return targets


def cause_chunks(causes: list[int], cells_per_cause: int, limit: int) -> list[list[int]]:
    """Group causes so that len(group) * cells_per_cause <= limit."""
    if cells_per_cause > limit:
        raise ValueError(f"one cause needs {cells_per_cause} cells, above the {limit} guest limit")
    size = limit // cells_per_cause
    return [causes[i:i + size] for i in range(0, len(causes), size)]
