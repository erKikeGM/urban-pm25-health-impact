"""London burden inputs: MSOA 2021 geography, MSOA population, life tables,
and the WHO GHE methods document (standard loss function).

The registry rows for these sources were added on 2026-10-15 (PR 26); the research notes
behind them requested every landing page and API named below that day. Data URLs are
resolved at run time from the registry source_url and written to provenance.

London is decided by the OA to LSOA to MSOA to LAD lookup: the lookup loader keeps the rows
with ``LAD22CD LIKE 'E09%'`` (server-side), and the boundary and centroid loaders read the
London MSOA21CD codes from that landed lookup file. Run the lookup loader first.
"""
from __future__ import annotations

import csv
import datetime as dt
import io
import json
import urllib.parse
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from .base import Loader, Outcome, Target, scrub, sha256_file
from .http import HostBusy, RobotsDisallowed, SizeCapExceeded
from .london import FINGERTIPS, ONS, JsonLoader

LONDON_LAD_WHERE = "LAD22CD LIKE 'E09%'"
MAX_PAGE = 2000  # never ask ArcGIS for more rows per request than this, whatever the layer allows
CODES_PER_QUERY = 200  # codes per IN list: a where clause of about 2.6 kB in a POST body
MAX_REQUESTS = 100  # query requests one target may plan; more fails the resolution before any is sent
FORM = {"Content-Type": "application/x-www-form-urlencoded"}
BNG_WKID = 27700


@dataclass
class ArcGisQueryTarget(Target):
    """One output file assembled at fetch time from several POST queries to one layer."""

    forms: list[dict[str, str]] = field(default_factory=list)  # one form-encoded body per request
    expected_count: int = 0  # records the assembled file must hold
    out_format: str = "csv"  # "csv" (attributes) or "geojson" (features)
    count_fields: tuple[str, ...] = ()  # distinct values of these fields are reported in the note
    key_field: str = ""  # every record must carry a distinct value of this field


def chunks(values: list[str], size: int) -> list[list[str]]:
    return [values[i:i + size] for i in range(0, len(values), size)]


def in_clause(field_name: str, codes: list[str]) -> str:
    quoted = ",".join("'" + c.replace("'", "''") + "'" for c in codes)
    return f"{field_name} IN ({quoted})"


def check_requests(n: int, what: str) -> None:
    if n > MAX_REQUESTS:
        raise LookupError(f"{what} would need {n:,} query requests, more than MAX_REQUESTS={MAX_REQUESTS}")


def first_xy(geometry: dict[str, Any]) -> tuple[float, float]:
    """First coordinate pair of a GeoJSON geometry (Point, Polygon or MultiPolygon)."""
    coords: Any = geometry["coordinates"]
    while isinstance(coords[0], list):
        coords = coords[0]
    return float(coords[0]), float(coords[1])


def london_msoa_codes(lookup_csv: Path) -> list[str]:
    """Sorted distinct MSOA21CD of the London rows (LAD22CD starting E09) of the landed lookup."""
    with lookup_csv.open("r", encoding="utf-8", newline="") as fh:
        return sorted({r["MSOA21CD"] for r in csv.DictReader(fh) if r["LAD22CD"].startswith("E09")})


class ArcGisLayerLoader(JsonLoader):
    """Shared steps for ONS Open Geography FeatureServer layers.

    Rule: GET <registry source_url>?f=json (the ArcGIS item) gives the service URL in
    ``url``; GET <service>/<layer>?f=json gives maxRecordCount, the field list and the
    spatial reference. Queries are POSTs with form-encoded parameters to <layer>/query.
    """

    layer = 0

    def layer_info(self) -> tuple[str, dict[str, Any], dict[str, Any]]:
        item = self.json(self.row["source_url"] + "?f=json")
        layer_url = f"{item['url'].rstrip('/')}/{self.layer}"
        return layer_url, item, self.json(layer_url + "?f=json")

    @staticmethod
    def describe(item: dict[str, Any], meta: dict[str, Any]) -> str:
        modified = dt.datetime.fromtimestamp(item["modified"] / 1000, dt.timezone.utc).date().isoformat()
        wkid = meta.get("extent", {}).get("spatialReference", {}).get("wkid")
        return (f"ArcGIS item {item['id']} modified {modified}; layer '{meta.get('name')}' stored in wkid {wkid}, "
                f"maxRecordCount {meta.get('maxRecordCount')}")

    def query(self, layer_url: str, form: dict[str, str]) -> dict[str, Any]:
        url = layer_url + "/query"
        resp = self.ctx.session.request("POST", url, FORM, urllib.parse.urlencode(form).encode())
        if resp.status != 200:
            raise OSError(f"HTTP {resp.status} for {url}")
        doc = json.loads(resp.body)
        if "error" in doc:
            raise OSError(f"ArcGIS error: {scrub(json.dumps(doc['error']))}")
        return doc

    def _probe_one(self, t: Target) -> Outcome:
        if isinstance(t, ArcGisQueryTarget):
            return Outcome(t.filename, t.url, "not_probed", note=f"{len(t.forms)} query request(s) are sent only "
                           f"with --fetch; {t.note}")
        return super()._probe_one(t)

    def _download(self, t: Target, dest: Path) -> Outcome:
        if not isinstance(t, ArcGisQueryTarget):
            return super()._download(t, dest)
        layer_url = t.url.rsplit("/query", 1)[0]
        try:
            docs = [self.query(layer_url, form) for form in t.forms]
        except HostBusy:
            raise
        except RobotsDisallowed as err:
            return Outcome(t.filename, t.url, "skipped_robots", error=str(err), note=t.note)
        except SizeCapExceeded as err:
            return Outcome(t.filename, t.url, "skipped_size", error=str(err), note="rerun with --allow-large")
        except Exception as err:
            return Outcome(t.filename, t.url, "failed", error=f"{type(err).__name__}: {err}", note=t.note)
        if t.out_format == "geojson":
            records = [f for d in docs for f in d.get("features", [])]
            values = [f.get("properties") or {} for f in records]
        else:
            records = [f["attributes"] for d in docs for f in d.get("features", [])]
            values = records
        if len(records) != t.expected_count:
            return Outcome(t.filename, t.url, "failed", 200, error=f"expected {t.expected_count} records, got "
                           f"{len(records)} from {len(docs)} request(s)", note=t.note)
        keys = len({v.get(t.key_field) for v in values})
        if keys != len(records):
            return Outcome(t.filename, t.url, "failed", 200, error=f"{len(records)} records but {keys} distinct "
                           f"{t.key_field} (repeated pages?)", note=t.note)
        distinct = "; ".join(f"{len({v.get(k) for v in values}):,} distinct {k}" for k in t.count_fields)
        extra = f"{len(records):,} records from {len(docs)} POST request(s)" + (f"; {distinct}" if distinct else "")
        try:
            if t.out_format == "geojson":
                ctype, crs_note = "application/geo+json", self._write_geojson(dest, docs, records)
                extra += f"; {crs_note}"
            else:
                ctype = "text/csv"
                self._write_csv(dest, records)
        except ValueError as err:
            return Outcome(t.filename, t.url, "failed", 200, error=str(err), note=t.note)
        return Outcome(t.filename, t.url, "ok", 200, dest.stat().st_size, sha256_file(dest), ctype,
                       note=f"{t.note}; {extra}")

    @staticmethod
    def _write_csv(dest: Path, rows: list[dict[str, Any]]) -> None:
        buf = io.StringIO()
        writer = csv.DictWriter(buf, fieldnames=list(rows[0]) if rows else [], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
        _replace(dest, buf.getvalue().encode("utf-8"))

    @staticmethod
    def _write_geojson(dest: Path, docs: list[dict[str, Any]], features: list[dict[str, Any]]) -> str:
        """Merge the pages into one FeatureCollection in EPSG:27700; returns a note on the CRS."""
        server_crs = docs[0].get("crs") if docs else None
        if features:
            x, y = first_xy(features[0]["geometry"])
            if abs(x) <= 180 and abs(y) <= 90:
                raise ValueError(f"first coordinate ({x}, {y}) looks like degrees, not British National Grid")
        crs = server_crs or {"type": "name", "properties": {"name": f"EPSG:{BNG_WKID}"}}
        doc = {"type": "FeatureCollection", "crs": crs, "features": features}
        _replace(dest, json.dumps(doc, separators=(",", ":")).encode("utf-8"))
        named = f"server crs member {json.dumps(server_crs)}" if server_crs else "no crs member from the server"
        return f"coordinates in EPSG:{BNG_WKID} (outSR={BNG_WKID}; {named})"


def _replace(dest: Path, payload: bytes) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(dest.name + ".part")
    part.write_bytes(payload)
    part.replace(dest)


class OaLookup2021Loader(ArcGisLayerLoader):
    """OA 2021 to LSOA 2021 to MSOA 2021 to LAD 2022 exact-fit lookup V3, London rows only.

    Rule: the ArcGIS item of the registry source_url (b9ca90c10aaa4b8d9791e9859a38ca67)
    gives the FeatureServer; a count query with ``LAD22CD LIKE 'E09%'`` gives the number of
    London OAs (26,369 on 2026-10-15); the rows are then read in pages of
    min(maxRecordCount, 2000) (maxRecordCount was 1,000 on 2026-10-15), ordered by OA21CD,
    and written as one CSV. The file must hold exactly the counted rows. Expected on
    2026-10-15: 4,994 distinct LSOA21CD, 1,002 distinct MSOA21CD, 33 LAD22CD.
    """

    source_id = "london_ons_oa_lsoa_msoa_lad_2021_lookup"
    filename = "OA21_LSOA21_MSOA21_LAD22_EW_LU_V3_london.csv"

    def plan(self) -> list[str]:
        return [f"GET {self.row['source_url']}?f=json -> service url; GET <service>/{self.layer}?f=json",
                f"POST <layer>/query where={LONDON_LAD_WHERE} returnCountOnly=true",
                f"POST <layer>/query in pages of min(maxRecordCount, {MAX_PAGE}) ordered by OA21CD -> {self.filename}"]

    def resolve(self) -> list[Target | Outcome]:
        layer_url, item, meta = self.layer_info()
        count = int(self.query(layer_url, {"where": LONDON_LAD_WHERE, "returnCountOnly": "true", "f": "json"})["count"])
        if count == 0:
            raise LookupError(f"the count query for {LONDON_LAD_WHERE} returned 0 records")
        page = min(int(meta["maxRecordCount"]), MAX_PAGE)
        check_requests(-(-count // page), f"{count:,} records in pages of {page}")
        forms = [{"where": LONDON_LAD_WHERE, "outFields": "*", "returnGeometry": "false", "orderByFields": "OA21CD",
                  "resultOffset": str(offset), "resultRecordCount": str(page), "f": "json"}
                 for offset in range(0, count, page)]
        return [ArcGisQueryTarget(
            url=layer_url + "/query", filename=self.filename, method="POST",
            landing_url=f"https://www.arcgis.com/home/item.html?id={item['id']}", resolution="OA 2021, London",
            years="2021 OA, LSOA and MSOA; LAD 2022",
            note=f"{self.describe(item, meta)}; where {LONDON_LAD_WHERE}; count {count:,}; pages of {page}",
            forms=forms, expected_count=count, count_fields=("LSOA21CD", "MSOA21CD", "LAD22CD"), key_field="OA21CD")]


class MsoaLayerLoader(ArcGisLayerLoader):
    """London MSOA 2021 features of one layer, selected by the codes of the landed lookup.

    Rule: read the distinct MSOA21CD of the London rows of the lookup file landed by
    ``london_ons_oa_lsoa_msoa_lad_2021_lookup`` (1,002 on 2026-10-15); POST IN-list queries
    of at most min(CODES_PER_QUERY, maxRecordCount) codes, outSR=27700, f=geojson; merge
    the features into one GeoJSON file that must hold one feature per code.
    """

    filename = ""
    resolution = ""

    def lookup_file(self) -> Path:
        return (self.ctx.root / "data" / "landing" / OaLookup2021Loader.source_id / OaLookup2021Loader.filename)

    def plan(self) -> list[str]:
        return [f"London codes: MSOA21CD of {self.lookup_file().relative_to(self.ctx.root)} (run the lookup first)",
                f"GET {self.row['source_url']}?f=json -> service url; GET <service>/{self.layer}?f=json",
                f"POST <layer>/query where=MSOA21CD IN (<= {CODES_PER_QUERY} codes) outSR={BNG_WKID} "
                f"f=geojson -> {self.filename}"]

    def resolve(self) -> list[Target | Outcome]:
        lookup = self.lookup_file()
        if not lookup.is_file():
            raise FileNotFoundError(f"{lookup.relative_to(self.ctx.root)} is missing: run "
                                    f"{OaLookup2021Loader.source_id} with --fetch first")
        codes = london_msoa_codes(lookup)
        if not codes:
            raise LookupError(f"{lookup.relative_to(self.ctx.root)} holds no London (E09) MSOA21CD")
        layer_url, item, meta = self.layer_info()
        size = min(CODES_PER_QUERY, int(meta["maxRecordCount"]))
        check_requests(-(-len(codes) // size), f"{len(codes):,} codes in IN lists of {size}")
        forms = [{"where": in_clause("MSOA21CD", part), "outFields": "*", "returnGeometry": "true",
                  "outSR": str(BNG_WKID), "orderByFields": "MSOA21CD", "f": "geojson"}
                 for part in chunks(codes, size)]
        return [ArcGisQueryTarget(
            url=layer_url + "/query", filename=self.filename, method="POST",
            landing_url=f"https://www.arcgis.com/home/item.html?id={item['id']}", resolution=self.resolution,
            years="MSOA 2021", note=f"{self.describe(item, meta)}; {len(codes):,} London MSOA21CD from the lookup "
                                    f"(sha256 {sha256_file(lookup)[:12]}) in IN lists of at most {size}",
            forms=forms, expected_count=len(codes), out_format="geojson", count_fields=("MSOA21CD",),
            key_field="MSOA21CD")]


class MsoaBoundariesLoader(MsoaLayerLoader):
    """MSOA December 2021 boundaries EW BGC V3 (generalised 20 m, clipped), London only."""

    source_id = "london_ons_msoa_2021_boundaries"
    filename = "MSOA21_EW_BGC_V3_london.geojson"
    resolution = "MSOA 2021 polygons, generalised 20 m"


class MsoaCentroidsLoader(MsoaLayerLoader):
    """MSOA December 2021 EW population-weighted centroids V2, London only."""

    source_id = "london_ons_msoa_2021_pwc"
    filename = "MSOA21_EW_PWC_V2_london.geojson"
    resolution = "MSOA 2021 population-weighted points"


class OnsEditionLoader(JsonLoader):
    """Every download of one ONS dataset edition: the registry source_url is the edition page.

    Rule: GET <edition page>/data (ONS page JSON); targets are downloads[].file served at
    /file?uri=<edition path>/<file>; release_date = the newest versions[].updateDate (the day
    the previous version was replaced), else description.releaseDate. A reused "current"
    edition keeps its first releaseDate (2015-09-22 for the UK life tables on 2026-10-15),
    while its newest versions[] entry was 2025-12-10, the release date the page shows.
    """

    resolution = ""
    years = ""

    def plan(self) -> list[str]:
        return [f"GET {self.row['source_url']}/data",
                f"targets: {ONS}/file?uri=<edition path>/<downloads[].file>"]

    def resolve(self) -> list[Target | Outcome]:
        page = self.row["source_url"].rstrip("/")
        meta = self.json(page + "/data")
        updates = [v.get("updateDate") or "" for v in meta.get("versions", [])]
        release = (max(updates, default="") or meta["description"].get("releaseDate") or "")[:10] or None
        path = urllib.parse.urlsplit(page).path
        return [Target(url=f"{ONS}/file?uri={path}/{f['file']}", filename=f["file"], release_date=release,
                       landing_url=page, resolution=self.resolution, years=self.years,
                       note=f"edition '{meta['description'].get('edition', '')}'")
                for f in meta.get("downloads", [])]


class MsoaMidyearSingleYearLoader(OnsEditionLoader):
    """ONS MSOA mid-year estimates by single year of age and sex, edition mid-2022 (revised) to mid-2024.

    On 2026-10-15 the edition listed sapemsoasyoa20222024.xlsx (19.4 MB, released 2025-11-07).
    The older mid-2011 to mid-2022 edition (76.8 MB) is a different page and is not fetched.
    """

    source_id = "london_ons_msoa_midyear_population_single_year"
    resolution = "MSOA, single year of age, sex"
    years = "mid-2022 (revised) to mid-2024"


class MsoaMidyearQuinaryLoader(OnsEditionLoader):
    """ONS MSOA mid-year estimates by quinary age and sex (accredited), mid-2022 (revised) to mid-2024.

    On 2026-10-15 the edition listed sapemsoaquinaryage20222024.xlsx (5.2 MB, released 2025-11-07).
    """

    source_id = "london_ons_msoa_midyear_population_quinary"
    resolution = "MSOA, five-year age group, sex"
    years = "mid-2022 (revised) to mid-2024"


class MsoaMidyearSingleYearDec2026Loader(OnsEditionLoader):
    """ONS MSOA mid-year estimates by single year of age and sex, edition mid-2025 with revised mid-2022 to mid-2024.

    Released 2026-12-01 (edition 'Mid-2025 including revised mid-2022 to mid-2024 (Dec 2026)'); on 2026-12-16 the
    edition listed sapemsoasyoa20222025.xlsx only. The file lands next to the earlier edition's file, in the landing
    directory of london_ons_msoa_midyear_population_single_year, which the study reads (src/study/population.py).
    """

    source_id = "london_ons_msoa_midyear_population_single_year_dec2026"
    landing_source_id = MsoaMidyearSingleYearLoader.source_id
    resolution = "MSOA, single year of age, sex"
    years = "mid-2022 to mid-2024 (revised) and mid-2025"


class MsoaMidyearQuinaryDec2026Loader(OnsEditionLoader):
    """ONS MSOA mid-year estimates by quinary age and sex (accredited), mid-2025 with revised mid-2022 to mid-2024.

    Released 2026-12-01; on 2026-12-16 the edition listed sapemsoaquinaryage20222025.xlsx only. Lands next to the
    earlier edition's file, in the landing directory of london_ons_msoa_midyear_population_quinary.
    """

    source_id = "london_ons_msoa_midyear_population_quinary_dec2026"
    landing_source_id = MsoaMidyearQuinaryLoader.source_id
    resolution = "MSOA, five-year age group, sex"
    years = "mid-2022 to mid-2024 (revised) and mid-2025"


class NationalLifeTablesUkLoader(OnsEditionLoader):
    """ONS National life tables, UK, 1980-1982 to 2022-2024 (current edition).

    On 2026-10-15 the edition listed nltuk198020223.xlsx (608,706 bytes, released 2025-12-10).
    """

    source_id = "london_ons_national_life_tables_uk"
    resolution = "United Kingdom, single year of age 0 to 100, by sex"
    years = "1980-1982 to 2022-2024"


class WhoGheMethodsLoader(Loader):
    """WHO GHE 2023 DALY methods PDF (standard loss function, Table 2.1): the registry source_url.

    On 2026-10-15 the PDF was 1,299,998 bytes, 48 pages, Last-Modified 2026-10-01.
    """

    source_id = "global_who_ghe2023_daly_methods"

    def plan(self) -> list[str]:
        return [f"target: {self.row['source_url']}"]

    def resolve(self) -> list[Target | Outcome]:
        url = self.row["source_url"]
        return [Target(url=url, filename=urllib.parse.urlsplit(url).path.rsplit("/", 1)[1],
                       landing_url=self.row["documentation_url"], resolution="global", years="2000-2023",
                       note="reference document for the WHO standard loss function (Table 2.1)")]
