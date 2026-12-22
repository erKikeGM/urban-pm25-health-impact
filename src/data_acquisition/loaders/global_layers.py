"""Global anonymous layers: GHSL tiles, WHO GHE DALY, YLL and YLD workbooks.

None of these servers can clip to a bounding box, so the loaders select the smallest
published unit that covers the city (GHSL tile, WHO country
workbook); clipping to the city happens in staging.
"""
from __future__ import annotations

import io
import json
import math
import re
import struct
import zipfile

from .base import Loader, Outcome, Target

GHSL_SCHEMA = "https://ghsl.jrc.ec.europa.eu/download/GHSL_data_54009_shapefile.zip"
GHSL_FTP = "https://jeodpp.jrc.ec.europa.eu/ftp/jrc-opendata/GHSL"
EARTH_RADIUS_M = 6378137.0  # ESRI:54009 World_Mollweide uses the WGS84 semi-major axis


def mollweide(lon: float, lat: float) -> tuple[float, float]:
    """Forward Mollweide (spherical, R = 6378137 m), Newton iteration for the auxiliary angle."""
    phi = math.radians(lat)
    theta = phi
    if abs(abs(phi) - math.pi / 2) > 1e-12:
        for _ in range(100):
            delta = -(2 * theta + math.sin(2 * theta) - math.pi * math.sin(phi)) / (2 + 2 * math.cos(2 * theta))
            theta += delta
            if abs(delta) < 1e-12:
                break
    x = (2 * math.sqrt(2) / math.pi) * EARTH_RADIUS_M * math.radians(lon) * math.cos(theta)
    return x, math.sqrt(2) * EARTH_RADIUS_M * math.sin(theta)


def parse_dbf(data: bytes) -> list[dict[str, str]]:
    """Read a dBASE III table (the attribute file of a shapefile) into string dicts."""
    n_records, header_len, record_len = struct.unpack("<IHH", data[4:12])
    fields = []
    for off in range(32, header_len - 1, 32):
        name = data[off:off + 11].split(b"\0", 1)[0].decode("ascii")
        fields.append((name, data[off + 16]))
    rows = []
    for i in range(n_records):
        rec = data[header_len + i * record_len: header_len + (i + 1) * record_len]
        if rec[:1] == b"*":
            continue  # deleted record
        pos, row = 1, {}
        for name, length in fields:
            row[name] = rec[pos:pos + length].decode("latin-1").strip()
            pos += length
        rows.append(row)
    return rows


def tiles_for_bbox(tiles: list[dict[str, str]], bbox: tuple[float, float, float, float]) -> list[str]:
    """GHSL tile ids whose Mollweide bounds intersect the projected WGS84 bbox (W, S, E, N).

    Parallels are straight lines in Mollweide and x grows with |lon| at fixed latitude, so
    the four projected corners bound the projected box.
    """
    west, south, east, north = bbox
    corners = [mollweide(lon, lat) for lon in (west, east) for lat in (south, north)]
    xmin, xmax = min(c[0] for c in corners), max(c[0] for c in corners)
    ymin, ymax = min(c[1] for c in corners), max(c[1] for c in corners)
    return sorted(t["tile_id"] for t in tiles
                  if float(t["left"]) < xmax and float(t["right"]) > xmin
                  and float(t["bottom"]) < ymax and float(t["top"]) > ymin)


class GhslLoader(Loader):
    """GHS-POP and GHS-BUILT-S R2023A, epoch E2020, 100 m Mollweide tiles covering the city.

    Rule: download the published tile schema (GHSL_data_54009_shapefile.zip, 1,330,530
    bytes on 2026-10-14), read tile_id and Mollweide bounds from its .dbf, project the city
    bbox and keep the intersecting tiles. London (x -38.1 km to +25.0 km) falls entirely in
    R3_C19, whose west edge is x = -41,000 m. Tile URL pattern verified 2026-10-14:
    POP R3_C19 41,019,822 bytes, BUILT-S R3_C19 17,382,451 bytes.
    """

    source_id = "ghsl"
    products = ("GHS_POP", "GHS_BUILT_S")
    release, epoch, grid = "R2023A", "E2020", "54009_100"

    def tile_url(self, product: str, tile: str) -> str:
        stem = f"{product}_{self.epoch}_GLOBE_{self.release}_{self.grid}"
        return f"{GHSL_FTP}/{product}_GLOBE_{self.release}/{stem}/V1-0/tiles/{stem}_V1_0_{tile}.zip"

    def plan(self) -> list[str]:
        return [f"GET {GHSL_SCHEMA}; intersect projected bbox {self.ctx.city.bbox} with tile bounds",
                f"targets: {self.tile_url('<product>', '<tile>')} for {', '.join(self.products)}"]

    def resolve(self) -> list[Target | Outcome]:
        resp = self.ctx.session.request("GET", GHSL_SCHEMA, max_bytes=20_000_000)
        if resp.status != 200:
            raise OSError(f"HTTP {resp.status} for {GHSL_SCHEMA}")
        with zipfile.ZipFile(io.BytesIO(resp.body)) as z:
            dbf = next(n for n in z.namelist() if n.endswith(".dbf"))
            tiles = tiles_for_bbox(parse_dbf(z.read(dbf)), self.ctx.city.bbox)
        targets: list[Target | Outcome] = [Target(url=GHSL_SCHEMA, filename="GHSL_data_54009_shapefile.zip",
                                                  note="tile schema used to select tiles")]
        for product in self.products:
            for tile in tiles:
                targets.append(Target(url=self.tile_url(product, tile), filename=self.tile_url(product, tile).rsplit("/", 1)[1],
                                      landing_url=self.row["documentation_url"], resolution="100 m Mollweide tile",
                                      years=self.epoch, note=f"tile {tile} covers {self.ctx.city.city_id} bbox"))
        return targets


def who_ghe_link(measure: str) -> re.Pattern[str]:
    """CDN link of a WHO GHE country workbook: <measure>_bycountry_age_sex_<year>_<date>.xlsx?sfvrsn=<token>."""
    return re.compile(r'https://cdn\.who\.int/[^"\']*/(' + measure + r'_bycountry_age_sex_(\d{4})_(\d{4}-\d{2}-\d{2})\.xlsx)'
                      r'\?sfvrsn=[\w]+')


class WhoGheLoader(Loader):
    """WHO GHE DALY workbooks by country, age and sex, scraped from the DALY page.

    Rule: GET the registry source_url; keep links matching
    daly_bycountry_age_sex_<year>_<release date>.xlsx?sfvrsn=<token> for years in the
    window (default 2019 to 2023); release_date is the date in the file name (2026-10-01
    on 2026-10-14; the 2021 file was 12,304,537 bytes).
    """

    source_id = "who_ghe_dalys"
    measure = "daly"
    link = who_ghe_link(measure)

    def plan(self) -> list[str]:
        return [f"GET {self.row['source_url']}", f"targets: links {self.measure}_bycountry_age_sex_<year>_<date>.xlsx"]

    def resolve(self) -> list[Target | Outcome]:
        page = self.ctx.session.get_text(self.row["source_url"]).replace("&amp;", "&")
        years = {str(y) for y in self.years(range(2019, 2024))}
        seen: dict[str, Target] = {}
        for m in self.link.finditer(page):
            filename, year, release = m.group(1), m.group(2), m.group(3)
            if year in years:
                seen[filename] = Target(url=m.group(0), filename=filename, release_date=release,
                                        landing_url=self.row["source_url"], resolution="country, age, sex",
                                        years=year)
        return list(seen.values())


class WhoGheYllLoader(WhoGheLoader):
    """WHO GHE YLL workbooks by country, age and sex, scraped from the DALY page.

    The DALY page lists the YLL and YLD country workbooks under its own downloads (no
    separate YLL or YLD page was linked on 2026-10-18); same rule as WhoGheLoader with
    yll_bycountry_age_sex_<year>_<release date>.xlsx.
    """

    source_id = "who_ghe_yll"
    measure = "yll"
    link = who_ghe_link(measure)


class WhoGheYldLoader(WhoGheLoader):
    """WHO GHE YLD workbooks by country, age and sex, scraped from the DALY page.

    Same rule as WhoGheYllLoader with yld_bycountry_age_sex_<year>_<release date>.xlsx.
    """

    source_id = "who_ghe_yld"
    measure = "yld"
    link = who_ghe_link(measure)
