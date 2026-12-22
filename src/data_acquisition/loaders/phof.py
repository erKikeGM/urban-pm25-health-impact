"""OHID Public Health Outcomes Framework PM2.5 indicators 93867 and 93861 from the Fingertips API.

Rule: GET /api/area_types and take the ids of the area types whose name or short name is
'Counties & UAs (from Apr 2023)' (child: the London boroughs and the City of London) and
'Regions (statistical)' (parent); then one /api/all_data/csv/by_indicator_id request per
indicator with parent area London (E12000007), and one /api/indicator_metadata/csv/by_indicator_id
request for both indicators. Each data CSV also holds the England and London region rows.
robots.txt read on 2026-10-30 disallows only /Views/ and /bin/. Fingertips closed the
connection on HEAD on 2026-10-14, so the targets are not probed.
"""
from __future__ import annotations

import urllib.parse

from .base import Outcome, Target
from .london import FINGERTIPS, JsonLoader


class FingertipsPhofPm25Loader(JsonLoader):
    """OHID PHOF PM2.5 concentration (93867) and attributable mortality fraction (93861), London boroughs."""

    source_id = "london_ohid_fingertips_phof_pm25"
    indicators = {93867: "pm25_concentration", 93861: "pm25_attributable_fraction"}
    child_area, parent_area, parent_area_code = "Counties & UAs (from Apr 2023)", "Regions (statistical)", "E12000007"

    def area_types_url(self) -> str:
        return f"{FINGERTIPS}/api/area_types"

    def data_url(self, indicator: int, child: int, parent: int) -> str:
        query = urllib.parse.urlencode({"indicator_ids": indicator, "child_area_type_id": child,
                                        "parent_area_type_id": parent, "parent_area_code": self.parent_area_code})
        return f"{FINGERTIPS}/api/all_data/csv/by_indicator_id?{query}"

    def metadata_url(self) -> str:
        ids = ",".join(str(i) for i in self.indicators)
        return f"{FINGERTIPS}/api/indicator_metadata/csv/by_indicator_id?indicator_ids={ids}"

    def plan(self) -> list[str]:
        return [f"GET {self.area_types_url()} (ids of '{self.child_area}' and '{self.parent_area}')",
                f"targets: {FINGERTIPS}/api/all_data/csv/by_indicator_id for "
                f"{', '.join(str(i) for i in self.indicators)} within {self.parent_area_code}",
                f"target: {self.metadata_url()}"]

    def resolve(self) -> list[Target | Outcome]:
        listing = self.json(self.area_types_url())
        ids = {}
        for name in (self.child_area, self.parent_area):
            matches = [a["Id"] for a in listing if name in (a.get("Name"), a.get("Short"))]
            if len(matches) != 1:
                raise ValueError(f"area type {name!r} matched {len(matches)} entries of /api/area_types")
            if type(matches[0]) is not int or matches[0] <= 0:
                raise ValueError(f"area type {name!r} has a non-integer or non-positive id {matches[0]!r}")
            ids[name] = matches[0]
        child, parent = ids[self.child_area], ids[self.parent_area]
        common = dict(landing_url=self.row["source_url"], years="all published years", head_ok=False)
        targets: list[Target | Outcome] = [
            Target(url=self.data_url(indicator, child, parent),
                   filename=f"fingertips_phof_{indicator}_{label}_utla_london.csv",
                   resolution="England, London region and London upper tier local authorities",
                   note=f"indicator {indicator}; child area type {child} ({self.child_area}), parent "
                        f"{self.parent_area_code} (area type {parent}, {self.parent_area})", **common)
            for indicator, label in self.indicators.items()]
        targets.append(Target(url=self.metadata_url(), filename="fingertips_phof_pm25_indicator_metadata.csv",
                              note=f"indicators {', '.join(str(i) for i in self.indicators)}", **common))
        return targets
