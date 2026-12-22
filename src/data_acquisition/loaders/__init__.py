"""Data loaders for the London study. See docs/REPRODUCE.md."""
from __future__ import annotations

from .base import Loader
from .burden import (MsoaBoundariesLoader, MsoaCentroidsLoader,
                     MsoaMidyearQuinaryDec2026Loader, MsoaMidyearQuinaryLoader, MsoaMidyearSingleYearDec2026Loader,
                     MsoaMidyearSingleYearLoader, NationalLifeTablesUkLoader, OaLookup2021Loader, WhoGheMethodsLoader)
from .census import CensusOdwp01ewLoader, CensusWd001Loader
from .credentialed import (CamsEac4Loader, CamsEuropeAirQualityLoader, Era5LandLoader,
                           OpenAqLoader)
from .global_layers import GhslLoader, WhoGheLoader, WhoGheYldLoader, WhoGheYllLoader
from .london import (AurnLoader, Iod2025Loader, Laei2022Loader, LaqnLoader,
                     NomisMortalityLoader, OnsLsoaMidyearLoader)
from .phof import FingertipsPhofPm25Loader

LOADERS: dict[str, type[Loader]] = {cls.source_id: cls for cls in (
    LaqnLoader, AurnLoader, OnsLsoaMidyearLoader,
    NomisMortalityLoader, Laei2022Loader, Iod2025Loader,
    GhslLoader, WhoGheLoader, WhoGheYllLoader, WhoGheYldLoader,
    CamsEac4Loader, CamsEuropeAirQualityLoader, Era5LandLoader, OpenAqLoader,
    OaLookup2021Loader, MsoaBoundariesLoader, MsoaCentroidsLoader, MsoaMidyearSingleYearLoader,
    MsoaMidyearQuinaryLoader, NationalLifeTablesUkLoader, WhoGheMethodsLoader,
    CensusOdwp01ewLoader, CensusWd001Loader, FingertipsPhofPm25Loader,
    MsoaMidyearSingleYearDec2026Loader, MsoaMidyearQuinaryDec2026Loader,
)}
