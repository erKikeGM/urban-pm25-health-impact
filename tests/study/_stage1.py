"""Shared skip helpers for the stage 1 tests (study container only; data may be absent)."""
from __future__ import annotations

import os
import unittest
from pathlib import Path

try:
    import numpy  # noqa: F401
    import pandas  # noqa: F401
    import scipy  # noqa: F401
    MISSING = ""
except ImportError as exc:  # host interpreter without the study environment
    MISSING = f"study packages not installed ({exc}); run `make study-test`"

needs_study = unittest.skipIf(bool(MISSING), MISSING)


def data_root() -> Path:
    return Path(os.environ.get("DALY_DATA_DIR", "/data"))


def require(case: unittest.TestCase, relative: str) -> Path:
    """Path under DALY_DATA_DIR, or skip the test when it is absent."""
    path = data_root() / relative
    if not path.exists():
        case.skipTest(f"absent: {path}")
    return path
