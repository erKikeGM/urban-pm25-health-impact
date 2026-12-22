"""Figure facts and the MSOA table behind the DALY map (src/study/figures.py): run() writes them only when given a
table directory, the JSON equals the facts that run() returns, and the table holds one row per MSOA whose crude rate,
age-standardized rate, Income change and band ratio give the percentiles drawn on the map. Skipped as test_figures.py
is: when the boundaries under DALY_DATA_DIR or the stage outputs are absent."""
from __future__ import annotations

import csv
import json
import tempfile
import unittest
from pathlib import Path

from tests.study._stage1 import data_root, needs_study, require

try:
    import matplotlib  # noqa: F401
    import numpy as np

    from src.study import figures as F
except ImportError:
    F = None


@needs_study
@unittest.skipIf(F is None, "matplotlib not installed; run make study-test")
class FigureTableTests(unittest.TestCase):
    def test_facts_and_msoa_table_are_written_on_request(self):
        require(self, str(F.BOUNDARIES))
        for name in ("population_msoa_age.csv", "exposure_inputs/cams_cells_annual.csv",
                     "exposure_inputs_v2/monitors_v2_annual.csv", "exposure_b2/exposure_b2_msoa_year.csv",
                     "daly/attributable_daly_msoa.csv", "sensitivity/deprivation_allocation_msoa.csv"):
            if not (F.STAGE_DIR / name).exists():
                self.skipTest(f"absent: {F.STAGE_DIR / name}")
        with tempfile.TemporaryDirectory() as pdfs, tempfile.TemporaryDirectory() as tables:
            F.run(data_root(), F.STAGE_DIR, Path(pdfs))
            self.assertEqual(list(Path(tables).iterdir()), [], "nothing is written without a table directory")
            facts = F.run(data_root(), F.STAGE_DIR, Path(pdfs), Path(tables))
            written = json.loads((Path(tables) / F.FACTS_FILE).read_text(encoding="utf-8"))
            self.assertEqual(written, json.loads(json.dumps(facts)))
            with (Path(tables) / F.TABLE_FILE).open(encoding="utf-8", newline="") as f:
                rows = list(csv.DictReader(f))
        self.assertEqual(list(rows[0]), list(F.TABLE_COLUMNS))
        self.assertEqual(len(rows), 1002)
        self.assertEqual([r["msoa_code"] for r in rows], sorted(r["msoa_code"] for r in rows))
        daly = facts["daly"]
        for column, key in (("daly_per_100k", None), ("daly_asr25", "asr25"), ("income_change", "income_change")):
            values = [float(r[column]) for r in rows]
            q = np.percentile(values, [5, 50, 95])
            want = daly if key is None else daly[key]
            self.assertTrue(np.allclose(q, [want["p5"], want["median"], want["p95"]], atol=2e-6), column)
        blank = [r["msoa_code"] for r in rows if r["band_ratio"] == ""]
        self.assertEqual(blank, ["E02000001"])
        self.assertEqual(len(blank), daly["band_ratio"]["no_point_estimate"])


if __name__ == "__main__":
    unittest.main()
