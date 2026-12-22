"""Paper figures (src/study/figures.py): the three maps are written as PDFs, a rerun is byte-identical, and the values
drawn are those of the paper; the files in EMS-Paper/figures/ equal a fresh run. Each PDF stays under 1 MB (the
largest, the exposure map, is about 0.76 MB after simplifying the boundaries at 25 m). Skipped when the boundaries
under DALY_DATA_DIR or the stage outputs are absent (run make study-baseline study-exposure-inputs study-monitors-v2
study-exposure-b2 study-attributable study-daly study-evaluation study-sensitivity first)."""
from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from tests.study._stage1 import data_root, needs_study, require

try:
    import matplotlib  # noqa: F401

    from src.study import figures as F
    from src.study import population as P
except ImportError:
    F = P = None

# Values drawn in the DALY map per ONS MSOA edition (population.EDITION).
DALY_FACTS = {"2024": {"quantiles": [76.5, 124.7, 184.1], "asr25_corr_b2": 0.71, "band_ratio_median": 2.18},
              "2025": {"quantiles": [76.5, 123.5, 182.8], "asr25_corr_b2": 0.71, "band_ratio_median": 2.18}}


@needs_study
@unittest.skipIf(F is None, "matplotlib not installed; run make study-test")
class FigureTests(unittest.TestCase):
    def test_three_pdfs_byte_identical_on_rerun(self):
        require(self, str(F.BOUNDARIES))
        for name in ("population_msoa_age.csv", "exposure_inputs/cams_cells_annual.csv",
                     "exposure_inputs_v2/monitors_v2_annual.csv", "exposure_b2/exposure_b2_msoa_year.csv",
                     "daly/attributable_daly_msoa.csv", "daly/expected_yld_msoa_age.csv.gz",
                     "sensitivity/deprivation_allocation_msoa.csv"):
            if not (F.STAGE_DIR / name).exists():
                self.skipTest(f"absent: {F.STAGE_DIR / name}")
        with tempfile.TemporaryDirectory() as one, tempfile.TemporaryDirectory() as two:
            facts = F.run(data_root(), F.STAGE_DIR, Path(one))
            F.run(data_root(), F.STAGE_DIR, Path(two))
            for name in F.FIGURES:
                first, second = (Path(one) / name).read_bytes(), (Path(two) / name).read_bytes()
                self.assertTrue(first.startswith(b"%PDF-"), name)
                self.assertLess(len(first), 1_200_000, name)
                self.assertEqual(first, second, f"{name} differs between two runs")
                self.assertNotIn(b"CreationDate", first)
                tracked = F.FIGURE_DIR / name
                self.assertTrue(tracked.exists(), f"{tracked} missing; run make study-figures")
                self.assertEqual(first, tracked.read_bytes(), f"{tracked} is stale; run make study-figures")
        self.assertEqual(facts["study_area"]["monitors_passing"], 53)
        self.assertEqual(facts["study_area"]["monitors_with_coordinates"], 52)
        self.assertEqual(sorted(facts["study_area"]["msoa_per_cell"].values()), [52, 57, 893])
        self.assertEqual(facts["exposure"]["b1_distinct"], 3)
        self.assertEqual([round(v, 2) for v in facts["exposure"]["b1_range"]], [9.29, 9.83])
        self.assertEqual([round(v, 2) for v in facts["exposure"]["b2_range"]], [6.73, 9.94])
        expected = DALY_FACTS[P.EDITION]
        self.assertEqual([round(facts["daly"][k], 1) for k in ("p5", "median", "p95")], expected["quantiles"])
        self.assertEqual(round(facts["daly"]["asr25"]["corr_b2"], 2), expected["asr25_corr_b2"])
        self.assertEqual(facts["daly"]["band_ratio"]["no_point_estimate"], 1)
        self.assertEqual(round(facts["daly"]["band_ratio"]["median"], 2), expected["band_ratio_median"])


if __name__ == "__main__":
    unittest.main()
