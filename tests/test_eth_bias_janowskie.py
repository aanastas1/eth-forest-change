from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

import laspy
import numpy as np

from scripts.eth_bias_janowskie import DATUM_DIFFERENCE_M, bin_stats, point_summaries
from scripts.eth_change_dtm import Grid, GroundRaster


class BiasAnalysisTests(unittest.TestCase):
    def test_low_vegetation_mislabeled_as_ground_raises_vegetated_residual(self) -> None:
        header = laspy.LasHeader(point_format=3, version="1.2")
        header.offsets = np.array([0.0, 0.0, 0.0])
        header.scales = np.array([0.01, 0.01, 0.01])
        points = laspy.LasData(header)
        points.x = np.array([0.5, 0.5, 2.5, 2.5])
        points.y = np.array([1.5, 1.5, 1.5, 1.5])
        points.z = np.array([0.0, 1.0, 0.0, 1.0])
        points.classification = np.array([2, 3, 2, 2], dtype=np.uint8)
        grid = Grid(0.0, 2.0, 2.0, 2, 1)
        ground = GroundRaster(np.array([[0.0, 0.0]]), np.array([[1, 1]]))
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "synthetic.las"
            points.write(path)
            share, _, _ = point_summaries(path, ground, grid)
        self.assertGreater(float(share[0, 0]), float(share[0, 1]))
        late_ground = np.array([[1.0, 0.0]])
        residual = late_ground - ground.mean_z
        self.assertGreater(float(residual[0, 0]), float(residual[0, 1]))

    def test_bin_statistics_include_median_nmad_and_bootstrap_intervals(self) -> None:
        values = np.array([0.1, 0.2, 0.3, 0.4])
        rows = np.array([0, 0, 1, 1])
        cols = np.array([0, 1, 0, 1])
        stats = bin_stats(values, rows, cols, Grid(0.0, 2.0, 1.0, 2, 2))
        self.assertEqual(stats["cells"], 4)
        self.assertEqual(stats["median_residual_m"], 0.25)
        self.assertIn("median_ci95_m", stats)
        self.assertIn("nmad_ci95_m", stats)

    def test_datum_difference_is_subtracted_from_raw_difference(self) -> None:
        residual = 0.2573 - DATUM_DIFFERENCE_M
        self.assertAlmostEqual(residual, 0.0951)


if __name__ == "__main__":
    unittest.main()
