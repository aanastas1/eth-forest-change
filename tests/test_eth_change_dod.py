from __future__ import annotations

import unittest
from pathlib import Path

import numpy as np

from scripts.eth_change_dod import (
    Inputs,
    RasterGrid,
    area_summary,
    compute_dod,
    filter_patches,
    summarize,
)


class ChangeDetectionTests(unittest.TestCase):
    def inputs(
        self,
        diff_raw: np.ndarray,
        count_early: np.ndarray,
        count_late: np.ndarray,
        dtm_late: np.ndarray,
        stable: np.ndarray | None = None,
        median: float = 0.0,
        nmad: float = 0.1,
        cell_m: float = 1.0,
    ) -> Inputs:
        stable_mask = np.ones(diff_raw.shape, dtype=bool) if stable is None else stable
        grid = RasterGrid(
            transform=None,
            crs=None,
            shape=diff_raw.shape,
            cell_m=cell_m,
        )
        return Inputs(
            dtm_late,
            count_early,
            count_late,
            diff_raw,
            stable_mask,
            grid,
            median,
            nmad,
        )

    def test_offset_is_subtracted(self) -> None:
        values = np.full((3, 3), 0.4)
        inputs = self.inputs(values, np.full((3, 3), 2), np.full((3, 3), 2), np.zeros((3, 3)), median=0.25)
        dod, _, _, _ = compute_dod(inputs)
        np.testing.assert_allclose(dod, 0.15)

    def test_lod_grows_when_counts_shrink(self) -> None:
        diff = np.zeros((3, 3))
        dtm = np.zeros((3, 3))
        stable = np.ones((3, 3), dtype=bool)
        high_early = np.full((3, 3), 10)
        high_late = np.full((3, 3), 10)
        low_early = high_early.copy()
        low_early[1, 1] = 1
        high = self.inputs(diff, high_early, high_late, dtm, stable)
        low = self.inputs(diff, low_early, high_late, dtm, stable)
        high_lod = compute_dod(high)[1]
        low_lod = compute_dod(low)[1]
        self.assertGreater(float(low_lod[1, 1]), float(high_lod[1, 1]))

    def test_lod_grows_with_slope(self) -> None:
        diff = np.zeros((3, 3))
        counts = np.full((3, 3), 2)
        flat = np.zeros((3, 3))
        sloped = np.tile(np.array([0.0, 1.0, 2.0]), (3, 1))
        flat_lod = compute_dod(self.inputs(diff, counts, counts, flat))[1]
        slope_lod = compute_dod(self.inputs(diff, counts, counts, sloped))[1]
        self.assertGreater(float(slope_lod[1, 1]), float(flat_lod[1, 1]))

    def test_classification_threshold_nan_and_zero_count(self) -> None:
        diff = np.array([[-0.2, 0.0, 0.2], [np.nan, 0.2, 0.0], [0.0, 0.0, 0.0]])
        early = np.full((3, 3), 2)
        late = np.full((3, 3), 2)
        late[1, 1] = 0
        stable = np.ones((3, 3), dtype=bool)
        stable[1, 1] = False
        inputs = self.inputs(diff, early, late, np.zeros((3, 3)), stable, nmad=0.01)
        _, _, classes, _ = compute_dod(inputs)
        self.assertEqual(int(classes[0, 0]), 2)
        self.assertEqual(int(classes[0, 1]), 1)
        self.assertEqual(int(classes[0, 2]), 3)
        self.assertEqual(int(classes[1, 0]), 0)
        self.assertEqual(int(classes[1, 1]), 0)

    def test_patch_filter_removes_small_and_keeps_big(self) -> None:
        classes = np.ones((10, 10), dtype=np.uint8)
        classes[0, 0] = 2
        classes[2:7, 2:7] = 3
        filtered, patches = filter_patches(classes, 1.0)
        self.assertEqual(int(filtered[0, 0]), 1)
        self.assertEqual(int(filtered[3, 3]), 3)
        self.assertEqual(patches["lowering"]["after"], 0)
        self.assertEqual(patches["raising"]["after"], 1)

    def test_patch_filter_keeps_exact_minimum_area(self) -> None:
        classes = np.ones((5, 20), dtype=np.uint8)
        classes[0, :20] = 2
        classes[3, :19] = 3
        filtered, _ = filter_patches(classes, 1.0)
        self.assertTrue(np.all(filtered[0, :20] == 2))
        self.assertTrue(np.all(filtered[3, :19] == 1))

    def test_area_summary_excludes_invalid_nonzero_class(self) -> None:
        classes = np.array([[2, 2, 1, 0]], dtype=np.uint8)
        valid = np.array([[True, False, True, False]])
        summary = area_summary(classes, valid, 1.0)
        self.assertEqual(summary["lowering"]["area_m2"], 1.0)
        self.assertEqual(summary["lowering"]["valid_area_pct"], 50.0)
        self.assertLessEqual(float(summary["lowering"]["valid_area_pct"]), 100.0)

    def test_explicit_lod_multipliers_scale_combined_sigma(self) -> None:
        diff = np.zeros((3, 3))
        counts = np.full((3, 3), 2)
        dtm = np.tile(np.array([0.0, 0.1, 0.2]), (3, 1))
        inputs = self.inputs(diff, counts, counts, dtm, nmad=0.1)
        lod_one = compute_dod(inputs, lod_multiplier=1.0)[1]
        lod_196 = compute_dod(inputs, lod_multiplier=1.96)[1]
        sigma_counts = 0.1
        sigma_slope = 0.1 * np.tan(np.arctan(0.1))
        expected = np.sqrt(sigma_counts**2 + sigma_slope**2)
        self.assertAlmostEqual(float(lod_one[1, 1]), expected, places=14)
        self.assertAlmostEqual(float(lod_196[1, 1]), 1.96 * expected, places=14)
        between = (lod_one[1, 1] + lod_196[1, 1]) / 2.0
        changed = self.inputs(np.full((3, 3), between), counts, counts, dtm, nmad=0.1)
        self.assertEqual(int(compute_dod(changed, lod_multiplier=1.0)[2][1, 1]), 3)
        self.assertEqual(int(compute_dod(changed, lod_multiplier=1.96)[2][1, 1]), 1)

    def test_offset_corrected_naive_percentage_removes_offset_only_flags(self) -> None:
        raw = np.full((2, 2), 0.3)
        inputs = self.inputs(raw, np.ones((2, 2)), np.ones((2, 2)), np.zeros((2, 2)), median=0.3)
        classes = np.ones((2, 2), dtype=np.uint8)
        summary = summarize(
            Path("synthetic"),
            inputs,
            np.zeros((2, 2)),
            np.ones((2, 2)),
            classes,
            np.array([[3, 1], [1, 1]], dtype=np.uint8),
            np.ones((2, 2), dtype=bool),
            {"lowering": {"before": 0, "after": 0}, "raising": {"before": 1, "after": 1}},
        )
        self.assertEqual(summary["naive_pct"], 100.0)
        self.assertEqual(summary["naive_offset_corrected_pct"], 0.0)
        self.assertEqual(summary["inflation_factor_offset_corrected"], 0.0)

    def test_inflation_factor_and_zero_case(self) -> None:
        classes = np.ones((2, 2), dtype=np.uint8)
        valid = np.ones((2, 2), dtype=bool)
        inputs = self.inputs(np.full((2, 2), 0.2), np.ones((2, 2)), np.ones((2, 2)), np.zeros((2, 2)))
        flagged = classes.copy()
        flagged[0, 0] = 3
        summary = summarize(
            Path("synthetic"),
            inputs,
            np.zeros((2, 2)),
            np.ones((2, 2)),
            classes,
            flagged,
            valid,
            {"lowering": {"before": 0, "after": 0}, "raising": {"before": 1, "after": 0}},
        )
        self.assertEqual(summary["inflation_factor"], 4.0)
        no_flags = summarize(
            Path("synthetic"),
            inputs,
            np.zeros((2, 2)),
            np.ones((2, 2)),
            classes,
            classes,
            valid,
            {"lowering": {"before": 0, "after": 0}, "raising": {"before": 0, "after": 0}},
        )
        self.assertIsNone(no_flags["inflation_factor"])


if __name__ == "__main__":
    unittest.main()
