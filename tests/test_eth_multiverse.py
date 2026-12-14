from __future__ import annotations

import tempfile
import unittest
from dataclasses import asdict, replace
from pathlib import Path

import laspy
import numpy as np

from scripts.eth_change_dtm import Grid, GroundRaster, nmad, robust_plane, stable_mask
from scripts.eth_multiverse import (
    GroundPair,
    Outcome,
    Run,
    Spec,
    evaluate,
    design_matrix,
    full_grid,
    custom_sites,
    full_summary,
    influences,
    load_ground,
    one_at_a_time,
    site_summary,
    sites,
)

BASELINE = Spec(1.0, 5.0, 2, 95, 20.0)


def flat_pair(change: np.ndarray) -> GroundPair:
    rows, cols = change.shape
    noise = np.random.default_rng(0).normal(0.0, 0.03, size=(2, rows, cols))
    early = GroundRaster(100.0 + noise[0], np.full((rows, cols), 4))
    late = GroundRaster(100.25 + noise[1] + change, np.full((rows, cols), 4))
    return GroundPair(Grid(0.0, float(rows), 1.0, cols, rows), early, late)


def outcome(flagged_pct: float) -> Outcome:
    return Outcome(flagged_pct, flagged_pct, 0.0, 0.0, 0.0, 1, 1)


class OneAtATimeTests(unittest.TestCase):
    def test_custom_site_uses_the_default_baseline_with_its_cell(self) -> None:
        (custom,) = custom_sites([["tile3", "a.laz", "b.laz", "1"]])
        defaults = {site.name: site for site in sites(Path("raw"))}
        self.assertEqual(custom.baseline, defaults["veluwe"].baseline)
        self.assertEqual((custom.name, custom.early, custom.late), ("tile3", Path("a.laz"), Path("b.laz")))

    def test_baseline_once_and_each_variant_changes_one_decision(self) -> None:
        runs = one_at_a_time(BASELINE)
        self.assertEqual(len(runs), 10)
        self.assertEqual([varied for varied, _ in runs].count("baseline"), 1)
        baseline_values = asdict(BASELINE)
        for varied, spec in runs[1:]:
            changed = [key for key, value in asdict(spec).items() if value != baseline_values[key]]
            self.assertEqual(changed, [varied])

    def test_baseline_cell_is_not_repeated(self) -> None:
        cells = [spec.cell_m for varied, spec in one_at_a_time(replace(BASELINE, cell_m=2.0)) if varied == "cell_m"]
        self.assertEqual(cells, [1.0, 5.0])


class FullGridTests(unittest.TestCase):
    def test_grid_has_162_unique_specifications(self) -> None:
        specs = full_grid()
        self.assertEqual(len(specs), 162)
        self.assertEqual(len(set(specs)), 162)

    def test_main_effect_means_follow_additive_structure(self) -> None:
        specs = full_grid()
        runs = [
            Run("s", "full", spec, outcome(spec.cell_m + 2.0 * spec.max_slope_deg))
            for spec in specs
        ]
        summary = full_summary(runs, BASELINE)
        self.assertEqual(summary.main_effects["cell_m"], {"1": 13.0, "2": 14.0, "5": 17.0})
        self.assertEqual(summary.main_effects["max_slope_deg"], {"3": 8.666666666666666, "5": 12.666666666666666, "10": 22.666666666666668})

    def test_pairwise_model_fits_pure_pairwise_interaction(self) -> None:
        specs = full_grid()
        runs = [
            Run("s", "full", spec, outcome(spec.cell_m * spec.max_slope_deg))
            for spec in specs
        ]
        outcomes = np.array([run.outcome.flagged_pct for run in runs])
        self.assertLess(design_matrix(runs, False).shape[1], design_matrix(runs, True).shape[1])
        self.assertLess(full_summary(runs, BASELINE).r_squared_main, 1.0)
        self.assertAlmostEqual(full_summary(runs, BASELINE).r_squared_pairwise, 1.0)


class StableMaskTests(unittest.TestCase):
    def test_thresholds_follow_parameters(self) -> None:
        early = GroundRaster(np.tile(np.array([0.0, 0.12, 0.24, 0.36]), (4, 1)), np.full((4, 4), 2))
        late = GroundRaster(early.mean_z.copy(), np.array([[1, 2, 4, 4]] * 4))
        self.assertEqual(int(stable_mask(early, late, 1.0).sum()), 0)
        self.assertEqual(int(stable_mask(early, late, 1.0, max_slope_deg=10.0).sum()), 12)
        self.assertEqual(int(stable_mask(early, late, 1.0, max_slope_deg=10.0, min_ground_points=1).sum()), 16)
        self.assertEqual(int(stable_mask(early, late, 1.0, max_slope_deg=10.0, min_ground_points=4).sum()), 0)


class EvaluateTests(unittest.TestCase):
    def test_offset_removed_and_inserted_block_recovered(self) -> None:
        change = np.zeros((40, 40))
        change[10:20, 10:20] = 0.5
        result = evaluate(flat_pair(change), BASELINE)
        self.assertAlmostEqual(result.offset_m, 0.25, delta=0.01)
        self.assertAlmostEqual(result.raising_pct, 100.0 * 100 / 1600, delta=0.2)
        self.assertEqual(result.lowering_pct, 0.0)
        self.assertEqual(result.valid_cells, 1600)

    def test_patch_filter_removes_small_patch(self) -> None:
        change = np.zeros((40, 40))
        change[2:5, 2:5] = -0.5
        pair = flat_pair(change)
        self.assertGreater(evaluate(pair, replace(BASELINE, patch_area_m2=0.0)).lowering_pct, 0.5)
        self.assertEqual(evaluate(pair, replace(BASELINE, patch_area_m2=20.0)).lowering_pct, 0.0)

    def test_lower_confidence_flags_more_noise(self) -> None:
        pair = flat_pair(np.zeros((60, 60)))
        loose = evaluate(pair, replace(BASELINE, lod_confidence_pct=68, patch_area_m2=0.0))
        strict = evaluate(pair, replace(BASELINE, patch_area_m2=0.0))
        self.assertGreater(loose.flagged_pct, strict.flagged_pct)

    def test_cell_mismatch_is_rejected(self) -> None:
        with self.assertRaises(ValueError):
            evaluate(flat_pair(np.zeros((5, 5))), replace(BASELINE, cell_m=2.0))

    def test_empty_stable_mask_is_rejected(self) -> None:
        change = np.zeros((5, 5))
        pair = GroundPair(
            Grid(0.0, 5.0, 1.0, 5, 5),
            GroundRaster(np.zeros((5, 5)), np.zeros((5, 5), dtype=np.int64)),
            GroundRaster(np.ones((5, 5)), np.zeros((5, 5), dtype=np.int64)),
        )
        with self.assertRaisesRegex(ValueError, "Stable mask contains no cells"):
            evaluate(pair, BASELINE)


class InfluenceTests(unittest.TestCase):
    def test_ranges_include_baseline_and_are_ranked(self) -> None:
        runs = [Run("s", "baseline", BASELINE, outcome(2.0))]
        runs += [Run("s", varied, spec, outcome(2.0)) for varied, spec in one_at_a_time(BASELINE)[1:]]
        runs = [
            replace(run, outcome=outcome(9.0)) if run.varied == "patch_area_m2" and run.spec.patch_area_m2 == 0.0 else run
            for run in runs
        ]
        runs = [replace(run, outcome=outcome(1.0)) if run.varied == "cell_m" and run.spec.cell_m == 5.0 else run for run in runs]
        ranked = influences(runs)
        self.assertEqual([item.decision for item in ranked[:2]], ["patch_area_m2", "cell_m"])
        self.assertEqual(ranked[0].range_pp, 7.0)
        self.assertEqual(ranked[1].range_pp, 1.0)
        self.assertEqual(ranked[0].flagged_pct_by_value, {"0": 9.0, "20": 2.0, "50": 2.0})
        self.assertEqual([item.rank for item in ranked], [1, 2, 3, 4, 5])


    def test_site_summary_reports_the_baseline_run_wherever_it_is_listed(self) -> None:
        runs = [
            Run("s", varied, spec, outcome(2.0 if varied == "baseline" else 9.0))
            for varied, spec in reversed(one_at_a_time(BASELINE))
        ]
        summary = site_summary(runs)
        self.assertEqual(summary.baseline, BASELINE)
        self.assertEqual(summary.baseline_flagged_pct, 2.0)


class LoadGroundTests(unittest.TestCase):
    def write_las(self, path: Path, z_shift: float) -> None:
        header = laspy.LasHeader(point_format=3, version="1.2")
        header.scales = np.array([0.01, 0.01, 0.01])
        header.offsets = np.zeros(3)
        las = laspy.LasData(header)
        xs, ys = np.meshgrid(np.arange(0.25, 4.0, 0.5), np.arange(0.25, 4.0, 0.5))
        las.x = xs.ravel()
        las.y = ys.ravel()
        las.z = np.full(xs.size, 10.0 + z_shift)
        las.classification = np.full(xs.size, 2, dtype=np.uint8)
        las.write(path)

    def write_mixed_las(self, path: Path) -> None:
        header = laspy.LasHeader(point_format=3, version="1.2")
        header.scales = np.array([0.01, 0.01, 0.01])
        header.offsets = np.zeros(3)
        las = laspy.LasData(header)
        las.x = np.array([0.25, 0.25, 0.75, 0.75])
        las.y = np.array([0.25, 0.25, 0.75, 0.75])
        las.z = np.array([10.0, 30.0, 10.0, 30.0])
        las.classification = np.array([2, 5, 2, 5], dtype=np.uint8)
        las.write(path)

    def test_rasters_are_cached_and_reloaded_without_las(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            early, late, cache = root / "early.las", root / "late.las", root / "cache" / "site_2m.npz"
            self.write_las(early, 0.0)
            self.write_las(late, 0.3)
            first = load_ground(early, late, 2.0, cache)
            second = load_ground(early, late, 2.0, cache)
        self.assertEqual(first.grid, second.grid)
        self.assertEqual(second.early.count.shape, (2, 2))
        np.testing.assert_array_equal(first.early.count, second.early.count)
        np.testing.assert_allclose(second.late.mean_z - second.early.mean_z, 0.3)

    def test_cache_recomputes_for_cell_size_and_changed_input(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            early, late, cache = root / "early.las", root / "late.las", root / "cache.npz"
            self.write_las(early, 0.0)
            self.write_las(late, 0.3)
            first = load_ground(early, late, 1.0, cache)
            wrong_cell = load_ground(early, late, 2.0, cache)
            self.assertEqual(wrong_cell.grid.cell, 2.0)
            self.assertNotEqual(first.grid.cell, wrong_cell.grid.cell)
            self.write_las(late, 1.3)
            changed = load_ground(early, late, 2.0, cache)
        np.testing.assert_allclose(changed.late.mean_z - changed.early.mean_z, 1.3)

    def test_ground_raster_uses_only_class_two_points(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "mixed.las"
            self.write_mixed_las(path)
            grid = Grid(0.0, 1.0, 1.0, 1, 1)
            raster = load_ground(path, path, 1.0, Path(directory) / "cache.npz").early
        self.assertEqual(float(raster.mean_z[0, 0]), 10.0)
        self.assertEqual(int(raster.count[0, 0]), 2)


class RobustStatisticsTests(unittest.TestCase):
    def test_nmad_uses_normal_consistency_multiplier(self) -> None:
        values = np.array([0.0, 0.0, 1.0, 2.0, 4.0])
        mad = np.median(np.abs(values - np.median(values)))
        self.assertEqual(nmad(values), 1.4826 * mad)

    def test_robust_plane_rejects_large_outliers(self) -> None:
        rows, cols = np.mgrid[0:10, 0:10]
        grid = Grid(0.0, 10.0, 1.0, 10, 10)
        x = grid.x0 + (cols.ravel() + 0.5) * grid.cell
        y = grid.y1 - (rows.ravel() + 0.5) * grid.cell
        values = 2.0 + 0.001 * (x - x.mean()) - 0.002 * (y - y.mean())
        values[[0, 17, 83]] += np.array([100.0, -120.0, 90.0])
        plane = robust_plane(rows.ravel(), cols.ravel(), values, grid)
        self.assertAlmostEqual(plane["offset_m"], 2.0, delta=0.01)
        self.assertAlmostEqual(plane["tilt_x_mm_per_km"], 1000.0, delta=10.0)
        self.assertAlmostEqual(plane["tilt_y_mm_per_km"], -2000.0, delta=10.0)
        self.assertEqual(plane["inliers"], 97)


if __name__ == "__main__":
    unittest.main()
