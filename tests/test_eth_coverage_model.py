from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

import laspy
import numpy as np
from unittest.mock import patch

from scripts.eth_change_dtm import Grid
from scripts.eth_coverage_model import (
    MAE_LIMIT_PP,
    GroundShare,
    EpochCounts,
    Evaluation,
    aggregate,
    at_cell,
    compare_epochs,
    dispersion_index,
    expand,
    falsification_verdict,
    g_variability,
    paired_bootstrap,
    predicted_coverage,
    ratio,
    read_epoch,
)


def poisson_epoch(rng: np.random.Generator, size: int, rate: float, g: float) -> EpochCounts:
    pulses = rng.poisson(rate, size=(size, size))
    ground_first = rng.binomial(pulses, g)
    return EpochCounts(pulses, ground_first, ground_first, np.zeros_like(pulses))


def evaluation(model: float, baseline: float) -> Evaluation:
    return Evaluation(model, baseline, 10, {})


class AggregationTests(unittest.TestCase):
    def test_aggregate_sums_and_expand_repeats(self) -> None:
        values = np.arange(16).reshape(4, 4)
        summed = aggregate(values, 2)
        np.testing.assert_array_equal(summed, [[10, 18], [42, 50]])
        np.testing.assert_array_equal(expand(summed, 2)[:2, :2], np.full((2, 2), 10))

    def test_ratio_is_undefined_for_zero_denominators(self) -> None:
        result = ratio(np.array([0, 3, 3]), np.array([0, 0, 2]))
        np.testing.assert_array_equal(result, [np.nan, np.nan, 1.5])

    def test_two_metre_grid_keeps_totals_and_any_ground(self) -> None:
        ground = np.zeros((200, 200), dtype=np.int64)
        ground[0, 1] = 3
        counts = EpochCounts(np.ones((200, 200), dtype=np.int64), ground, ground, ground)
        coarse = at_cell(counts, 2.0)
        self.assertEqual(coarse.pulses.shape, (100, 100))
        self.assertEqual(int(coarse.pulses.sum()), 40_000)
        self.assertEqual(int((coarse.ground_any > 0).sum()), 1)


class PoissonModelTests(unittest.TestCase):
    def test_ground_share_changes_model_only(self) -> None:
        pulses = np.ones((100, 100), dtype=np.int64)
        target_first = np.zeros_like(pulses)
        target_any = np.zeros_like(pulses)
        source_first = np.zeros_like(pulses)
        source_any = np.zeros_like(pulses)
        target_first[:, :25] = 1
        target_any[:, :75] = 1
        source_first[:, :30] = 1
        source_any[:, :80] = 1
        target = EpochCounts(pulses, target_first, target_any, np.zeros_like(pulses), target_any)
        source = EpochCounts(pulses, source_first, source_any, np.zeros_like(pulses), source_any)
        first = compare_epochs(target, source, 1.0, GroundShare.FIRST_RETURN)
        any_return = compare_epochs(target, source, 1.0, GroundShare.ANY_RETURN)
        np.testing.assert_array_equal(first.observed, any_return.observed)
        np.testing.assert_array_equal(first.baseline, any_return.baseline)
        self.assertFalse(np.array_equal(first.model, any_return.model))

    def test_known_value(self) -> None:
        self.assertAlmostEqual(float(predicted_coverage(np.array([2.0 * 0.5]))[0]), 1 - np.exp(-1.0))

    def test_window_rho_variant_matches_poisson_thinning(self) -> None:
        rng = np.random.default_rng(1)
        rate, g = 8.0, 0.15
        epoch = poisson_epoch(rng, 200, rate, g)
        comparison = compare_epochs(epoch, poisson_epoch(rng, 200, rate, g), 1.0)
        expected = 1 - np.exp(-rate * g)
        self.assertAlmostEqual(float(comparison.observed.mean()), expected, delta=0.01)
        self.assertAlmostEqual(float(comparison.model_window_rho.mean()), expected, delta=0.02)

    def test_g_comes_from_source_epoch_only(self) -> None:
        pulses = np.full((100, 100), 3, dtype=np.int64)
        no_ground = np.zeros_like(pulses)
        target = EpochCounts(pulses, no_ground, no_ground, no_ground)
        source = EpochCounts(pulses, pulses, pulses, no_ground)
        comparison = compare_epochs(target, source, 1.0)
        np.testing.assert_allclose(comparison.model, 1 - np.exp(-3.0))
        np.testing.assert_allclose(comparison.observed, 0.0)

    def test_baseline_reproduces_source_when_epochs_identical(self) -> None:
        epoch = poisson_epoch(np.random.default_rng(2), 200, 2.0, 0.3)
        comparison = compare_epochs(epoch, epoch, 1.0)
        np.testing.assert_allclose(comparison.baseline, comparison.observed)

    def test_baseline_scales_with_density_and_caps_at_one(self) -> None:
        ones = np.ones((100, 100), dtype=np.int64)
        covered = np.zeros_like(ones)
        covered[::2, :] = 1
        source = EpochCounts(ones, covered, covered, covered)
        target = EpochCounts(3 * ones, covered, covered, covered)
        comparison = compare_epochs(target, source, 1.0)
        np.testing.assert_allclose(comparison.baseline, 1.0)
        half_target = EpochCounts(ones, covered, covered, covered)
        denser_source = EpochCounts(2 * ones, covered, covered, covered)
        np.testing.assert_allclose(compare_epochs(half_target, denser_source, 1.0).baseline, 0.25)

    def test_blocks_below_half_valid_are_excluded(self) -> None:
        pulses = np.ones((100, 200), dtype=np.int64)
        pulses[:, 100:151] = 0
        epoch = EpochCounts(pulses, pulses, pulses, np.zeros_like(pulses))
        comparison = compare_epochs(epoch, epoch, 1.0)
        self.assertEqual(comparison.blocks_total, 2)
        self.assertEqual(comparison.observed.size, 1)

    def test_block_at_exactly_half_valid_is_included(self) -> None:
        pulses = np.ones((100, 100), dtype=np.int64)
        pulses[:, 50:] = 0
        epoch = EpochCounts(pulses, pulses, pulses, np.zeros_like(pulses))
        self.assertEqual(compare_epochs(epoch, epoch, 1.0).observed.size, 1)


class DiagnosticTests(unittest.TestCase):
    def test_poisson_pulses_have_dispersion_near_one(self) -> None:
        pulses = np.random.default_rng(3).poisson(4.0, size=(300, 300))
        result = dispersion_index(pulses, 1.0)
        self.assertAlmostEqual(result["global"], 1.0, delta=0.05)
        self.assertAlmostEqual(result["local_10m"], 1.0, delta=0.05)

    def test_clustered_pulses_are_overdispersed(self) -> None:
        pulses = np.random.default_rng(4).poisson(8.0, size=(300, 300))
        pulses[:, ::2] = 0
        self.assertGreater(dispersion_index(pulses, 1.0)["global"], 1.5)
        self.assertGreater(dispersion_index(pulses, 1.0)["local_10m"], 1.5)

    def test_constant_g_is_binomial_and_patchy_g_is_not(self) -> None:
        rng = np.random.default_rng(5)
        pulses = rng.poisson(10.0, size=(200, 200))
        constant = g_variability(pulses, rng.binomial(pulses, 0.3), 1.0)
        self.assertAlmostEqual(constant["chi2_per_dof_vs_binomial"], 1.0, delta=0.05)
        g_map = np.where(np.arange(200)[None, :] % 2 == 0, 0.05, 0.6) * np.ones((200, 1))
        patchy = g_variability(pulses, rng.binomial(pulses, g_map), 1.0)
        self.assertGreater(patchy["chi2_per_dof_vs_binomial"], 3.0)
        self.assertGreater(patchy["median_within_window_sd"], constant["median_within_window_sd"])


class BootstrapAndVerdictTests(unittest.TestCase):
    def test_identical_errors_give_zero_difference(self) -> None:
        errors = np.random.default_rng(6).uniform(0, 0.2, size=50)
        result = paired_bootstrap(errors, errors, np.random.default_rng(7))
        self.assertEqual(result.diff_ci95_pp, (0.0, 0.0))

    def test_ci_contains_point_estimate(self) -> None:
        rng = np.random.default_rng(8)
        model = rng.uniform(0, 0.1, size=80)
        result = paired_bootstrap(model, model + 0.05, rng)
        low, high = result.mae_model_ci95_pp
        self.assertLess(low, 100 * model.mean())
        self.assertGreater(high, 100 * model.mean())
        self.assertEqual(result.share_reps_model_better, 1.0)

    def test_passes_when_all_four_beat_baseline_under_limit(self) -> None:
        good = {"1m": evaluation(3.0, 5.0), "2m": evaluation(4.0, 6.0)}
        bad = {"1m": evaluation(30.0, 5.0), "2m": evaluation(40.0, 6.0)}
        verdict = falsification_verdict({"P1": good, "P2": good, "P3": bad, "P4": bad})
        self.assertFalse(verdict["rejected"])

    def test_any_single_failure_rejects(self) -> None:
        good = {"1m": evaluation(3.0, 5.0), "2m": evaluation(4.0, 6.0)}
        over_limit = {"1m": evaluation(3.0, 5.0), "2m": evaluation(MAE_LIMIT_PP + 0.001, 20.0)}
        tie = {"1m": evaluation(5.0, 5.0), "2m": evaluation(4.0, 6.0)}
        self.assertTrue(falsification_verdict({"P1": good, "P2": over_limit, "P3": good, "P4": good})["rejected"])
        self.assertTrue(falsification_verdict({"P1": tie, "P2": good, "P3": good, "P4": good})["rejected"])


class ReadEpochTests(unittest.TestCase):
    def test_counts_pulses_ground_and_canopy_from_las(self) -> None:
        header = laspy.LasHeader(point_format=3, version="1.2")
        header.scales = np.array([0.01, 0.01, 0.01])
        header.offsets = np.array([0.0, 0.0, 0.0])
        las = laspy.LasData(header)
        las.x = np.array([0.5, 0.5, 0.5, 1.5, 1.5, 15.5])
        las.y = np.array([9.5, 9.5, 9.5, 9.5, 9.5, 9.5])
        las.z = np.array([100.0, 100.0, 110.0, 100.0, 100.0, 100.0])
        las.return_number = np.array([1, 2, 1, 1, 1, 1])
        las.number_of_returns = np.array([2, 2, 1, 1, 1, 1])
        las.classification = np.array([1, 2, 1, 2, 3, 2])
        grid = Grid(0.0, 20.0, 1.0, 20, 20)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "synthetic.las"
            las.write(path)
            counts, check = read_epoch(path, grid)
        self.assertEqual(int(counts.pulses[10, 0]), 2)
        self.assertEqual(int(counts.ground_first[10, 0]), 0)
        self.assertEqual(int(counts.ground_any[10, 0]), 1)
        self.assertEqual(int(counts.canopy_first[10, 0]), 1)
        self.assertEqual(int(counts.pulses[10, 1]), 2)
        self.assertEqual(int(counts.ground_first[10, 1]), 1)
        self.assertEqual(int(counts.ground_first[10, 15]), 1)
        self.assertEqual(int(counts.pulses.sum()), 5)
        self.assertEqual(check.points, 6)
        self.assertEqual(check.first_returns, 5)
        self.assertEqual(check.last_returns, 5)
        self.assertEqual(check.invalid_return_fields, 0)


if __name__ == "__main__":
    unittest.main()

class CoverageV2Tests(unittest.TestCase):
    def test_hash_check_refuses_modified_preregistration(self) -> None:
        from scripts.eth_coverage_model import verify_v2_preregistration

        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "PREREGISTRATION_v2.md"
            path.write_text("modified")
            with self.assertRaisesRegex(ValueError, "hash mismatch"):
                verify_v2_preregistration(path)

    def test_pulse_grouping_counts_any_ground_once(self) -> None:
        from scripts.eth_coverage_model import GroundShare, read_epoch

        header = laspy.LasHeader(point_format=3, version="1.2")
        header.scales = np.array([0.01, 0.01, 0.01])
        header.offsets = np.array([0.0, 0.0, 0.0])
        las = laspy.LasData(header)
        las.x = np.array([0.5, 0.5, 1.5, 1.5])
        las.y = np.array([9.5, 9.5, 9.5, 9.5])
        las.z = np.array([100.0, 99.0, 100.0, 99.0])
        las.return_number = np.array([1, 2, 1, 2])
        las.number_of_returns = np.array([2, 2, 2, 2])
        las.classification = np.array([1, 2, 2, 2])
        las.point_source_id = np.array([10, 10, 10, 10])
        las.gps_time = np.array([1.0, 1.0, 1.0, 1.0])
        grid = Grid(0.0, 20.0, 1.0, 20, 20)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "synthetic.las"
            las.write(path)
            with patch("scripts.eth_coverage_model.CHUNK_POINTS", 2):
                counts, check = read_epoch(path, grid, GroundShare.ANY_RETURN)
        self.assertEqual(int(counts.pulses.sum()), 2)
        self.assertEqual(int(counts.ground_any.sum()), 3)
        self.assertEqual(int(counts.ground_pulses.sum()), 1)
        self.assertEqual(check.first_returns, 2)

    def test_v2_preserves_v1_point_arrays_and_tracks_pulse_ground_at_first_cell(self) -> None:
        from scripts.eth_coverage_model import GroundShare, read_epoch

        header = laspy.LasHeader(point_format=3, version="1.2")
        header.scales = np.array([0.01, 0.01, 0.01])
        header.offsets = np.array([0.0, 0.0, 0.0])
        las = laspy.LasData(header)
        las.x = np.array([0.5, 1.5])
        las.y = np.array([9.5, 9.5])
        las.z = np.array([100.0, 99.0])
        las.return_number = np.array([1, 2])
        las.number_of_returns = np.array([2, 2])
        las.classification = np.array([1, 2])
        las.point_source_id = np.array([10, 10])
        las.gps_time = np.array([1.0, 1.0])
        grid = Grid(0.0, 20.0, 1.0, 20, 20)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "synthetic.las"
            las.write(path)
            v1, _ = read_epoch(path, grid)
            with patch("scripts.eth_coverage_model.CHUNK_POINTS", 1):
                v2, _ = read_epoch(path, grid, GroundShare.ANY_RETURN)
        np.testing.assert_array_equal(v1.pulses, v2.pulses)
        np.testing.assert_array_equal(v1.ground_first, v2.ground_first)
        np.testing.assert_array_equal(v1.ground_any, v2.ground_any)
        np.testing.assert_array_equal(v1.canopy_first, v2.canopy_first)
        self.assertEqual(int(v2.ground_any[10, 1]), 1)
        self.assertEqual(int(v2.ground_pulses[10, 0]), 1)

    def test_pulse_key_includes_gps_time_and_point_source_id(self) -> None:
        from scripts.eth_coverage_model import GroundShare, read_epoch

        header = laspy.LasHeader(point_format=3, version="1.2")
        las = laspy.LasData(header)
        las.x = np.array([0.5, 0.5, 1.5])
        las.y = np.array([9.5, 9.5, 9.5])
        las.z = np.array([100.0, 100.0, 100.0])
        las.return_number = np.ones(3, dtype=np.uint8)
        las.number_of_returns = np.ones(3, dtype=np.uint8)
        las.classification = np.array([2, 2, 2], dtype=np.uint8)
        las.point_source_id = np.array([10, 11, 10], dtype=np.uint16)
        las.gps_time = np.array([1.0, 1.0, 2.0])
        grid = Grid(0.0, 20.0, 1.0, 20, 20)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "synthetic.las"
            las.write(path)
            counts, _ = read_epoch(path, grid, GroundShare.ANY_RETURN)
        self.assertEqual(int(counts.pulses.sum()), 3)
        self.assertEqual(int(counts.ground_any.sum()), 3)
