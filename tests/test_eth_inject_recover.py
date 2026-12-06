from __future__ import annotations

import unittest

import numpy as np

from scripts.eth_inject_recover import Rectangle, Road, block_bootstrap, generate_polygons, inject_points, recovery_fraction, thin_pulses
from scripts.eth_change_dtm import Grid


class InjectionRecoveryTests(unittest.TestCase):
    def test_generator_respects_spacing_and_edge_distance(self) -> None:
        roads = generate_polygons((0.0, 0.0, 400.0, 400.0), (3.0, 6.0), 4, max_polygons=8)
        self.assertTrue(all(10.0 <= road.polygon.bounds[0] and road.polygon.bounds[2] <= 390.0 and 10.0 <= road.polygon.bounds[1] and road.polygon.bounds[3] <= 390.0 for road in roads))
        self.assertTrue(all(a.polygon.distance(b.polygon) >= 50.0 for i, a in enumerate(roads) for b in roads[i + 1 :]))

    def test_injection_changes_only_ground_points_inside(self) -> None:
        polygon = Rectangle(2.0, 2.0, 4.0, 4.0, 0.0)
        road = Road(polygon, 0.2, 4.0, "0_0", "open", 0.0)
        x = np.array([1.0, 8.0, 1.0])
        y = np.array([1.0, 1.0, 1.0])
        z = np.array([5.0, 6.0, 7.0])
        classes = np.array([2, 2, 5])
        result = inject_points(x, y, z, classes, [road], Grid(0.0, 10.0, 1.0, 10, 10))
        np.testing.assert_allclose(result, [4.8, 6.0, 7.0])

    def test_thinning_keeps_pulses_together(self) -> None:
        gps = np.array([1, 1, 2, 2, 3, 3], dtype=float)
        source = np.array([5, 5, 5, 5, 5, 5])
        keep = thin_pulses(gps, source, 0.5, 9)
        for pulse in np.unique(gps):
            self.assertEqual(len(np.unique(keep[gps == pulse])), 1)

    def test_pulse_decision_is_stable_across_chunks(self) -> None:
        left = thin_pulses(np.array([1.25]), np.array([7]), 0.5, 9)
        right = thin_pulses(np.array([1.25]), np.array([7]), 0.5, 9)
        self.assertEqual(bool(left[0]), bool(right[0]))

    def test_assigned_width_matches_rectangle_width(self) -> None:
        roads = generate_polygons((0.0, 0.0, 400.0, 400.0), (3.0, 6.0), 4, max_polygons=8)
        self.assertTrue(all(road.width == road.polygon.width for road in roads))

    def test_recovery_rule_detects_at_half(self) -> None:
        mask = np.ones((2, 2), dtype=bool)
        valid = np.ones((2, 2), dtype=bool)
        self.assertTrue(recovery_fraction(np.array([[2, 2], [1, 1]]), valid, mask)[0])
        self.assertFalse(recovery_fraction(np.array([[2, 1], [1, 1]]), valid, mask)[0])

    def test_block_bootstrap_is_reproducible_and_contains_estimate(self) -> None:
        rows = [{"block_id": str(i // 2), "detected": float(i % 2)} for i in range(20)]
        first = block_bootstrap(rows, 42, 500)
        second = block_bootstrap(rows, 42, 500)
        self.assertEqual(first, second)
        self.assertLessEqual(first[1], first[0])
        self.assertGreaterEqual(first[2], first[0])


if __name__ == "__main__":
    unittest.main()
