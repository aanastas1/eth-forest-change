from __future__ import annotations

import unittest

import numpy as np

from scripts import eth_m3c2


class M3C2Tests(unittest.TestCase):
    def test_flat_plane_with_vertical_shift_is_detected(self) -> None:
        axis = np.arange(-8.0, 8.0, 0.5)
        xx, yy = np.meshgrid(axis, axis)
        early = np.column_stack((xx.ravel(), yy.ravel(), np.zeros(xx.size)))
        late = early.copy()
        late[:, 2] += 0.10
        core_indices = eth_m3c2.thin_core_points(early)
        projection = eth_m3c2.compare_clouds(early, late, core_indices, 4.0, 2.0)
        valid = (projection.early_count >= 4) & (projection.late_count >= 4)
        distance = projection.distance[valid]
        lod = eth_m3c2.lod95(projection.early_std[valid], projection.early_count[valid], projection.late_std[valid], projection.late_count[valid], 0.005)
        self.assertTrue(np.all(np.abs(distance - 0.10) <= 0.005))
        self.assertTrue(np.all(np.abs(distance) > lod))

    def test_normals_match_analytic_tilted_plane(self) -> None:
        axis = np.arange(-5.0, 5.0, 0.25)
        xx, yy = np.meshgrid(axis, axis)
        points = np.column_stack((xx.ravel(), yy.ravel(), 0.2 * xx.ravel() - 0.1 * yy.ravel()))
        core = points[[points.shape[0] // 2]]
        normals, counts = eth_m3c2.estimate_normals(points, core, 2.0)
        expected = np.array([-0.2, 0.1, 1.0])
        expected /= np.linalg.norm(expected)
        self.assertGreaterEqual(counts[0], eth_m3c2.MIN_NORMAL_NEIGHBOURS)
        np.testing.assert_allclose(normals[0], expected, atol=1e-10)

    def test_lod_formula_matches_known_values(self) -> None:
        result = eth_m3c2.lod95(np.array([0.2]), np.array([4]), np.array([0.1]), np.array([9]), 0.03)
        self.assertAlmostEqual(float(result[0]), 1.96 * np.sqrt(0.2**2 / 4 + 0.1**2 / 9) + 0.03)

    def test_core_thinning_keeps_nearest_point_per_cell(self) -> None:
        points = np.array([[0.1, 0.2, 0], [1.4, 0.5, 0], [2.4, 0.4, 0], [3.8, 0.7, 0]])
        selected = eth_m3c2.thin_core_points(points)
        chosen = points[selected]
        self.assertEqual(selected.size, 2)
        np.testing.assert_array_equal(chosen, points[[1, 2]])


if __name__ == "__main__":
    unittest.main()
