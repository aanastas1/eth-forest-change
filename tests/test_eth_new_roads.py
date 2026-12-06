from __future__ import annotations

import unittest

import numpy as np
from scripts import eth_change_dtm as dtm
from scripts.eth_inject_recover import Rectangle, _polygon_mask
from scripts.eth_new_roads import Candidate, TruthPolygon, evaluate, extract_candidates, polygon_cells


class NewRoadDetectionTests(unittest.TestCase):
    def test_straight_strip_passes_and_blob_fails(self) -> None:
        lowering = np.zeros((80, 80), dtype=bool)
        lowering[10:13, 10:60] = True
        lowering[30:40, 30:40] = True
        candidates = extract_candidates(lowering, np.full(lowering.shape, -0.2), 1.0)
        self.assertEqual(len(candidates), 1)
        self.assertGreaterEqual(candidates[0].length_m, 20.0)
        self.assertGreaterEqual(candidates[0].elongation, 4.0)
        self.assertLessEqual(candidates[0].width_m, 8.0)

    def test_collinear_fragments_merge_and_perpendicular_ones_do_not(self) -> None:
        collinear = np.zeros((30, 80), dtype=bool)
        collinear[10:13, 5:25] = True
        collinear[10:13, 29:49] = True
        merged = extract_candidates(collinear, np.full(collinear.shape, -0.3), 1.0)
        self.assertEqual(len(merged), 1)
        perpendicular = np.zeros((60, 60), dtype=bool)
        perpendicular[10:13, 5:25] = True
        perpendicular[20:40, 15:18] = True
        separate = extract_candidates(perpendicular, np.full(perpendicular.shape, -0.3), 1.0)
        self.assertEqual(len(separate), 2)

    def test_evaluation_has_known_recall_precision_and_false_positive_rate(self) -> None:
        candidate_a = Candidate(1, 4.0, 20.0, 0.2, 100.0, -0.2, 0.0, ((1, 1), (1, 2), (2, 1), (2, 2)))
        candidate_b = Candidate(2, 4.0, 20.0, 0.2, 100.0, -0.1, 0.0, ((8, 8), (8, 9), (9, 8), (9, 9)))
        truth = TruthPolygon("truth", 0.2, 3.0, "full", "forest", "0:0_0", np.asarray([[1, 1], [1, 2], [2, 1], [2, 2]]))
        negative = TruthPolygon("negative", 0.0, 3.0, "full", "forest", "0:0_0", np.asarray([[8, 8], [8, 9], [9, 8], [9, 9]]))
        metrics, recovered, true_candidates = evaluate([candidate_a, candidate_b], [truth, negative], (100, 100), 1.0)
        self.assertEqual(recovered, [True, False])
        self.assertEqual(true_candidates, [True, False])
        self.assertEqual(metrics.recall, 1.0)
        self.assertEqual(metrics.precision, 0.5)
        self.assertEqual(metrics.false_positives_per_km2, 100.0)

    def test_project_rectangle_mask_maps_to_candidate_cells_and_full_recall(self) -> None:
        grid = dtm.Grid(500.0, 1000.0, 1.0, 100, 100)
        polygon = Rectangle(550.0, 950.0, 50.0, 3.0, 0.0)
        project_mask = _polygon_mask(polygon, grid)
        coordinates = [[list(point) for point in (*polygon.corners, polygon.corners[0])]]
        truth_cells = polygon_cells(coordinates, grid.transform(), (grid.rows, grid.cols))
        np.testing.assert_array_equal(np.argwhere(project_mask), truth_cells)
        candidates = extract_candidates(project_mask, np.full(project_mask.shape, -0.2), grid.cell)
        truth = TruthPolygon("synthetic-layout:0", 0.2, 3.0, "full", "forest", "0:0_0", truth_cells)
        metrics, recovered, _ = evaluate(candidates, [truth], project_mask.shape, grid.cell)
        self.assertEqual(recovered, [True])
        self.assertEqual(metrics.recall, 1.0)


if __name__ == "__main__":
    unittest.main()
