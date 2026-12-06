import math
import tempfile
import unittest
from pathlib import Path

import laspy
import numpy as np

from scripts.eth_field_segments import OsmWay, PointSet, Segment, canopy, profile, read_bounds, read_epoch, split_way


class FieldSegmentTests(unittest.TestCase):
    def setUp(self) -> None:
        self.segment = Segment("w_001", "w", {}, 0, 0, 50, 0, 50, 52.0, 21.0, False)

    def trench_points(self, slope: bool = False) -> PointSet:
        xs = np.linspace(0.5, 49.5, 50)
        ys = np.arange(-8, 8.01, 0.25)
        x, y = np.meshgrid(xs, ys)
        z = np.zeros_like(x)
        z[np.abs(y) <= 1.5] = -0.30
        if slope:
            z += x * 0.02 + y * 0.05
        return PointSet(x.ravel(), y.ravel(), z.ravel(), np.full(x.size, 2, dtype=np.uint8), np.ones(x.size, dtype=np.uint8))

    def test_flat_trench_profile(self) -> None:
        result = profile(self.trench_points(), self.segment)
        self.assertAlmostEqual(result.depth_m, 0.30, delta=0.03)
        self.assertAlmostEqual(result.width_m, 3.0, delta=0.5)

    def test_sloping_trench_profile(self) -> None:
        result = profile(self.trench_points(True), self.segment)
        self.assertAlmostEqual(result.depth_m, 0.30, delta=0.05)

    def test_too_few_points(self) -> None:
        points = PointSet(np.array([1.0]), np.array([0.0]), np.array([0.0]), np.array([2]), np.array([1]))
        result = profile(points, self.segment)
        self.assertTrue(math.isnan(result.depth_m))
        self.assertEqual(result.reason, "too_few_points")

    def test_canopy(self) -> None:
        x = np.arange(10.0)
        points = PointSet(np.concatenate((x, x)), np.zeros(20), np.array([0.0] * 10 + [10.0] * 5 + [0.0] * 5), np.array([2] * 10 + [1] * 10), np.array([2] * 10 + [1] * 10, dtype=np.uint8))
        cover, category = canopy(points, self.segment)
        self.assertEqual(cover, 0.5)
        self.assertEqual(category, "partial")

    def test_split_drops_short_tail(self) -> None:
        coordinates = ((21.0, 52.0), (21.0018, 52.0))
        way = OsmWay("1", {"highway": "path"}, coordinates)
        pieces = split_way(way, [], 50)
        self.assertEqual(len(pieces), 2)

    def test_google_maps_format(self) -> None:
        from scripts.eth_field_segments import properties, Profile

        blank = Profile(math.nan, math.nan, math.nan, "not_ok", "", np.array([]), np.array([]), math.nan, np.array([]), np.array([]), np.array([]))
        values = properties(self.segment, blank, blank, math.nan, "unknown", math.nan, "")
        self.assertEqual(values["google_maps"], "https://www.google.com/maps/search/?api=1&query=52.0,21.0")

    def test_epoch_reads_two_laz_files_once_into_corridor_index(self) -> None:
        segments = [
            Segment("a", "a", {}, 0, 0, 20, 0, 20, 0, 0, False),
            Segment("b", "b", {}, 0, 30, 20, 30, 20, 0, 0, False),
        ]
        coordinates = [
            (5.0, 0.0), (5.0, 30.0), (5.0, 100.0),
            (15.0, 0.0), (15.0, 30.0), (100.0, 100.0),
        ]
        with tempfile.TemporaryDirectory() as temporary:
            paths = [Path(temporary) / "one.laz", Path(temporary) / "two.laz"]
            for path, part in zip(paths, (coordinates[:3], coordinates[3:])):
                header = laspy.LasHeader(point_format=3, version="1.2")
                header.scales = np.array([0.01, 0.01, 0.01])
                points = laspy.LasData(header)
                points.x = np.array([point[0] for point in part])
                points.y = np.array([point[1] for point in part])
                points.z = np.zeros(len(part))
                points.classification = np.full(len(part), 2, dtype=np.uint8)
                points.return_number = np.ones(len(part), dtype=np.uint8)
                points.write(path)
            bounds = read_bounds(paths)
            index = read_epoch(paths, bounds, segments, 0.0, "late")
            self.assertEqual(index.points.x.size, 4)
            for segment, expected in zip(segments, ([5.0, 15.0], [5.0, 15.0])):
                selected = index.corridor(segment)
                np.testing.assert_array_equal(np.sort(selected.x), expected)


if __name__ == "__main__":
    unittest.main()
