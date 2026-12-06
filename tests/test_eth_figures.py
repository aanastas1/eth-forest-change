from __future__ import annotations

import csv
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
from scripts.eth_figures import NumberSource
import rasterio
from rasterio.transform import from_origin

from scripts.eth_figures import draw_coverage, draw_detection, draw_dod, draw_multiverse, load_coverage, load_detection, load_multiverse
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


class FigureLoaderTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name)

    def tearDown(self) -> None:
        self.temporary.cleanup()

    def test_detection_loader_and_missing_file(self) -> None:
        path = self.root / "recovery_summary.json"
        path.write_text(json.dumps({"cells": [{"depth_m": 0.2, "width_m": 1.0, "density": "full", "stratum": "forest", "detection_rate": 0.8, "ci_low": 0.6, "ci_high": 0.9, "n_polygons": 10, "n_blocks": 3}], "false_positive_rate": {}, "thinned_ground_density_median": 2.0}))
        self.assertEqual(load_detection(path)[0].detection_rate, 0.8)
        with self.assertRaisesRegex(FileNotFoundError, "Required injection recovery summary"):
            load_detection(self.root / "missing.json")

    def test_coverage_loader_and_findings_trace(self) -> None:
        path = self.root / "coverage.json"
        path.write_text(json.dumps({"results": {"P1": {"1m": {"cell_m": 1.0, "observed_mean_pct": 90.0, "model_mean_pct": 80.0}}}}))
        points = load_coverage(path)
        self.assertEqual(points[0].observed, 90.0)
        figure, axis = plt.subplots()
        numbers: dict[str, NumberSource] = {}
        draw_coverage(axis, path, numbers)
        self.assertEqual(numbers["coverage.P1.1m.observed_pct"].json_key_path, "results.P1.1m.observed_mean_pct")
        plt.close(figure)

    def test_multiverse_loader(self) -> None:
        path = self.root / "multiverse.csv"
        with path.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=["site", "varied", "cell_m", "flagged_pct"])
            writer.writeheader()
            writer.writerow({"site": "veluwe", "varied": "cell_m", "cell_m": 1, "flagged_pct": 10})
            writer.writerow({"site": "janowskie", "varied": "cell_m", "cell_m": 2, "flagged_pct": 20})
        self.assertEqual(len(load_multiverse(path)), 2)

    def test_dod_loader_uses_source_rasters(self) -> None:
        site = self.root / "veluwe-1m"
        site.mkdir()
        (site / "alignment.json").write_text(json.dumps({"cell_m": 1.0, "stable_median_diff_m": 0.0, "stable_nmad_m": 0.1}))
        transform = from_origin(0, 3, 1, 1)
        for name, array in (("dtm_late.tif", np.array([[0, 1, 2], [1, 3, 5], [2, 5, 8]], dtype=np.float32)), ("dtm_early.tif", np.zeros((3, 3), dtype=np.float32)), ("ground_count_early.tif", np.ones((3, 3), dtype=np.uint8)), ("ground_count_late.tif", np.ones((3, 3), dtype=np.uint8)), ("diff_raw.tif", np.zeros((3, 3), dtype=np.float32)), ("stable_mask.tif", np.ones((3, 3), dtype=np.uint8)), ("change_class_patches.tif", np.ones((3, 3), dtype=np.uint8))):
            with rasterio.open(site / name, "w", driver="GTiff", height=3, width=3, count=1, dtype=array.dtype, transform=transform) as destination:
                destination.write(array, 1)
        figure, axis = plt.subplots()
        numbers: dict[str, NumberSource] = {}
        draw_dod(axis, site, numbers)
        self.assertEqual(numbers["dod.raster"].source_file, str(site / "change_class_patches.tif"))
        plt.close(figure)


if __name__ == "__main__":
    unittest.main()
