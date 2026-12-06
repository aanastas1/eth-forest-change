from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from scripts.eth_figures import Ledger, load_coverage, load_detection, load_inflation, load_multiverse


class FigureLoaderTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name)
        self.results = self.root / "data/results"
        self.ledger = Ledger(self.root)

    def tearDown(self) -> None:
        self.temporary.cleanup()

    def write(self, relative: str, document: object) -> Path:
        path = self.results / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(document))
        return path

    def test_inflation_reads_every_tile_and_records_sources(self) -> None:
        for index, folder in enumerate(("veluwe-1m", "veluwe2-1m", "janowskie-2m", "janowskie2-2m")):
            self.write(f"{folder}/dod_summary.json", {"naive_offset_corrected_pct": 10.0 + index, "filtered_flagged_pct": 2.0, "inflation_factor_offset_corrected": (10.0 + index) / 2.0})
        tiles = load_inflation(self.results, self.ledger)
        self.assertEqual([tile.inflation for tile in tiles], [5.0, 5.5, 6.0, 6.5])
        source = self.ledger.numbers["inflation.janowskie2-2m.factor"]
        self.assertEqual(source.source_file, "data/results/janowskie2-2m/dod_summary.json")
        self.assertEqual(source.key_path, "inflation_factor_offset_corrected")

    def test_inflation_rejects_non_numeric_value(self) -> None:
        for folder in ("veluwe-1m", "veluwe2-1m", "janowskie-2m", "janowskie2-2m"):
            self.write(f"{folder}/dod_summary.json", {"naive_offset_corrected_pct": 1.0, "filtered_flagged_pct": 0.0, "inflation_factor_offset_corrected": None})
        with self.assertRaisesRegex(ValueError, "not a number"):
            load_inflation(self.results, self.ledger)

    def test_detection_keeps_forest_cells_and_skips_empty_ones(self) -> None:
        path = self.write(
            "inject/recovery_summary.json",
            {
                "cells": {
                    "0.10|3|full|forest": {"detection_rate": 0.4, "ci95": [0.25, 0.55], "n_polygons": 40},
                    "0.10|3|full|open": {"detection_rate": 1.0, "ci95": [1.0, 1.0], "n_polygons": 2},
                    "0.20|6|thinned|forest": {"detection_rate": None, "ci95": [None, None], "n_polygons": 0},
                }
            },
        )
        points = load_detection(path, self.ledger)
        self.assertEqual(len(points), 1)
        self.assertEqual((points[0].depth_m, points[0].width_m, points[0].rate), (0.1, 3.0, 0.4))
        self.assertEqual(self.ledger.numbers["detection.0.10|3|full|forest.ci_high"].value, 0.55)

    def test_coverage_pairs_versions_with_baseline(self) -> None:
        block = {"mae_model_pp": 5.0, "mae_baseline_pp": 2.0}
        v1 = self.write("coverage/coverage_summary.json", {"results": {p: {g: block for g in ("1m", "2m")} for p in ("P1", "P2")}})
        v2 = self.write("coverage/coverage_v2_summary.json", {"results": {p: {g: {"mae_model_pp": 1.5, "mae_baseline_pp": 2.0} for g in ("1m", "2m")} for p in ("P1", "P2")}})
        scores = load_coverage(v1, v2, self.ledger)
        self.assertEqual(len(scores), 4)
        self.assertEqual((scores[0].mae_v1, scores[0].mae_v2, scores[0].mae_baseline), (5.0, 1.5, 2.0))

    def test_multiverse_reads_lod_and_outcome(self) -> None:
        path = self.results / "multiverse_full/multiverse_full.csv"
        path.parent.mkdir(parents=True)
        path.write_text("site,lod_confidence_pct,flagged_pct\nveluwe,95,2.2\nveluwe,68,17.6\n")
        outcomes = load_multiverse(path)
        self.assertEqual([(o.lod_confidence_pct, o.flagged_pct) for o in outcomes], [(95, 2.2), (68, 17.6)])


if __name__ == "__main__":
    unittest.main()
