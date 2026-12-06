from __future__ import annotations

import argparse
import csv
from functools import cached_property
import json
from dataclasses import dataclass
from pathlib import Path

import laspy
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import rasterio
from scripts import eth_change_dod as dod
from scripts import eth_change_dtm as dtm

OUTPUT = Path("data/results/inject")
DEPTHS = (0.0, 0.05, 0.1, 0.2, 0.4)
WIDTHS = (3.0, 6.0)
CHUNK_POINTS = 1_000_000


@dataclass(frozen=True)
class Rectangle:
    cx: float
    cy: float
    length: float
    width: float
    angle: float

    @property
    def centroid(self) -> tuple[float, float]:
        return self.cx, self.cy

    @cached_property
    def bounds(self) -> tuple[float, float, float, float]:
        corners = self.corners
        return min(point[0] for point in corners), min(point[1] for point in corners), max(point[0] for point in corners), max(point[1] for point in corners)

    @cached_property
    def corners(self) -> tuple[tuple[float, float], ...]:
        along = np.array([np.cos(self.angle), np.sin(self.angle)]) * self.length / 2.0
        across = np.array([-np.sin(self.angle), np.cos(self.angle)]) * self.width / 2.0
        return tuple(tuple(point) for point in (np.array([self.cx, self.cy]) - along - across, np.array([self.cx, self.cy]) + along - across, np.array([self.cx, self.cy]) + along + across, np.array([self.cx, self.cy]) - along + across))

    def covers(self, x: np.ndarray, y: np.ndarray) -> np.ndarray:
        dx, dy = x - self.cx, y - self.cy
        along = dx * np.cos(self.angle) + dy * np.sin(self.angle)
        across = -dx * np.sin(self.angle) + dy * np.cos(self.angle)
        return (np.abs(along) <= self.length / 2.0) & (np.abs(across) <= self.width / 2.0)

    def distance(self, other: Rectangle) -> float:
        left, bottom, right, top = self.bounds
        other_left, other_bottom, other_right, other_top = other.bounds
        gap_x = max(other_left - right, left - other_right, 0.0)
        gap_y = max(other_bottom - top, bottom - other_top, 0.0)
        box_distance = float(np.hypot(gap_x, gap_y))
        if box_distance >= 50.0:
            return box_distance
        points = np.array(self.corners)
        other_points = np.array(other.corners)
        distances: list[float] = []
        for source, target in ((points, other_points), (other_points, points)):
            for point in source:
                for index in range(4):
                    start, end = target[index], target[(index + 1) % 4]
                    segment = end - start
                    fraction = float(np.clip(np.dot(point - start, segment) / np.dot(segment, segment), 0.0, 1.0))
                    distances.append(float(np.linalg.norm(point - (start + fraction * segment))))
        return min(distances)


@dataclass(frozen=True)
class Road:
    polygon: Rectangle
    depth: float
    width: float
    block_id: str
    stratum: str
    mean_slope_deg: float


def rectangle(cx: float, cy: float, length: float, width: float, angle: float) -> Rectangle:
    return Rectangle(cx, cy, length, width, angle)


def generate_polygons(bounds: tuple[float, float, float, float], widths: tuple[float, ...], seed: int, canopy: np.ndarray | None = None, slope: np.ndarray | None = None, grid: dtm.Grid | None = None, layout_id: int = 0, max_polygons: int | None = None) -> list[Road]:
    rng = np.random.default_rng(seed)
    xmin, ymin, xmax, ymax = bounds
    placed: list[Rectangle] = []
    roads: list[Road] = []
    allocation = [(depth, width) for depth in DEPTHS for width in widths]
    allocation_order = rng.permutation(len(allocation))
    assigned = [allocation[int(allocation_order[index % len(allocation_order)])] for index in range(500)]
    attempts = 0
    while attempts < 20_000 and (max_polygons is None or len(roads) < max_polygons):
        attempts += 1
        depth, width = assigned[len(roads)]
        width = float(width)
        candidate = rectangle(rng.uniform(xmin + 35, xmax - 35), rng.uniform(ymin + 35, ymax - 35), 50.0, width, rng.uniform(0, 2 * np.pi))
        if not (xmin + 10 <= candidate.bounds[0] and candidate.bounds[2] <= xmax - 10 and ymin + 10 <= candidate.bounds[1] and candidate.bounds[3] <= ymax - 10):
            continue
        if any(candidate.distance(other) < 50.0 for other in placed):
            continue
        if canopy is None or slope is None or grid is None:
            stratum, mean_slope = "open", float("nan")
        else:
            mask = _polygon_mask(candidate, grid)
            heights = canopy[mask & np.isfinite(canopy)]
            stratum = "forest" if heights.size and float(np.median(heights)) > 2.0 else "open"
            slopes = slope[mask & np.isfinite(slope)]
            mean_slope = float(np.mean(slopes)) if slopes.size else float("nan")
        placed.append(candidate)
        block = f"{layout_id}:{int((candidate.centroid[0] - xmin) // 100)}_{int((candidate.centroid[1] - ymin) // 100)}"
        roads.append(Road(candidate, depth, width, block, stratum, mean_slope))
    return roads


def inject_points(x: np.ndarray, y: np.ndarray, z: np.ndarray, classification: np.ndarray, roads: list[Road], grid: dtm.Grid) -> np.ndarray:
    result = z.copy()
    for road in roads:
        if road.depth == 0:
            continue
        minx, miny, maxx, maxy = road.polygon.bounds
        candidates = (x >= minx) & (x <= maxx) & (y >= miny) & (y <= maxy) & (classification == dtm.GROUND_CLASS)
        if not candidates.any():
            continue
        local_x, local_y = x[candidates], y[candidates]
        inside = road.polygon.covers(local_x, local_y)
        selected = np.flatnonzero(candidates)[inside]
        result[selected] -= road.depth
    return result


def thin_pulses(gps_time: np.ndarray, source_id: np.ndarray, keep_probability: float, seed: int) -> np.ndarray:
    gps = np.asarray(gps_time, dtype=np.float64)
    source = np.asarray(source_id, dtype=np.uint64)
    seed_mix = np.uint64((seed * 0x9E3779B185EBCA87) & ((1 << 64) - 1))
    gps_bits = gps.view(np.uint64)
    value = gps_bits ^ (source * np.uint64(0xD6E8FEB86659FD93)) ^ seed_mix
    value ^= value >> np.uint64(30)
    value *= np.uint64(0xBF58476D1CE4E5B9)
    value ^= value >> np.uint64(27)
    value *= np.uint64(0x94D049BB133111EB)
    value ^= value >> np.uint64(31)
    uniform = (value >> np.uint64(11)).astype(np.float64) / float(1 << 53)
    return uniform < keep_probability


def recovery_fraction(classes: np.ndarray, valid: np.ndarray, mask: np.ndarray) -> tuple[bool, float, float]:
    selected = mask & valid
    if not selected.any():
        return False, float("nan"), 0.0
    share = float((classes[selected] == 2).mean())
    return share >= 0.5, share, float(selected.sum()) / float(mask.sum())


def _polygon_mask(polygon: Rectangle, grid: dtm.Grid) -> np.ndarray:
    minx, miny, maxx, maxy = polygon.bounds
    col0 = max(0, int(np.floor((minx - grid.x0) / grid.cell)))
    col1 = min(grid.cols, int(np.ceil((maxx - grid.x0) / grid.cell)))
    row0 = max(0, int(np.floor((grid.y1 - maxy) / grid.cell)))
    row1 = min(grid.rows, int(np.ceil((grid.y1 - miny) / grid.cell)))
    result = np.zeros((grid.rows, grid.cols), dtype=bool)
    rows, cols = np.mgrid[row0:row1, col0:col1]
    x = grid.x0 + (cols + 0.5) * grid.cell
    y = grid.y1 - (rows + 0.5) * grid.cell
    result[row0:row1, col0:col1] = polygon.covers(x, y)
    return result


def block_bootstrap(rows: list[dict[str, object]], seed: int, repetitions: int = 2000) -> tuple[float, float, float]:
    estimate = float(np.mean([float(row["detected"]) for row in rows]))
    blocks = sorted({str(row["block_id"]) for row in rows})
    rng = np.random.default_rng(seed)
    values = np.empty(repetitions)
    for index in range(repetitions):
        sampled = rng.choice(blocks, size=len(blocks), replace=True)
        sample = [float(row["detected"]) for block in sampled for row in rows if str(row["block_id"]) == block]
        values[index] = float(np.mean(sample))
    low, high = np.percentile(values, [2.5, 97.5])
    return estimate, float(low), float(high)


def _process_epoch(path: Path, grid: dtm.Grid, roads: list[Road] | None, probability: float, seed: int) -> dtm.GroundRaster:
    def transform(x: np.ndarray, y: np.ndarray, z: np.ndarray, classification: np.ndarray, gps: np.ndarray, source: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        adjusted = z if roads is None else inject_points(x, y, z, classification, roads, grid)
        keep = np.ones(x.size, dtype=bool) if roads is None or probability >= 1.0 else thin_pulses(gps, source, probability, seed)
        return x, y, adjusted, classification, keep

    return dtm.ground_raster(path, grid, transform)


def _write_inputs(directory: Path, early: dtm.GroundRaster, late: dtm.GroundRaster, grid: dtm.Grid) -> dod.Inputs:
    diff = late.mean_z - early.mean_z
    stable = dtm.stable_mask(early, late, grid.cell)
    for filename, array in (("dtm_early.tif", early.mean_z), ("dtm_late.tif", late.mean_z), ("ground_count_early.tif", early.count), ("ground_count_late.tif", late.count), ("diff_raw.tif", diff), ("stable_mask.tif", stable.astype(np.uint8))):
        dtm.write_raster(directory / filename, array, grid, "EPSG:28992")
    summary = {"cell_m": grid.cell, "stable_median_diff_m": float(np.median(diff[stable])), "stable_nmad_m": dtm.nmad(diff[stable])}
    (directory / "alignment.json").write_text(json.dumps(summary))
    return dod.load_inputs(directory)


def _run_layout(early_path: Path, late_path: Path, seed: int, layout_id: int) -> None:
    layout_output = OUTPUT / f"_layout_{layout_id}"
    layout_output.mkdir(parents=True, exist_ok=True)
    grid = dtm.common_grid([early_path, late_path], 1.0)
    early = _process_epoch(early_path, grid, None, 1.0, seed)
    late_full = _process_epoch(late_path, grid, None, 1.0, seed)
    slope = dtm.slope_deg(late_full.mean_z, grid.cell)
    canopy = np.full((grid.rows, grid.cols), -np.inf)
    with laspy.open(late_path) as reader:
        for chunk in reader.chunk_iterator(CHUNK_POINTS):
            x, y, z = np.asarray(chunk.x), np.asarray(chunk.y), np.asarray(chunk.z)
            col = np.floor((x - grid.x0) / grid.cell).astype(int)
            row = np.floor((grid.y1 - y) / grid.cell).astype(int)
            inside = (row >= 0) & (row < grid.rows) & (col >= 0) & (col < grid.cols)
            ground = late_full.mean_z[row[inside], col[inside]]
            heights = z[inside] - ground
            valid_height = np.isfinite(heights)
            np.maximum.at(canopy, (row[inside][valid_height], col[inside][valid_height]), heights[valid_height])
    canopy[~np.isfinite(canopy)] = np.nan
    roads = generate_polygons((grid.x0, grid.y1 - grid.rows, grid.x0 + grid.cols, grid.y1), WIDTHS, seed, canopy, slope, grid, layout_id)
    base_stable = dtm.stable_mask(early, late_full, grid.cell)
    probability = min(1.0, 3.5 / float(np.median(late_full.count[base_stable])))
    rows_out: list[dict[str, object]] = []
    for density in ("full", "thinned"):
        probability_for_run = 1.0 if density == "full" else probability
        late = _process_epoch(late_path, grid, roads, probability_for_run, seed + 17)
        directory = layout_output / f"_pipeline_{density}"
        directory.mkdir(exist_ok=True)
        inputs = _write_inputs(directory, early, late, grid)
        dod_array, _, classes, valid = dod.compute_dod(inputs)
        filtered, _ = dod.filter_patches(classes, grid.cell)
        for index, road in enumerate(roads):
            mask = _polygon_mask(road.polygon, grid)
            detected, share, valid_share = recovery_fraction(filtered, valid, mask)
            has_valid = bool((mask & valid).any())
            rows_out.append({"polygon_id": index, "depth_m": road.depth, "width_m": road.width, "density": density, "stratum": road.stratum, "block_id": road.block_id, "detected": int(detected) if has_valid else "", "excluded_no_valid_cells": int(not has_valid), "lowering_share": share, "valid_share": valid_share, "mean_dod_m": float(np.nanmean(dod_array[mask & valid])) if has_valid else float("nan")})
    with (layout_output / "recovery.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows_out[0]))
        writer.writeheader()
        writer.writerows(rows_out)
    features = [{"type": "Feature", "geometry": {"type": "Polygon", "coordinates": [[list(point) for point in (*road.polygon.corners, road.polygon.corners[0])]]}, "properties": {"polygon_id": i, "depth_m": road.depth, "width_m": road.width, "block_id": road.block_id, "stratum": road.stratum, "mean_slope_deg": road.mean_slope_deg}} for i, road in enumerate(roads)]
    (layout_output / "polygons.geojson").write_text(json.dumps({"type": "FeatureCollection", "features": features}))


def run(early_path: Path, late_path: Path, seed: int, layouts: int, aggregate_existing: bool) -> dict[str, object]:
    OUTPUT.mkdir(parents=True, exist_ok=True)
    if not aggregate_existing:
        for layout_id in range(layouts):
            _run_layout(early_path, late_path, seed + layout_id, layout_id)
    rows_out: list[dict[str, object]] = []
    features: list[dict[str, object]] = []
    for layout_id in range(layouts):
        folder = OUTPUT / f"_layout_{layout_id}"
        with (folder / "recovery.csv").open(newline="") as handle:
            for row in csv.DictReader(handle):
                row["polygon_id"] = f"{layout_id}:{row['polygon_id']}"
                row["depth_m"] = float(row["depth_m"])
                row["width_m"] = float(row["width_m"])
                row["detected"] = int(row["detected"]) if row["detected"] else ""
                row["excluded_no_valid_cells"] = int(row["excluded_no_valid_cells"])
                rows_out.append(row)
        layout_features = json.loads((folder / "polygons.geojson").read_text())["features"]
        for feature in layout_features:
            feature["properties"]["polygon_id"] = f"{layout_id}:{feature['properties']['polygon_id']}"
            feature["properties"]["layout_id"] = layout_id
            features.append(feature)
    with (OUTPUT / "recovery.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows_out[0]))
        writer.writeheader()
        writer.writerows(rows_out)
    (OUTPUT / "polygons.geojson").write_text(json.dumps({"type": "FeatureCollection", "features": features}))
    cells: dict[str, object] = {}
    for depth in DEPTHS:
        for width in WIDTHS:
            for density in ("full", "thinned"):
                for stratum in ("forest", "open"):
                    selected = [row for row in rows_out if row["depth_m"] == depth and row["width_m"] == width and row["density"] == density and row["stratum"] == stratum and row["excluded_no_valid_cells"] == 0]
                    excluded = sum(1 for row in rows_out if row["depth_m"] == depth and row["width_m"] == width and row["density"] == density and row["stratum"] == stratum and row["excluded_no_valid_cells"] == 1)
                    key = f"{depth:.2f}|{width:g}|{density}|{stratum}"
                    if not selected:
                        cells[key] = {"detection_rate": None, "ci95": [None, None], "n_polygons": 0, "n_blocks": 0, "excluded_no_valid_cells": excluded, "underpowered": True}
                        continue
                    estimate, lower, upper = block_bootstrap(selected, seed + 97)
                    n_blocks = len({str(row["block_id"]) for row in selected})
                    cells[key] = {"detection_rate": estimate, "ci95": [lower, upper], "n_polygons": len(selected), "n_blocks": n_blocks, "excluded_no_valid_cells": excluded, "underpowered": len(selected) < 30}
    false_rates = {}
    for density in ("full", "thinned"):
        controls = [int(row["detected"]) for row in rows_out if row["depth_m"] == 0 and row["density"] == density and row["detected"] != ""]
        false_rates[density] = float(np.mean(controls))
    stable_densities: list[np.ndarray] = []
    for layout_id in range(layouts):
        folder = OUTPUT / f"_layout_{layout_id}" / "_pipeline_thinned"
        with rasterio.open(folder / "ground_count_late.tif") as counts_source, rasterio.open(folder / "stable_mask.tif") as stable_source:
            stable_densities.append(counts_source.read(1)[stable_source.read(1) == 1])
    achieved_density = float(np.median(np.concatenate(stable_densities)))
    summary = {"design": {"depths_m": DEPTHS, "widths_m": WIDTHS, "densities": ["full", "thinned"], "strata": ["forest", "open"], "layouts": layouts}, "cells": cells, "false_positive_rate": false_rates, "achieved_thinned_density_pts_m2": achieved_density}
    (OUTPUT / "recovery_summary.json").write_text(json.dumps(summary, indent=2))
    _plot(cells)
    return summary


def _plot(cells: dict[str, object]) -> None:
    figure, axes = plt.subplots(1, 2, figsize=(12, 5), sharey=True)
    for axis, stratum in zip(axes, ("forest", "open")):
        for width in WIDTHS:
            for density in ("full", "thinned"):
                values = [(depth, cells.get(f"{depth:.2f}|{width:g}|{density}|{stratum}")) for depth in DEPTHS]
                values = [(depth, value) for depth, value in values if isinstance(value, dict) and value["detection_rate"] is not None]
                if values:
                    estimates = [float(value["detection_rate"]) for _, value in values]
                    lows = [float(value["ci95"][0]) for _, value in values]
                    highs = [float(value["ci95"][1]) for _, value in values]
                    label = f"W={width:g} m, {density}"
                    axis.plot([depth for depth, _ in values], estimates, marker="o", label=label)
                    axis.fill_between([depth for depth, _ in values], lows, highs, alpha=0.15)
        axis.set_title(stratum)
        axis.set_xlabel("Injected depth (m)")
        axis.legend()
    axes[0].set_ylabel("Detection rate")
    figure.tight_layout()
    figure.savefig(OUTPUT / "detection_curve.png", dpi=160)
    plt.close(figure)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--early", type=Path, required=True)
    parser.add_argument("--late", type=Path, required=True)
    parser.add_argument("--layouts", type=int, default=3)
    parser.add_argument("--aggregate-existing", action="store_true")
    arguments = parser.parse_args()
    print(json.dumps(run(arguments.early, arguments.late, arguments.seed, arguments.layouts, arguments.aggregate_existing), indent=2))


if __name__ == "__main__":
    main()
