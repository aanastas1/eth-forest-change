from __future__ import annotations

import argparse
import json
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import TypeAlias

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import rasterio
from scipy import ndimage

from scripts import eth_change_dod as dod
from scripts import eth_inject_recover as inject

REAL_TILES = ("veluwe-1m", "veluwe2-1m", "janowskie-2m", "janowskie2-2m")
LAYOUTS = (0, 1, 2, 3)
PIPELINES = ("full", "thinned")
BOOTSTRAP_REPETITIONS = 1000
JsonValue: TypeAlias = None | bool | int | float | str | list["JsonValue"] | dict[str, "JsonValue"]


@dataclass(frozen=True)
class RoadRule:
    minimum_length_m: float = 20.0
    minimum_elongation: float = 4.0
    maximum_width_m: float = 8.0
    endpoint_gap_m: float = 6.0
    orientation_tolerance_deg: float = 20.0


@dataclass(frozen=True)
class Candidate:
    component_id: int
    area_m2: float
    length_m: float
    width_m: float
    elongation: float
    mean_dod_m: float
    orientation_deg: float
    cells: tuple[tuple[int, int], ...]


@dataclass(frozen=True)
class TruthPolygon:
    polygon_id: str
    depth_m: float
    width_m: float
    density: str
    stratum: str
    block_id: str
    cells: np.ndarray


@dataclass(frozen=True)
class DetectionMetrics:
    truth_count: int
    recovered_truth_count: int
    recall: float | None
    candidate_count: int
    true_positive_candidates: int
    false_positive_candidates: int
    precision: float | None
    false_positives_per_km2: float


def _component_geometry(mask: np.ndarray, dod_array: np.ndarray, cell_m: float, component_id: int) -> Candidate:
    rows, cols = np.nonzero(mask)
    values = dod_array[rows, cols]
    return _geometry_from_cells(rows, cols, values, cell_m, component_id)


def _geometry_from_cells(rows: np.ndarray, cols: np.ndarray, dod_values: np.ndarray, cell_m: float, component_id: int) -> Candidate:
    coordinates = np.column_stack((cols, rows)).astype(np.float64)
    centered = coordinates - coordinates.mean(axis=0)
    covariance = centered.T @ centered / max(rows.size, 1)
    eigenvalues, eigenvectors = np.linalg.eigh(covariance)
    axis = eigenvectors[:, int(np.argmax(eigenvalues))]
    projections = centered @ axis
    length_m = float((projections.max() - projections.min() + 1.0) * cell_m)
    area_m2 = float(rows.size) * cell_m**2
    width_m = area_m2 / length_m
    orientation = float(np.degrees(np.arctan2(axis[1], axis[0])) % 180.0)
    mean_dod = float(np.nanmean(dod_values))
    cells = tuple((int(row), int(col)) for row, col in zip(rows, cols, strict=True))
    return Candidate(component_id, area_m2, length_m, width_m, length_m / width_m, mean_dod, orientation, cells)


def extract_candidates(lowering: np.ndarray, dod_array: np.ndarray, cell_m: float, rule: RoadRule = RoadRule()) -> list[Candidate]:
    if lowering.shape != dod_array.shape or cell_m <= 0.0:
        raise ValueError("Masks must have the same shape and cell size must be positive")
    labels, count = ndimage.label(lowering, structure=np.ones((3, 3), dtype=bool))
    components = [
        _component_geometry(labels == component_id, dod_array, cell_m, component_id)
        for component_id in range(1, count + 1)
    ]
    return _merge_fragments(components, cell_m, rule)


def _endpoints(candidate: Candidate, cell_m: float) -> tuple[np.ndarray, np.ndarray]:
    cells = np.asarray(candidate.cells, dtype=np.float64)
    points = cells[:, ::-1] * cell_m
    center = points.mean(axis=0)
    angle = np.radians(candidate.orientation_deg)
    axis = np.array([np.cos(angle), np.sin(angle)])
    projections = (points - center) @ axis
    return center + axis * projections.min(), center + axis * projections.max()


def _angle_difference(left: float, right: float) -> float:
    difference = abs(left - right) % 180.0
    return min(difference, 180.0 - difference)


def _merge_fragments(components: list[Candidate], cell_m: float, rule: RoadRule) -> list[Candidate]:
    parents = list(range(len(components)))

    def root(index: int) -> int:
        while parents[index] != index:
            parents[index] = parents[parents[index]]
            index = parents[index]
        return index

    endpoints = [_endpoints(candidate, cell_m) for candidate in components]
    for left in range(len(components)):
        for right in range(left + 1, len(components)):
            if _angle_difference(components[left].orientation_deg, components[right].orientation_deg) >= rule.orientation_tolerance_deg:
                continue
            distances = [float(np.linalg.norm(a - b)) for a in endpoints[left] for b in endpoints[right]]
            if min(distances) < rule.endpoint_gap_m:
                left_root, right_root = root(left), root(right)
                parents[right_root] = left_root
    groups: dict[int, list[Candidate]] = {}
    for index, component in enumerate(components):
        groups.setdefault(root(index), []).append(component)
    merged: list[Candidate] = []
    for group in groups.values():
        cells = tuple(cell for candidate in group for cell in candidate.cells)
        rows = np.fromiter((cell[0] for cell in cells), dtype=np.int64)
        cols = np.fromiter((cell[1] for cell in cells), dtype=np.int64)
        values = np.asarray([candidate.mean_dod_m for candidate in group])
        weights = np.asarray([candidate.area_m2 for candidate in group])
        aggregate_dod = float(np.average(values, weights=weights))
        geometry = _geometry_from_cells(rows, cols, np.full(rows.shape, aggregate_dod), cell_m, min(item.component_id for item in group))
        if geometry.length_m >= rule.minimum_length_m and geometry.elongation >= rule.minimum_elongation and geometry.width_m <= rule.maximum_width_m:
            merged.append(Candidate(geometry.component_id, geometry.area_m2, geometry.length_m, geometry.width_m, geometry.elongation, aggregate_dod, geometry.orientation_deg, cells))
    return merged


def _pixel_centers(transform: rasterio.Affine, rows: np.ndarray, cols: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    x = transform.c + (cols + 0.5) * transform.a + (rows + 0.5) * transform.b
    y = transform.f + (cols + 0.5) * transform.d + (rows + 0.5) * transform.e
    return x, y


def polygon_cells(coordinates: list[list[list[float]]], transform: rasterio.Affine, shape: tuple[int, int]) -> np.ndarray:
    ring = np.asarray(coordinates[0], dtype=np.float64)
    xmin, ymin = ring.min(axis=0)
    xmax, ymax = ring.max(axis=0)
    inverse = ~transform
    corners = np.asarray([inverse @ (xmin, ymin), inverse @ (xmax, ymax)])
    row_start = max(0, int(np.floor(corners[:, 1].min())) - 1)
    row_stop = min(shape[0], int(np.ceil(corners[:, 1].max())) + 1)
    col_start = max(0, int(np.floor(corners[:, 0].min())) - 1)
    col_stop = min(shape[1], int(np.ceil(corners[:, 0].max())) + 1)
    rows, cols = np.mgrid[row_start:row_stop, col_start:col_stop]
    x, y = _pixel_centers(transform, rows, cols)
    inside = np.zeros(rows.shape, dtype=bool)
    boundary = np.zeros(rows.shape, dtype=bool)
    previous = ring[-1]
    for current in ring:
        delta_x = previous[0] - current[0]
        delta_y = previous[1] - current[1]
        if delta_y != 0.0:
            crossing = ((current[1] > y) != (previous[1] > y)) & (x < delta_x * (y - current[1]) / delta_y + current[0])
            inside ^= crossing
        cross_product = (x - current[0]) * delta_y - (y - current[1]) * delta_x
        within_segment = (x >= min(current[0], previous[0])) & (x <= max(current[0], previous[0])) & (y >= min(current[1], previous[1])) & (y <= max(current[1], previous[1]))
        boundary |= (np.abs(cross_product) <= 1e-8) & within_segment
        previous = current
    inside |= boundary
    return np.column_stack((rows[inside], cols[inside])).astype(np.int64)


def evaluate(candidates: list[Candidate], truths: list[TruthPolygon], shape: tuple[int, int], cell_m: float, overlap_fraction: float = 0.30) -> tuple[DetectionMetrics, list[bool], list[bool]]:
    recovered = [False] * len(truths)
    candidate_true = [False] * len(candidates)
    truth_sets = [set(map(tuple, truth.cells.tolist())) for truth in truths]
    candidate_sets = [set(candidate.cells) for candidate in candidates]
    for candidate_index, candidate_cells in enumerate(candidate_sets):
        for truth_index, truth_cells in enumerate(truth_sets):
            overlap = len(candidate_cells & truth_cells)
            if truths[truth_index].depth_m > 0.0 and truth_cells and overlap / len(truth_cells) >= overlap_fraction:
                recovered[truth_index] = True
            if overlap and truths[truth_index].depth_m > 0.0:
                candidate_true[candidate_index] = True
    tp = sum(candidate_true)
    fp = len(candidates) - tp
    n_truth = sum(truth.depth_m > 0.0 for truth in truths)
    n_recovered = sum(flag and truth.depth_m > 0.0 for flag, truth in zip(recovered, truths, strict=True))
    area_km2 = float(np.prod(shape) * cell_m**2 / 1_000_000.0)
    metrics = DetectionMetrics(n_truth, n_recovered, n_recovered / n_truth if n_truth else None, len(candidates), tp, fp, tp / len(candidates) if candidates else None, fp / area_km2 if area_km2 else 0.0)
    return metrics, recovered, candidate_true


def _load_truth(path: Path, transform: rasterio.Affine, shape: tuple[int, int], density: str, layout_id: int) -> list[TruthPolygon]:
    document = json.loads(path.read_text())
    truths: list[TruthPolygon] = []
    for feature in document["features"]:
        properties = feature["properties"]
        if int(properties["layout_id"]) != layout_id:
            continue
        truths.append(TruthPolygon(
            str(properties["polygon_id"]), float(properties["depth_m"]), float(properties["width_m"]), density,
            str(properties["stratum"]), str(properties["block_id"]),
            polygon_cells(feature["geometry"]["coordinates"], transform, shape),
        ))
    return truths


def _bootstrap(rows: list[tuple[str, bool]], seed: int, repetitions: int = BOOTSTRAP_REPETITIONS) -> tuple[float | None, float | None, float | None]:
    if not rows:
        return None, None, None
    grouped: dict[str, list[bool]] = {}
    for block, detected in rows:
        grouped.setdefault(block, []).append(detected)
    blocks = sorted(grouped)
    rng = np.random.default_rng(seed)
    estimates = np.empty(repetitions)
    for index in range(repetitions):
        sampled = rng.choice(blocks, size=len(blocks), replace=True)
        values = [value for block in sampled for value in grouped[str(block)]]
        estimates[index] = float(np.mean(values))
    return float(np.mean([detected for _, detected in rows])), float(np.percentile(estimates, 2.5)), float(np.percentile(estimates, 97.5))


def _run_injection(output: Path) -> dict[str, JsonValue]:
    bootstrap_rows: dict[str, list[tuple[str, bool]]] = {}
    stratum_counts: dict[str, int] = {}
    sensitivity: list[dict[str, JsonValue]] = []
    layout_records: list[dict[str, JsonValue]] = []
    sanity: list[dict[str, JsonValue]] = []
    truth_path = Path("data/results/inject/polygons.geojson")
    for layout_id in LAYOUTS:
        for density in PIPELINES:
            run_dir = Path("data/results/inject") / f"_layout_{layout_id}" / f"_pipeline_{density}"
            inputs = dod.load_inputs(run_dir)
            dod_array, _, classes, valid = dod.compute_dod(inputs)
            filtered, _ = dod.filter_patches(classes, inputs.grid.cell_m)
            truths = _load_truth(truth_path, inputs.grid.transform, inputs.grid.shape, density, layout_id)
            rule = RoadRule()
            candidates = extract_candidates(filtered == 2, dod_array, inputs.grid.cell_m, rule)
            metrics, recovered, _ = evaluate(candidates, truths, inputs.grid.shape, inputs.grid.cell_m)
            for stratum in ("all", "forest"):
                subset = [truth for truth in truths if truth.depth_m > 0.0 and (stratum == "all" or truth.stratum == "forest")]
                detection_by_id = {truth.polygon_id: flag for truth, flag in zip(truths, recovered, strict=True)}
                for depth in sorted({truth.depth_m for truth in subset}):
                    for width in sorted({truth.width_m for truth in subset if truth.depth_m == depth}):
                        cell_truths = [truth for truth in subset if truth.depth_m == depth and truth.width_m == width]
                        rows = [(f"{layout_id}:{truth.block_id}", detection_by_id[truth.polygon_id]) for truth in cell_truths]
                        key = f"{density}:{stratum}:depth={depth:g}:width={width:g}"
                        bootstrap_rows.setdefault(key, []).extend(rows)
                        stratum_counts[key] = stratum_counts.get(key, 0) + len(rows)
            layout_records.append({"layout_id": layout_id, "density": density, "candidate_count": metrics.candidate_count, "true_positive_candidates": metrics.true_positive_candidates, "false_positive_candidates": metrics.false_positive_candidates, "recall": metrics.recall, "precision": metrics.precision, "false_positives_per_km2": metrics.false_positives_per_km2})
            if density == "full":
                raw_components = extract_candidates(filtered == 2, dod_array, inputs.grid.cell_m, RoadRule(minimum_length_m=0.0, minimum_elongation=0.0, maximum_width_m=float("inf")))
                high_depth_truths = [truth for truth in truths if truth.depth_m == 0.4]
                for truth in high_depth_truths:
                    mask = np.zeros(inputs.grid.shape, dtype=bool)
                    if truth.cells.size:
                        mask[truth.cells[:, 0], truth.cells[:, 1]] = True
                    dod_detected, _, _ = inject.recovery_fraction(filtered, valid, mask)
                    if not dod_detected:
                        continue
                    truth_cells = set(map(tuple, truth.cells.tolist()))
                    overlap = max((len(truth_cells & set(candidate.cells)) for candidate in candidates), default=0)
                    raw_matching = [candidate for candidate in raw_components if len(truth_cells & set(candidate.cells)) > 0]
                    reasons: list[str] = []
                    if not raw_matching:
                        reasons.append("no_lowering_component_overlap")
                    if raw_matching and all(candidate.length_m < RoadRule().minimum_length_m for candidate in raw_matching):
                        reasons.append("too_short")
                    if raw_matching and all(candidate.elongation < RoadRule().minimum_elongation for candidate in raw_matching):
                        reasons.append("not_elongated")
                    if raw_matching and all(candidate.width_m > RoadRule().maximum_width_m for candidate in raw_matching):
                        reasons.append("too_wide")
                    if raw_matching and not overlap / len(truth.cells) >= 0.30:
                        reasons.append("fragmented_or_insufficient_overlap")
                    sanity.append({"layout_id": layout_id, "density": density, "polygon_id": truth.polygon_id, "candidate_overlap_cells": overlap, "candidate_recovers": overlap / len(truth.cells) >= 0.30 if truth.cells.size else False, "failure_reasons": reasons})
            if density == "full":
                for minimum_length in (10.0, 20.0, 40.0):
                    for minimum_elongation in (3.0, 4.0, 6.0):
                        sensitivity_rule = RoadRule(minimum_length_m=minimum_length, minimum_elongation=minimum_elongation)
                        sensitivity_candidates = extract_candidates(filtered == 2, dod_array, inputs.grid.cell_m, sensitivity_rule)
                        selected_truths = [truth for truth in truths if truth.depth_m == 0.2 and truth.width_m == 3.0 and truth.stratum == "forest"]
                        recall_metrics, sensitivity_recovered, _ = evaluate(sensitivity_candidates, selected_truths, inputs.grid.shape, inputs.grid.cell_m)
                        all_truth_metrics, _, _ = evaluate(sensitivity_candidates, truths, inputs.grid.shape, inputs.grid.cell_m)
                        sensitivity.append({"layout_id": layout_id, "density": density, "minimum_length_m": minimum_length, "minimum_elongation": minimum_elongation, "recall_20cm_3m_forest_full": recall_metrics.recall, "false_positives_per_km2": all_truth_metrics.false_positives_per_km2, "recovered_count": sum(sensitivity_recovered), "truth_count": recall_metrics.truth_count})
    pooled: dict[str, dict[str, JsonValue]] = {}
    for index, (key, rows) in enumerate(sorted(bootstrap_rows.items())):
        estimate, low, high = _bootstrap(rows, index + 2027)
        pooled[key] = {"recall": estimate, "ci95_low": low, "ci95_high": high, "truth_count": stratum_counts[key]}
    pooled_candidate_metrics: dict[str, dict[str, JsonValue]] = {}
    for density in PIPELINES:
        records = [row for row in layout_records if row["density"] == density]
        true_positives = sum(int(row["true_positive_candidates"]) for row in records)
        false_positives = sum(int(row["false_positive_candidates"]) for row in records)
        pooled_candidate_metrics[density] = {"precision": true_positives / (true_positives + false_positives) if true_positives + false_positives else None, "false_positive_candidates": false_positives, "false_positives_per_km2": false_positives / len(records) if records else 0.0}
    sensitivity_pooled: dict[str, dict[str, JsonValue]] = {}
    for minimum_length in (10.0, 20.0, 40.0):
        for minimum_elongation in (3.0, 4.0, 6.0):
            rows = [row for row in sensitivity if row["minimum_length_m"] == minimum_length and row["minimum_elongation"] == minimum_elongation]
            truth_count = sum(int(row["truth_count"]) for row in rows)
            recovered_count = sum(int(row["recovered_count"]) for row in rows)
            fp_rate = float(np.mean([float(row["false_positives_per_km2"]) for row in rows])) if rows else 0.0
            sensitivity_pooled[f"length={minimum_length:g}:elongation={minimum_elongation:g}"] = {"recall": recovered_count / truth_count if truth_count else None, "false_positives_per_km2": fp_rate, "recovered_count": recovered_count, "truth_count": truth_count}
    return {"by_depth_width_density_stratum": pooled, "candidate_metrics_by_density": pooled_candidate_metrics, "layouts": layout_records, "sensitivity": sensitivity_pooled, "sensitivity_by_layout": sensitivity, "high_depth_sanity": sanity}


def _candidate_feature(candidate: Candidate, transform: rasterio.Affine, crs: rasterio.CRS | None, cell_m: float, true_positive: bool | None = None) -> dict[str, JsonValue]:
    rows = np.fromiter((cell[0] for cell in candidate.cells), dtype=np.float64)
    cols = np.fromiter((cell[1] for cell in candidate.cells), dtype=np.float64)
    center_row, center_col = float(rows.mean() + 0.5), float(cols.mean() + 0.5)
    angle = np.radians(candidate.orientation_deg)
    half_length = candidate.length_m / (2.0 * cell_m)
    half_width = candidate.width_m / (2.0 * cell_m)
    along = np.array([np.cos(angle), np.sin(angle)]) * half_length
    across = np.array([-np.sin(angle), np.cos(angle)]) * half_width
    center = np.array([center_col, center_row])
    pixels = (center - along - across, center + along - across, center + along + across, center - along + across, center - along - across)
    coordinates: list[list[float]] = []
    for col, row in pixels:
        px = transform.c + col * transform.a + row * transform.b
        py = transform.f + col * transform.d + row * transform.e
        coordinates.append([float(px), float(py)])
    properties: dict[str, JsonValue] = {
        "component_id": candidate.component_id, "area_m2": candidate.area_m2, "length_m": candidate.length_m,
        "width_m": candidate.width_m, "elongation": candidate.elongation, "mean_dod_m": candidate.mean_dod_m,
        "orientation_deg": candidate.orientation_deg, "tile_crs": str(crs) if crs else None,
    }
    if true_positive is not None:
        properties["true_positive"] = true_positive
    return {"type": "Feature", "geometry": {"type": "Polygon", "coordinates": [coordinates]}, "properties": properties}


def _run_real_tiles(output: Path) -> dict[str, JsonValue]:
    results: dict[str, JsonValue] = {}
    for tile in REAL_TILES:
        tile_dir = Path("data/results") / tile
        inputs = dod.load_inputs(tile_dir)
        dod_array, _, classes, _ = dod.compute_dod(inputs)
        filtered, _ = dod.filter_patches(classes, inputs.grid.cell_m)
        candidates = extract_candidates(filtered == 2, dod_array, inputs.grid.cell_m)
        features = [_candidate_feature(candidate, inputs.grid.transform, inputs.grid.crs, inputs.grid.cell_m) for candidate in candidates]
        geojson = {"type": "FeatureCollection", "name": tile, "crs": {"type": "name", "properties": {"name": str(inputs.grid.crs)}}, "features": features}
        (output / f"candidates_{tile}.geojson").write_text(json.dumps(geojson, indent=2))
        background = dod.hillshade(inputs.dtm_late, inputs.grid.cell_m)
        figure, axis = plt.subplots(figsize=(12, 9))
        left = inputs.grid.transform.c
        top = inputs.grid.transform.f
        right = left + inputs.grid.shape[1] * inputs.grid.transform.a
        bottom = top + inputs.grid.shape[0] * inputs.grid.transform.e
        axis.imshow(background, cmap="gray", vmin=0.0, vmax=1.0, extent=(left, right, bottom, top))
        for feature in features:
            ring = np.asarray(feature["geometry"]["coordinates"][0])
            axis.plot(ring[:, 0], ring[:, 1], color="#e63946", linewidth=1.2)
        axis.set_axis_off()
        figure.tight_layout()
        figure.savefig(output / f"candidates_{tile}.png", dpi=150)
        plt.close(figure)
        area_km2 = inputs.grid.shape[0] * inputs.grid.shape[1] * inputs.grid.cell_m**2 / 1_000_000.0
        total_length = float(sum(candidate.length_m for candidate in candidates))
        results[tile] = {"candidate_count": len(candidates), "total_length_m": total_length, "candidates_per_km2": len(candidates) / area_km2, "total_length_m_per_km2": total_length / area_km2, "valid_area_km2": area_km2, "crs": str(inputs.grid.crs)}
    return results


def run(output: Path) -> dict[str, JsonValue]:
    output.mkdir(parents=True, exist_ok=True)
    injection = _run_injection(output)
    real_tiles = _run_real_tiles(output)
    summary: dict[str, JsonValue] = {"status": "unverified_candidates", "defaults": asdict(RoadRule()), "injection_evaluation": injection, "real_tiles": real_tiles}
    (output / "new_roads_summary.json").write_text(json.dumps(summary, indent=2))
    figure, axis = plt.subplots(figsize=(9, 6))
    sensitivity_values = injection["sensitivity"]
    labels = [key.replace("length=", "").replace("elongation=", "") for key in sensitivity_values]
    recalls = [np.nan if values["recall"] is None else float(values["recall"]) for values in sensitivity_values.values()]
    axis.plot(np.arange(len(recalls)), recalls, marker="o")
    axis.set_xticks(np.arange(len(labels)), labels, rotation=75, ha="right")
    axis.set_ylabel("Recall at 20 cm, 3 m, forest, full")
    figure.tight_layout()
    figure.savefig(output / "recall_curve.png", dpi=150)
    plt.close(figure)
    lines = ["# New forest road candidates", "", "All mapped features are unverified candidates; they are not confirmed roads.", "", "## Recall by depth, width, density, and stratum", "", "| Density | Stratum | Depth (m) | Width (m) | Recall | 95% block-bootstrap interval | Truths |", "|---|---|---:|---:|---:|---:|---:|"]
    recall_rows = injection["by_depth_width_density_stratum"]
    for key, values in sorted(recall_rows.items()):
        density, stratum, depth_part, width_part = str(key).split(":")
        recall = values["recall"]
        interval = "n/a" if values["ci95_low"] is None else f"{float(values['ci95_low']):.3f}–{float(values['ci95_high']):.3f}"
        lines.append(f"| {density} | {stratum} | {depth_part.split('=')[1]} | {width_part.split('=')[1]} | {'n/a' if recall is None else f'{float(recall):.3f}'} | {interval} | {values['truth_count']} |")
    lines.extend(["", "## Candidate precision and false positives", "", "| Density | Precision | False positives | False positives/km² |", "|---|---:|---:|---:|"])
    for density, values in injection["candidate_metrics_by_density"].items():
        precision = "n/a" if values["precision"] is None else f"{float(values['precision']):.3f}"
        lines.append(f"| {density} | {precision} | {values['false_positive_candidates']} | {float(values['false_positives_per_km2']):.3f} |")
    lines.extend(["", "## Sensitivity", "", "Recall for 20 cm depth, 3 m width, full density, forest stratum.", "", "| Minimum length (m) | Minimum elongation | Recall | False positives/km² |", "|---:|---:|---:|---:|"])
    for key, values in sorted(injection["sensitivity"].items()):
        length_part, elongation_part = key.split(":")
        recall = "n/a" if values["recall"] is None else f"{float(values['recall']):.3f}"
        lines.append(f"| {length_part.split('=')[1]} | {elongation_part.split('=')[1]} | {recall} | {float(values['false_positives_per_km2']):.3f} |")
    lines.extend(["", "## Real tiles", "", "| Tile | Candidates | Total length (m) | Candidates/km² | Length (m)/km² |", "|---|---:|---:|---:|---:|"])
    for tile, values in real_tiles.items():
        lines.append(f"| {tile} | {values['candidate_count']} | {float(values['total_length_m']):.1f} | {float(values['candidates_per_km2']):.2f} | {float(values['total_length_m_per_km2']):.1f} |")
    high_depth = injection["high_depth_sanity"]
    candidates_recovered = sum(bool(row["candidate_recovers"]) for row in high_depth)
    lines.extend(["", f"At depth 0.40 m and full density, {candidates_recovered} of {len(high_depth)} polygons detected by the patch-filtered DoD were recovered by a candidate; per-polygon failure reasons are in `new_roads_summary.json`.", "", "Numbers in this report are generated from `new_roads_summary.json`; confidence intervals resample pooled layout:block groups.", ""])
    (output / "RESULTS.md").write_text("\n".join(lines))
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description="Evaluate candidate extraction for new forest roads from ALS DoD.")
    parser.add_argument("--output", type=Path, default=Path("data/results/new_roads"))
    args = parser.parse_args()
    run(args.output)


if __name__ == "__main__":
    main()
