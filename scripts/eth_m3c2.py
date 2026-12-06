from __future__ import annotations

import argparse
import json
from dataclasses import dataclass
from pathlib import Path

import laspy
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import rasterio
from scipy.spatial import cKDTree
from scipy.stats import spearmanr

from scripts import eth_change_dod as dod
from scripts import eth_change_dtm as dtm
from scripts import eth_inject_recover as inject

CORE_CELL_M = 2.0
NORMAL_SCALE_M = 4.0
PROJECTION_SCALE_M = 2.0
PROJECTION_HALF_LENGTH_M = 2.0
MIN_NORMAL_NEIGHBOURS = 5
MIN_PROJECTION_POINTS = 4
CHUNK_POINTS = 1_000_000
DEPTHS = (0.0, 0.05, 0.1, 0.2, 0.4)
WIDTHS = (3.0, 6.0)
RASTER_RESULT_DIRS = {"veluwe": Path("veluwe-1m"), "janowskie": Path("janowskie-2m")}


@dataclass(frozen=True)
class PointCloud:
    xyz: np.ndarray
    gps_time: np.ndarray
    source_id: np.ndarray


@dataclass(frozen=True)
class Projection:
    early_mean: np.ndarray
    early_std: np.ndarray
    early_count: np.ndarray
    late_mean: np.ndarray
    late_std: np.ndarray
    late_count: np.ndarray
    distance: np.ndarray
    normals: np.ndarray
    normal_neighbours: np.ndarray


def read_ground_points(path: Path, bounds: tuple[float, float, float, float] | None = None) -> PointCloud:
    xyz_parts: list[np.ndarray] = []
    gps_parts: list[np.ndarray] = []
    source_parts: list[np.ndarray] = []
    with laspy.open(path) as reader:
        for chunk in reader.chunk_iterator(CHUNK_POINTS):
            classification = np.asarray(chunk.classification)
            keep = classification == dtm.GROUND_CLASS
            x = np.asarray(chunk.x)[keep]
            y = np.asarray(chunk.y)[keep]
            z = np.asarray(chunk.z)[keep]
            if bounds is not None:
                xmin, ymin, xmax, ymax = bounds
                inside = (x >= xmin) & (x <= xmax) & (y >= ymin) & (y <= ymax)
                x, y, z = x[inside], y[inside], z[inside]
                gps = np.asarray(chunk.gps_time)[keep][inside]
                source = np.asarray(chunk.point_source_id)[keep][inside]
            else:
                gps = np.asarray(chunk.gps_time)[keep]
                source = np.asarray(chunk.point_source_id)[keep]
            if x.size:
                xyz_parts.append(np.column_stack((x, y, z)))
                gps_parts.append(gps)
                source_parts.append(source)
    if not xyz_parts:
        raise ValueError(f"No ground points in {path}")
    return PointCloud(np.concatenate(xyz_parts), np.concatenate(gps_parts), np.concatenate(source_parts))


def thin_core_points(xyz: np.ndarray, cell_m: float = CORE_CELL_M) -> np.ndarray:
    if xyz.ndim != 2 or xyz.shape[1] != 3 or cell_m <= 0:
        raise ValueError("xyz must be an N by 3 array and cell_m must be positive")
    cell = np.floor(xyz[:, :2] / cell_m).astype(np.int64)
    centre = (cell.astype(np.float64) + 0.5) * cell_m
    squared_distance = np.sum((xyz[:, :2] - centre) ** 2, axis=1)
    order = np.lexsort((squared_distance, cell[:, 1], cell[:, 0]))
    sorted_cell = cell[order]
    first = np.ones(order.size, dtype=bool)
    first[1:] = np.any(sorted_cell[1:] != sorted_cell[:-1], axis=1)
    return order[first]


def estimate_normals(points: np.ndarray, core: np.ndarray, radius_m: float) -> tuple[np.ndarray, np.ndarray]:
    if radius_m <= 0:
        raise ValueError("radius_m must be positive")
    tree = cKDTree(points[:, :2])
    neighbourhoods = tree.query_ball_point(core[:, :2], radius_m, workers=-1)
    normals = np.full((core.shape[0], 3), np.nan, dtype=np.float64)
    counts = np.fromiter((len(indices) for indices in neighbourhoods), dtype=np.int64, count=core.shape[0])
    for index, neighbours in enumerate(neighbourhoods):
        if len(neighbours) < MIN_NORMAL_NEIGHBOURS:
            continue
        local = points[np.asarray(neighbours, dtype=np.int64)]
        centred = local - local.mean(axis=0)
        _, _, vectors = np.linalg.svd(centred, full_matrices=False)
        normal = vectors[-1]
        normals[index] = normal if normal[2] >= 0 else -normal
    return normals, counts


def project_cloud(
    cloud: np.ndarray,
    core: np.ndarray,
    normals: np.ndarray,
    projection_radius_m: float,
    half_length_m: float = PROJECTION_HALF_LENGTH_M,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    if projection_radius_m <= 0 or half_length_m <= 0:
        raise ValueError("projection dimensions must be positive")
    tree = cKDTree(cloud[:, :2])
    candidates = tree.query_ball_point(core[:, :2], np.hypot(projection_radius_m, half_length_m), workers=-1)
    means = np.full(core.shape[0], np.nan, dtype=np.float64)
    standard_deviations = np.full(core.shape[0], np.nan, dtype=np.float64)
    counts = np.zeros(core.shape[0], dtype=np.int64)
    for index, neighbours in enumerate(candidates):
        normal = normals[index]
        if not np.isfinite(normal).all() or not neighbours:
            continue
        offsets = cloud[np.asarray(neighbours, dtype=np.int64)] - core[index]
        signed = offsets @ normal
        radial = np.linalg.norm(offsets - signed[:, None] * normal, axis=1)
        inside = (radial <= projection_radius_m) & (np.abs(signed) <= half_length_m)
        selected = signed[inside]
        counts[index] = selected.size
        if selected.size:
            means[index] = float(selected.mean())
            standard_deviations[index] = float(selected.std(ddof=1)) if selected.size > 1 else 0.0
    return means, standard_deviations, counts


def lod95(std_early: np.ndarray, count_early: np.ndarray, std_late: np.ndarray, count_late: np.ndarray, registration_m: float) -> np.ndarray:
    if registration_m < 0:
        raise ValueError("registration_m must be nonnegative")
    return 1.96 * np.sqrt(std_early**2 / count_early + std_late**2 / count_late) + registration_m


def compare_clouds(early: np.ndarray, late: np.ndarray, core_indices: np.ndarray, normal_radius_m: float, projection_radius_m: float) -> Projection:
    core = early[core_indices]
    normals, normal_counts = estimate_normals(early, core, normal_radius_m)
    early_mean, early_std, early_count = project_cloud(early, core, normals, projection_radius_m)
    late_mean, late_std, late_count = project_cloud(late, core, normals, projection_radius_m)
    return Projection(early_mean, early_std, early_count, late_mean, late_std, late_count, late_mean - early_mean, normals, normal_counts)


def raster_arrays(site_dir: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray, rasterio.Affine]:
    arrays: list[np.ndarray] = []
    transform: rasterio.Affine | None = None
    for filename in ("dod.tif", "lod95.tif", "change_class_patches.tif"):
        with rasterio.open(site_dir / filename) as source:
            arrays.append(source.read(1))
            if transform is None:
                transform = source.transform
            elif source.transform != transform:
                raise ValueError(f"Raster grid differs in {filename}")
    if transform is None:
        raise ValueError("No raster transform")
    return arrays[0], arrays[1], arrays[2], transform


def sample_rasters(xy: np.ndarray, rasters: tuple[np.ndarray, np.ndarray, np.ndarray, rasterio.Affine]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    dod_array, lod_array, classes, transform = rasters
    cols = np.floor((xy[:, 0] - transform.c) / transform.a).astype(np.int64)
    rows = np.floor((xy[:, 1] - transform.f) / transform.e).astype(np.int64)
    inside = (rows >= 0) & (rows < dod_array.shape[0]) & (cols >= 0) & (cols < dod_array.shape[1])
    sampled_dod = np.full(xy.shape[0], np.nan)
    sampled_lod = np.full(xy.shape[0], np.nan)
    sampled_classes = np.zeros(xy.shape[0], dtype=np.uint8)
    sampled_dod[inside] = dod_array[rows[inside], cols[inside]]
    sampled_lod[inside] = lod_array[rows[inside], cols[inside]]
    sampled_classes[inside] = classes[rows[inside], cols[inside]]
    return sampled_dod, sampled_lod, sampled_classes


def summarize_comparison(core: np.ndarray, projection: Projection, stable: np.ndarray, raster: tuple[np.ndarray, np.ndarray, np.ndarray, rasterio.Affine]) -> tuple[dict[str, object], np.ndarray, np.ndarray]:
    offset_values = projection.distance[stable & np.isfinite(projection.distance)]
    if offset_values.size == 0:
        raise ValueError("No stable core points have valid M3C2 distances")
    stable_offset = float(np.median(offset_values))
    corrected = projection.distance - stable_offset
    stable_corrected = corrected[stable & np.isfinite(corrected)]
    registration = dtm.nmad(stable_corrected)
    has_counts = (projection.early_count > 0) & (projection.late_count > 0)
    lod = np.full(core.shape[0], np.nan)
    lod[has_counts] = lod95(
        projection.early_std[has_counts],
        projection.early_count[has_counts],
        projection.late_std[has_counts],
        projection.late_count[has_counts],
        registration,
    )
    sufficient = (projection.early_count >= MIN_PROJECTION_POINTS) & (projection.late_count >= MIN_PROJECTION_POINTS) & np.isfinite(corrected) & np.isfinite(lod)
    m3c2_significant = sufficient & (np.abs(corrected) > lod)
    raster_dod, raster_lod, raster_class = sample_rasters(core[:, :2], raster)
    raster_valid = np.isfinite(raster_dod) & np.isfinite(raster_lod)
    dod_significant = raster_valid & (raster_class >= 2)
    comparable = sufficient & raster_valid
    correlation = spearmanr(corrected[comparable], raster_dod[comparable]) if comparable.sum() > 1 else None
    count = core.shape[0]
    summary: dict[str, object] = {
        "core_points": count,
        "normal_skipped_fewer_than_five_neighbours": int((projection.normal_neighbours < MIN_NORMAL_NEIGHBOURS).sum()),
        "stable_core_points": int(stable.sum()),
        "stable_offset_m": stable_offset,
        "registration_nmad_m": registration,
        "insufficient_projection_points": int((~sufficient).sum()),
        "m3c2_significant_pct": 100 * float(m3c2_significant.mean()),
        "dod_significant_pct": 100 * float(dod_significant.mean()),
        "both_significant_pct": 100 * float((m3c2_significant & dod_significant).mean()),
        "insufficient_pct": 100 * float((~sufficient).mean()),
        "spearman_rho": None if correlation is None else float(correlation.statistic),
        "spearman_pvalue": None if correlation is None else float(correlation.pvalue),
        "spearman_n": int(comparable.sum()),
        "dod_nodata_m3c2_value_pct": 100 * float((~raster_valid & np.isfinite(corrected)).mean()),
        "m3c2_lod95_m": {"median": float(np.nanmedian(lod)), "p05": float(np.nanpercentile(lod, 5)), "p95": float(np.nanpercentile(lod, 95))},
    }
    return summary, corrected, lod


def _process_epoch(path: Path, grid: dtm.Grid, roads: list[inject.Road] | None, probability: float, seed: int, bounds: tuple[float, float, float, float] | None) -> np.ndarray:
    parts: list[np.ndarray] = []
    with laspy.open(path) as reader:
        for chunk in reader.chunk_iterator(CHUNK_POINTS):
            classification = np.asarray(chunk.classification)
            keep = classification == dtm.GROUND_CLASS
            x = np.asarray(chunk.x)[keep]
            y = np.asarray(chunk.y)[keep]
            z = np.asarray(chunk.z)[keep]
            gps = np.asarray(chunk.gps_time)[keep]
            source = np.asarray(chunk.point_source_id)[keep]
            inside = np.ones(x.size, dtype=bool)
            if bounds is not None:
                xmin, ymin, xmax, ymax = bounds
                inside = (x >= xmin) & (x <= xmax) & (y >= ymin) & (y <= ymax)
            x, y, z, gps, source = x[inside], y[inside], z[inside], gps[inside], source[inside]
            if roads is not None:
                z = inject.inject_points(x, y, z, np.full(z.size, dtm.GROUND_CLASS), roads, grid)
            if roads is not None and probability < 1:
                selected = inject.thin_pulses(gps, source, probability, seed)
                x, y, z = x[selected], y[selected], z[selected]
            if x.size:
                parts.append(np.column_stack((x, y, z)))
    if not parts:
        raise ValueError(f"No ground points in {path} within crop")
    return np.concatenate(parts)


def _inject_loaded_points(
    original: PointCloud,
    roads: list[inject.Road],
    grid: dtm.Grid,
    probability: float,
    seed: int,
) -> np.ndarray:
    xyz = inject.inject_points(
        original.xyz[:, 0],
        original.xyz[:, 1],
        original.xyz[:, 2],
        np.full(original.xyz.shape[0], dtm.GROUND_CLASS),
        roads,
        grid,
    )
    if probability < 1:
        keep = inject.thin_pulses(original.gps_time, original.source_id, probability, seed)
        return np.column_stack((original.xyz[keep, :2], xyz[keep]))
    return np.column_stack((original.xyz[:, :2], xyz))


def _crop_bounds(paths: list[Path], crop_m: float | None) -> tuple[float, float, float, float] | None:
    if crop_m is None:
        return None
    if crop_m <= 0:
        raise ValueError("crop_m must be positive")
    grid = dtm.common_grid(paths, 1.0)
    centre_x = grid.x0 + grid.cols / 2.0
    centre_y = grid.y1 - grid.rows / 2.0
    half = crop_m / 2.0
    return centre_x - half, centre_y - half, centre_x + half, centre_y + half


def _rasterize_points(points: np.ndarray, grid: dtm.Grid) -> dtm.GroundRaster:
    size = grid.rows * grid.cols
    cols = np.floor((points[:, 0] - grid.x0) / grid.cell).astype(np.int64)
    rows = np.floor((grid.y1 - points[:, 1]) / grid.cell).astype(np.int64)
    inside = (rows >= 0) & (rows < grid.rows) & (cols >= 0) & (cols < grid.cols)
    indices = rows[inside] * grid.cols + cols[inside]
    counts = np.bincount(indices, minlength=size)
    sums = np.bincount(indices, weights=points[inside, 2], minlength=size)
    means = np.full(size, np.nan)
    valid = counts > 0
    means[valid] = sums[valid] / counts[valid]
    return dtm.GroundRaster(means.reshape(grid.rows, grid.cols), counts.reshape(grid.rows, grid.cols))


def _canopy_slope(path: Path, early_raster: dtm.GroundRaster, grid: dtm.Grid, bounds: tuple[float, float, float, float]) -> tuple[np.ndarray, np.ndarray]:
    canopy = np.full((grid.rows, grid.cols), -np.inf)
    with laspy.open(path) as reader:
        for chunk in reader.chunk_iterator(CHUNK_POINTS):
            x, y, z = np.asarray(chunk.x), np.asarray(chunk.y), np.asarray(chunk.z)
            xmin, ymin, xmax, ymax = bounds
            inside = (x >= xmin) & (x <= xmax) & (y >= ymin) & (y <= ymax)
            x, y, z = x[inside], y[inside], z[inside]
            cols = np.floor((x - grid.x0) / grid.cell).astype(int)
            rows = np.floor((grid.y1 - y) / grid.cell).astype(int)
            valid = (rows >= 0) & (rows < grid.rows) & (cols >= 0) & (cols < grid.cols)
            heights = z[valid] - early_raster.mean_z[rows[valid], cols[valid]]
            finite = np.isfinite(heights)
            np.maximum.at(canopy, (rows[valid][finite], cols[valid][finite]), heights[finite])
    canopy[~np.isfinite(canopy)] = np.nan
    slope = dtm.slope_deg(early_raster.mean_z, grid.cell)
    return canopy, slope


def _run_injections(
    early_path: Path,
    late_path: Path,
    early: np.ndarray,
    core: np.ndarray,
    normals: np.ndarray,
    normal_counts: np.ndarray,
    stable_offset: float,
    registration: float,
    grid: dtm.Grid,
    bounds: tuple[float, float, float, float],
    raster_root: Path,
    seed: int,
) -> dict[str, object]:
    early_raster = _rasterize_points(early, grid)
    canopy, slope = _canopy_slope(late_path, early_raster, grid, bounds)
    roads = inject.generate_polygons(bounds, WIDTHS, seed, canopy, slope, grid, 0)
    late_original = read_ground_points(late_path, bounds)
    stable_base = dtm.stable_mask(early_raster, _rasterize_points(late_original.xyz, grid), grid.cell)
    probability = min(1.0, 3.5 / float(np.median(early_raster.count[stable_base])))
    summary_path = raster_root / "inject" / "recovery_summary.json"
    raster_summary = json.loads(summary_path.read_text())
    output: dict[str, object] = {"layout_seed": seed, "polygons_total": len(roads), "densities": {}}
    core_tree = cKDTree(core[:, :2])
    rows_by_density: dict[str, list[dict[str, object]]] = {"full": [], "thinned": []}
    for density in ("full", "thinned"):
        density_probability = 1.0 if density == "full" else probability
        for depth in DEPTHS:
            adjusted = [inject.Road(road.polygon, road.depth, road.width, road.block_id, road.stratum, road.mean_slope_deg) for road in roads]
            if depth != 0:
                adjusted = [inject.Road(road.polygon, depth, road.width, road.block_id, road.stratum, road.mean_slope_deg) for road in adjusted]
            late = _inject_loaded_points(late_original, adjusted, grid, density_probability, seed + 17)
            changed_projection = project_cloud(late, core, normals, PROJECTION_SCALE_M / 2.0)
            early_projection = project_cloud(early, core, normals, PROJECTION_SCALE_M / 2.0)
            distance = changed_projection[0] - early_projection[0] - stable_offset
            lod = lod95(
                early_projection[1],
                early_projection[2],
                changed_projection[1],
                changed_projection[2],
                registration,
            )
            enough = (
                (normal_counts >= MIN_NORMAL_NEIGHBOURS)
                & (early_projection[2] >= MIN_PROJECTION_POINTS)
                & (changed_projection[2] >= MIN_PROJECTION_POINTS)
            )
            significant_lowering = enough & (distance < -lod)
            for index, road in enumerate(roads):
                if road.depth != depth:
                    continue
                candidate_indices = np.asarray(core_tree.query_ball_point(road.polygon.centroid, 60.0, workers=-1), dtype=np.int64)
                inside = road.polygon.covers(core[candidate_indices, 0], core[candidate_indices, 1])
                selected = candidate_indices[inside]
                sufficient = selected[enough[selected]]
                detected = bool(sufficient.size and float(significant_lowering[sufficient].mean()) >= 0.5)
                rows_by_density[density].append({"polygon_id": index, "depth_m": depth, "width_m": road.width, "block_id": road.block_id, "detected": int(detected), "stratum": road.stratum})
    raster_cells = raster_summary["cells"]
    densities: dict[str, object] = {}
    for density, rows in rows_by_density.items():
        density_results: dict[str, object] = {}
        for width in WIDTHS:
            for stratum in ("forest", "open"):
                curves: list[dict[str, object]] = []
                for depth in DEPTHS:
                    selected = [row for row in rows if row["depth_m"] == depth and row["width_m"] == width and row["stratum"] == stratum]
                    if selected:
                        estimate, lower, upper = inject.block_bootstrap(selected, seed + 97)
                        rate: float | None = estimate
                        ci: list[float | None] = [lower, upper]
                    else:
                        rate, ci = None, [None, None]
                    key = f"{depth:.2f}|{width:g}|{density}|{stratum}"
                    raster_cell = raster_cells.get(key, {})
                    curves.append({"depth_m": depth, "m3c2_detection_rate": rate, "m3c2_ci95": ci, "m3c2_n_polygons": len(selected), "raster_detection_rate": raster_cell.get("detection_rate"), "raster_ci95": raster_cell.get("ci95"), "raster_n_polygons": raster_cell.get("n_polygons", 0)})
                density_results[f"{width:g}|{stratum}"] = curves
        densities[density] = density_results
    output["densities"] = densities
    return output


def _write_outputs(out: Path, summaries: dict[str, object], plot_data: list[tuple[str, np.ndarray, np.ndarray, dict[str, object]]]) -> None:
    out.mkdir(parents=True, exist_ok=True)
    (out / "m3c2_summary.json").write_text(json.dumps(summaries, indent=2, allow_nan=False))
    figure, axes = plt.subplots(1, 2, figsize=(14, 6))
    for site, m3c2_distance, dod_distance, injection_summary in plot_data:
        finite = np.isfinite(m3c2_distance) & np.isfinite(dod_distance)
        axes[0].scatter(dod_distance[finite], m3c2_distance[finite], s=3, alpha=0.25, label=site)
        density_data = injection_summary.get("densities", {})
        if isinstance(density_data, dict):
            for density, widths in density_data.items():
                if not isinstance(widths, dict):
                    continue
                for width_stratum, curve in widths.items():
                    if not width_stratum.endswith("|forest") or not isinstance(curve, list):
                        continue
                    values = [item for item in curve if isinstance(item, dict) and item["m3c2_detection_rate"] is not None]
                    if values:
                        label = f"{width_stratum.split('|')[0]} m, {density} M3C2"
                        axes[1].plot([item["depth_m"] for item in values], [item["m3c2_detection_rate"] for item in values], marker="o", label=label)
                        axes[1].plot([item["depth_m"] for item in values], [item["raster_detection_rate"] for item in values], marker="x", linestyle="--", label=f"{width_stratum.split('|')[0]} m, {density} DoD")
    axes[0].set_xlabel("Raster DoD (m)")
    axes[0].set_ylabel("M3C2 distance (m)")
    axes[0].legend()
    axes[1].set_xlabel("Injected depth (m)")
    axes[1].set_ylabel("Forest detection rate")
    axes[1].legend(fontsize=7)
    figure.tight_layout()
    figure.savefig(out / "m3c2_vs_dod.png", dpi=160)
    plt.close(figure)
    lines = ["# M3C2 versus raster DoD", "", "Numbers below are generated from `m3c2_summary.json`.", ""]
    for site, entry in summaries.items():
        if not isinstance(entry, dict):
            continue
        comparison = entry["comparison"]
        lines.extend([f"## {site}", "", f"- Core points: {comparison['core_points']}", f"- M3C2 significant: {comparison['m3c2_significant_pct']:.2f}%", f"- DoD significant: {comparison['dod_significant_pct']:.2f}%", f"- Significant in both: {comparison['both_significant_pct']:.2f}%", f"- Insufficient M3C2 support: {comparison['insufficient_pct']:.2f}%", f"- Spearman rho: {comparison['spearman_rho']}", f"- DoD no-data coverage gain: {comparison['dod_nodata_m3c2_value_pct']:.2f}%", ""])
    (out / "RESULTS.md").write_text("\n".join(lines))


def run(raw_dir: Path, out: Path, normal_scale: float, projection_scale: float, crop_m: float | None) -> dict[str, object]:
    site_specs = {
        "veluwe": ("ahn-veluwe-177000_454000/AHN3_C_177000_454000.COPC.LAZ", "ahn-veluwe-177000_454000/AHN6_2025_C_177000_454000.COPC.LAZ", "EPSG:28992", 1.0),
        "janowskie": ("gugik-M-34-57-B-b-1-4-2-2013/5406_514269_M-34-57-B-b-1-4-2.laz", "gugik-M-34-57-B-b-1-4-2-2025/83501_1762551_M-34-57-B-b-1-4-2.laz", "EPSG:2180", 2.0),
    }
    summaries: dict[str, object] = {}
    plot_data: list[tuple[str, np.ndarray, np.ndarray, dict[str, object]]] = []
    result_root = raw_dir.parent / "results"
    for site, (early_relative, late_relative, crs, cell_m) in site_specs.items():
        early_path, late_path = raw_dir / early_relative, raw_dir / late_relative
        bounds = _crop_bounds([early_path, late_path], crop_m)
        grid = dtm.common_grid([early_path, late_path], cell_m)
        if bounds is not None:
            xmin, ymin, xmax, ymax = bounds
            col0 = max(0, int(np.floor((xmin - grid.x0) / cell_m)))
            col1 = min(grid.cols, int(np.ceil((xmax - grid.x0) / cell_m)))
            row0 = max(0, int(np.floor((grid.y1 - ymax) / cell_m)))
            row1 = min(grid.rows, int(np.ceil((grid.y1 - ymin) / cell_m)))
            grid = dtm.Grid(grid.x0 + col0 * cell_m, grid.y1 - row0 * cell_m, cell_m, col1 - col0, row1 - row0)
        early = read_ground_points(early_path, bounds).xyz
        late = read_ground_points(late_path, bounds).xyz
        indices = thin_core_points(early)
        core = early[indices]
        projection = compare_clouds(early, late, indices, normal_scale / 2.0, projection_scale / 2.0)
        early_raster, late_raster = _rasterize_points(early, grid), _rasterize_points(late, grid)
        stable_grid = dtm.stable_mask(early_raster, late_raster, cell_m)
        stable_rows = np.floor((grid.y1 - core[:, 1]) / cell_m).astype(int)
        stable_cols = np.floor((core[:, 0] - grid.x0) / cell_m).astype(int)
        in_grid = (stable_rows >= 0) & (stable_rows < grid.rows) & (stable_cols >= 0) & (stable_cols < grid.cols)
        stable_core = np.zeros(core.shape[0], dtype=bool)
        stable_core[in_grid] = stable_grid[stable_rows[in_grid], stable_cols[in_grid]]
        site_result_dir = result_root / RASTER_RESULT_DIRS[site]
        site_rasters = raster_arrays(site_result_dir)
        comparison, corrected, lod = summarize_comparison(core, projection, stable_core, site_rasters)
        site_injection: dict[str, object] = {"layout_seed": 0, "polygons_total": 0, "densities": {}}
        if site == "veluwe":
            site_injection = _run_injections(
                early_path,
                late_path,
                early,
                core,
                projection.normals,
                projection.normal_neighbours,
                float(comparison["stable_offset_m"]),
                float(comparison["registration_nmad_m"]),
                grid,
                bounds or (grid.x0, grid.y1 - grid.rows * cell_m, grid.x0 + grid.cols * cell_m, grid.y1),
                result_root,
                0,
            )
        summaries[site] = {"early": str(early_path), "late": str(late_path), "crs": crs, "raster_cell_m": cell_m, "core_cell_m": CORE_CELL_M, "normal_scale_m": normal_scale, "projection_scale_m": projection_scale, "crop_m": crop_m, "comparison": comparison, "injection": site_injection}
        raster_values = sample_rasters(core[:, :2], site_rasters)[0]
        plot_data.append((site, corrected, raster_values, site_injection))
    _write_outputs(out, summaries, plot_data)
    return summaries


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--raw-dir", type=Path, default=Path("data/raw"))
    parser.add_argument("--out", type=Path, default=Path("data/results/m3c2"))
    parser.add_argument("--normal-scale", type=float, default=NORMAL_SCALE_M)
    parser.add_argument("--projection-scale", type=float, default=PROJECTION_SCALE_M)
    parser.add_argument("--crop-m", type=float)
    arguments = parser.parse_args()
    print(json.dumps(run(arguments.raw_dir, arguments.out, arguments.normal_scale, arguments.projection_scale, arguments.crop_m), indent=2))


if __name__ == "__main__":
    main()
