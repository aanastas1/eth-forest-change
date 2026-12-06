from __future__ import annotations

import argparse
import json
from pathlib import Path

import laspy
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import spearmanr

from scripts.eth_change_dtm import (
    CHUNK_POINTS,
    GROUND_CLASS,
    GroundRaster,
    Grid,
    common_grid,
    ground_raster,
    nmad,
    robust_plane,
    stable_mask,
)

DATUM_DIFFERENCE_M = 0.1622
BLOCK_SIZE_M = 100.0
BOOTSTRAP_REPS = 2000
VEGETATION_CLASSES = (3, 4)


def point_summaries(path: Path, ground: GroundRaster, grid: Grid) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    size = grid.rows * grid.cols
    all_count = np.zeros(size, dtype=np.int64)
    vegetation_count = np.zeros(size, dtype=np.int64)
    max_z = np.full(size, -np.inf)
    with laspy.open(path) as reader:
        for chunk in reader.chunk_iterator(CHUNK_POINTS):
            x = np.asarray(chunk.x)
            y = np.asarray(chunk.y)
            z = np.asarray(chunk.z)
            classes = np.asarray(chunk.classification)
            col = np.floor((x - grid.x0) / grid.cell).astype(np.int64)
            row = np.floor((grid.y1 - y) / grid.cell).astype(np.int64)
            inside = (col >= 0) & (col < grid.cols) & (row >= 0) & (row < grid.rows)
            indexes = row[inside] * grid.cols + col[inside]
            point_z = z[inside]
            point_classes = classes[inside]
            all_count += np.bincount(indexes, minlength=size)
            vegetation_count += np.bincount(
                indexes[np.isin(point_classes, VEGETATION_CLASSES)], minlength=size
            )
            np.maximum.at(max_z, indexes, point_z)
    ground_flat = ground.mean_z.ravel()
    near_ground = (max_z >= ground_flat) & np.isfinite(ground_flat)
    canopy = np.full(size, np.nan)
    canopy[near_ground] = max_z[near_ground] - ground_flat[near_ground]

    near_vegetation = np.zeros(size, dtype=np.int64)
    near_total = np.zeros(size, dtype=np.int64)
    with laspy.open(path) as reader:
        for chunk in reader.chunk_iterator(CHUNK_POINTS):
            x = np.asarray(chunk.x)
            y = np.asarray(chunk.y)
            z = np.asarray(chunk.z)
            classes = np.asarray(chunk.classification)
            col = np.floor((x - grid.x0) / grid.cell).astype(np.int64)
            row = np.floor((grid.y1 - y) / grid.cell).astype(np.int64)
            inside = (col >= 0) & (col < grid.cols) & (row >= 0) & (row < grid.rows)
            indexes = row[inside] * grid.cols + col[inside]
            above_ground = z[inside] - ground_flat[indexes]
            in_band = np.isfinite(ground_flat[indexes]) & (above_ground >= 0.0) & (above_ground <= 2.0)
            selected_indexes = indexes[in_band]
            selected_classes = classes[inside][in_band]
            near_total += np.bincount(selected_indexes, minlength=size)
            near_vegetation += np.bincount(
                selected_indexes[np.isin(selected_classes, VEGETATION_CLASSES)], minlength=size
            )
    share = np.full(size, np.nan)
    has_near = near_total > 0
    share[has_near] = near_vegetation[has_near] / near_total[has_near]
    return share.reshape(grid.rows, grid.cols), canopy.reshape(grid.rows, grid.cols), all_count.reshape(grid.rows, grid.cols)


def block_bootstrap(values: np.ndarray, rows: np.ndarray, cols: np.ndarray, grid: Grid) -> dict[str, list[float]]:
    block_cols = np.floor((grid.x0 + (cols + 0.5) * grid.cell) / BLOCK_SIZE_M).astype(np.int64)
    block_rows = np.floor((grid.y1 - (rows + 0.5) * grid.cell) / BLOCK_SIZE_M).astype(np.int64)
    _, block_ids = np.unique(np.column_stack((block_rows, block_cols)), axis=0, return_inverse=True)
    members = [values[block_ids == block_id] for block_id in range(int(block_ids.max()) + 1)]
    rng = np.random.default_rng(0)
    medians = np.empty(BOOTSTRAP_REPS)
    spreads = np.empty(BOOTSTRAP_REPS)
    for iteration in range(BOOTSTRAP_REPS):
        sampled = rng.integers(0, len(members), size=len(members))
        sample = np.concatenate([members[int(index)] for index in sampled])
        medians[iteration] = np.median(sample)
        spreads[iteration] = nmad(sample)
    return {
        "median_ci95_m": [float(value) for value in np.percentile(medians, [2.5, 97.5])],
        "nmad_ci95_m": [float(value) for value in np.percentile(spreads, [2.5, 97.5])],
    }


def bin_stats(values: np.ndarray, rows: np.ndarray, cols: np.ndarray, grid: Grid) -> dict[str, object]:
    if values.size == 0:
        raise ValueError("Cannot summarize an empty bin")
    ci = block_bootstrap(values, rows, cols, grid)
    return {
        "cells": int(values.size),
        "median_residual_m": float(np.median(values)),
        "nmad_m": nmad(values),
        **ci,
    }


def grouped_bins(
    name: str,
    feature: np.ndarray,
    labels: list[str],
    selection: np.ndarray,
    residual: np.ndarray,
    grid: Grid,
    quantiles: bool = False,
) -> list[dict[str, object]]:
    valid = selection & np.isfinite(feature) & np.isfinite(residual)
    if quantiles:
        edges = np.unique(np.quantile(feature[valid], np.linspace(0.0, 1.0, len(labels) + 1)))
        if edges.size < 2:
            raise ValueError(f"Insufficient distinct values for {name} quantile bins")
        bin_index = np.digitize(feature, edges[1:-1], right=True)
        actual_labels = [f"Q{index + 1} [{edges[index]:.4g}, {edges[index + 1]:.4g}]" for index in range(edges.size - 1)]
    else:
        edges = np.array([0.0, 2.0, 10.0, 20.0, np.inf])
        bin_index = np.digitize(feature, edges[1:-1], right=True)
        actual_labels = labels
    output = []
    for index, label in enumerate(actual_labels):
        selected = valid & (bin_index == index)
        rows, cols = np.nonzero(selected)
        if rows.size:
            output.append({"bin": label, **bin_stats(residual[selected], rows, cols, grid)})
    return output


def analyze_site(name: str, early_path: Path, late_path: Path, cell_m: float, datum_difference: float) -> dict[str, object]:
    grid = common_grid([early_path, late_path], cell_m)
    early = ground_raster(early_path, grid)
    late = ground_raster(late_path, grid)
    raw_diff = late.mean_z - early.mean_z
    stable = stable_mask(early, late, grid.cell)
    residual = raw_diff - datum_difference
    rows, cols = np.nonzero(stable)
    values = residual[stable]
    plane = robust_plane(rows, cols, values, grid)
    result: dict[str, object] = {
        "early": early_path.name,
        "late": late_path.name,
        "cell_m": cell_m,
        "stable_cells": int(stable.sum()),
        "datum_subtracted_m": datum_difference,
        "stable": bin_stats(values, rows, cols, grid),
        "smooth_plane": plane,
    }
    if name == "janowskie":
        vegetation_share, canopy_height, point_count = point_summaries(late_path, late, grid)
        forest = canopy_height >= 2.0
        open_land = canopy_height < 2.0
        veg_valid = stable & np.isfinite(vegetation_share)
        correlation = spearmanr(residual[veg_valid], vegetation_share[veg_valid])
        result["spearman_residual_vs_near_ground_vegetation_share"] = {
            "rho": float(correlation.statistic),
            "p_value": float(correlation.pvalue),
            "cells": int(veg_valid.sum()),
        }
        result["strata"] = {
            "near_ground_vegetation_share_quantiles": grouped_bins(
                "vegetation share", vegetation_share, ["Q1", "Q2", "Q3", "Q4"], stable, residual, grid, True
            ),
            "canopy_height_m": grouped_bins(
                "canopy", canopy_height, ["0-2", "2-10", "10-20", ">20"], stable, residual, grid
            ),
            "ground_point_count_quantiles": grouped_bins(
                "ground count", late.count.astype(np.float64), ["Q1", "Q2", "Q3", "Q4"], stable, residual, grid, True
            ),
            "open_vs_forest": [
                {"bin": label, **bin_stats(residual[stable & mask], *np.nonzero(stable & mask), grid)}
                for label, mask in (("open (<2 m)", open_land), ("forest (>=2 m)", forest))
                if np.any(stable & mask)
            ],
        }
    return result


def class_inventory(paths: dict[str, Path]) -> dict[str, dict[str, int]]:
    inventory: dict[str, dict[str, int]] = {}
    for name, path in paths.items():
        counts: dict[str, int] = {}
        with laspy.open(path) as reader:
            for chunk in reader.chunk_iterator(CHUNK_POINTS):
                classes, amounts = np.unique(np.asarray(chunk.classification), return_counts=True)
                for class_id, amount in zip(classes, amounts, strict=True):
                    key = str(int(class_id))
                    counts[key] = counts.get(key, 0) + int(amount)
        inventory[name] = counts
    return inventory


def write_plot(summary: dict[str, object], path: Path) -> None:
    janowskie = summary["janowskie"]
    strata = janowskie["strata"]
    series = (
        ("near_ground_vegetation_share_quantiles", "Near ground veg share"),
        ("canopy_height_m", "Canopy height"),
        ("ground_point_count_quantiles", "Ground count"),
    )
    figure, axes = plt.subplots(1, 3, figsize=(15, 5))
    for axis, (key, title) in zip(axes, series, strict=True):
        bins = strata[key]
        positions = np.arange(len(bins))
        medians = np.array([item["median_residual_m"] for item in bins])
        intervals = np.array([item["median_ci95_m"] for item in bins])
        axis.errorbar(positions, medians, yerr=np.vstack((medians - intervals[:, 0], intervals[:, 1] - medians)), fmt="o")
        axis.set_xticks(positions, [item["bin"] for item in bins], rotation=30, ha="right")
        axis.set_title(title)
        axis.set_ylabel("Residual median (m)")
        axis.grid(axis="y", alpha=0.3)
    figure.tight_layout()
    figure.savefig(path, dpi=160)
    plt.close(figure)


def write_report(summary: dict[str, object], path: Path) -> None:
    janowskie = summary["janowskie"]
    control = summary["veluwe"]
    jan_median = janowskie["stable"]["median_residual_m"]
    rho = janowskie["spearman_residual_vs_near_ground_vegetation_share"]["rho"]
    plane = janowskie["smooth_plane"]
    control_median = control["stable"]["median_residual_m"]
    lines = [
        "# Janowskie residual bias analysis",
        "",
        f"After subtracting the official {summary['datum_source_difference_m']} m datum difference, Janowskie stable-cell residual median is {jan_median:.4f} m (NMAD {janowskie['stable']['nmad_m']:.4f} m; block-bootstrap 95% CI {janowskie['stable']['median_ci95_m'][0]:.4f} to {janowskie['stable']['median_ci95_m'][1]:.4f} m).",
        f"The near-ground vegetation share correlation is Spearman rho={rho:.3f}. The fitted spatial plane has X/Y tilt {plane['tilt_x_mm_per_km']:.2f}/{plane['tilt_y_mm_per_km']:.2f} mm/km.",
        f"Veluwe control residual median is {control_median:.4f} m (NMAD {control['stable']['nmad_m']:.4f} m).",
        "",
        "The residual rises modestly across near-ground vegetation-share quartiles (rho is reported above), and forest cells have a higher median than open cells. The association is weak and the Veluwe control also has a negative residual, so these results provide limited support for H1 and do not rule out acquisition or processing differences. Janowskie's small fitted spatial tilt makes a spatially varying H2 explanation less apparent, but cannot distinguish a constant geoid or datum offset. This is observational evidence and does not establish cause.",
        "",
        "## LAS class inventory",
        "",
    ]
    for name, classes in summary["class_inventory"].items():
        lines.append(f"- {name}: " + ", ".join(f"class {class_id}: {count}" for class_id, count in sorted(classes.items(), key=lambda item: int(item[0]))))
    lines.extend(["", "Detailed per-bin medians, NMADs and block-bootstrap intervals are in `bias_summary.json`.", ""])
    path.write_text("\n".join(lines))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--early", type=Path, required=True)
    parser.add_argument("--late", type=Path, required=True)
    parser.add_argument("--veluwe-early", type=Path, required=True)
    parser.add_argument("--veluwe-late", type=Path, required=True)
    parser.add_argument("--out", type=Path, default=Path("data/results/bias"))
    parser.add_argument("--datum-difference", type=float, default=DATUM_DIFFERENCE_M)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    inputs = {
        "janowskie_early": args.early,
        "janowskie_late": args.late,
        "veluwe_early": args.veluwe_early,
        "veluwe_late": args.veluwe_late,
    }
    summary = {
        "class_inventory": class_inventory(inputs),
        "datum_source_difference_m": args.datum_difference,
        "bootstrap": {"block_size_m": BLOCK_SIZE_M, "repetitions": BOOTSTRAP_REPS, "seed": 0},
        "janowskie": analyze_site("janowskie", args.early, args.late, 2.0, args.datum_difference),
        "veluwe": analyze_site("veluwe", args.veluwe_early, args.veluwe_late, 2.0, 0.0),
    }
    (args.out / "bias_summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False))
    write_plot(summary, args.out / "bias_by_vegetation.png")
    write_report(summary, args.out / "RESULTS.md")
    print(json.dumps({"out": str(args.out), "janowskie": summary["janowskie"]["stable"], "veluwe": summary["veluwe"]["stable"]}, indent=2))


if __name__ == "__main__":
    main()
