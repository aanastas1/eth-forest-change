from __future__ import annotations

import argparse
import json
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, TypeAlias

import laspy
import numpy as np
import rasterio
from rasterio.transform import from_origin

GROUND_CLASS = 2
CHUNK_POINTS = 5_000_000
STABLE_MAX_SLOPE_DEG = 5.0
STABLE_MIN_GROUND_POINTS = 2


@dataclass(frozen=True)
class Grid:
    x0: float
    y1: float
    cell: float
    cols: int
    rows: int

    def transform(self) -> rasterio.Affine:
        return from_origin(self.x0, self.y1, self.cell, self.cell)


@dataclass(frozen=True)
class GroundRaster:
    mean_z: np.ndarray
    count: np.ndarray


def common_grid(paths: list[Path], cell: float) -> Grid:
    mins = []
    maxs = []
    for path in paths:
        with laspy.open(path) as reader:
            mins.append(reader.header.mins[:2])
            maxs.append(reader.header.maxs[:2])
    x0 = np.floor(max(m[0] for m in mins) / cell) * cell
    y0 = np.floor(max(m[1] for m in mins) / cell) * cell
    x1 = np.ceil(min(m[0] for m in maxs) / cell) * cell
    y1 = np.ceil(min(m[1] for m in maxs) / cell) * cell
    return Grid(float(x0), float(y1), cell, int(round((x1 - x0) / cell)), int(round((y1 - y0) / cell)))


PointTransform: TypeAlias = Callable[
    [np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray],
    tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray],
]


def ground_raster(path: Path, grid: Grid, point_transform: PointTransform | None = None) -> GroundRaster:
    size = grid.rows * grid.cols
    z_sum = np.zeros(size, dtype=np.float64)
    count = np.zeros(size, dtype=np.int64)
    with laspy.open(path) as reader:
        for chunk in reader.chunk_iterator(CHUNK_POINTS):
            x_all, y_all, z_all = np.asarray(chunk.x), np.asarray(chunk.y), np.asarray(chunk.z)
            classification = np.asarray(chunk.classification)
            if point_transform is not None:
                x_all, y_all, z_all, classification, keep = point_transform(
                    x_all, y_all, z_all, classification, np.asarray(chunk.gps_time), np.asarray(chunk.point_source_id)
                )
                x_all, y_all, z_all, classification = x_all[keep], y_all[keep], z_all[keep], classification[keep]
            ground = classification == GROUND_CLASS
            x = x_all[ground]
            y = y_all[ground]
            z = z_all[ground]
            col = np.floor((x - grid.x0) / grid.cell).astype(np.int64)
            row = np.floor((grid.y1 - y) / grid.cell).astype(np.int64)
            inside = (col >= 0) & (col < grid.cols) & (row >= 0) & (row < grid.rows)
            index = row[inside] * grid.cols + col[inside]
            z_sum += np.bincount(index, weights=z[inside], minlength=size)
            count += np.bincount(index, minlength=size)
    mean_z = np.full(size, np.nan)
    has_points = count > 0
    mean_z[has_points] = z_sum[has_points] / count[has_points]
    return GroundRaster(mean_z.reshape(grid.rows, grid.cols), count.reshape(grid.rows, grid.cols))


def slope_deg(dtm: np.ndarray, cell: float) -> np.ndarray:
    dz_dy, dz_dx = np.gradient(dtm, cell)
    return np.degrees(np.arctan(np.hypot(dz_dx, dz_dy)))


def stable_mask(
    early: GroundRaster,
    late: GroundRaster,
    cell: float,
    max_slope_deg: float = STABLE_MAX_SLOPE_DEG,
    min_ground_points: int = STABLE_MIN_GROUND_POINTS,
) -> np.ndarray:
    return (
        np.isfinite(late.mean_z - early.mean_z)
        & (slope_deg(late.mean_z, cell) < max_slope_deg)
        & (early.count >= min_ground_points)
        & (late.count >= min_ground_points)
    )


def nmad(values: np.ndarray) -> float:
    return float(1.4826 * np.median(np.abs(values - np.median(values))))


def robust_plane(rows: np.ndarray, cols: np.ndarray, values: np.ndarray, grid: Grid) -> dict[str, float]:
    x = grid.x0 + (cols + 0.5) * grid.cell
    y = grid.y1 - (rows + 0.5) * grid.cell
    xc = x - x.mean()
    yc = y - y.mean()
    keep = np.ones(values.size, dtype=bool)
    coef = np.zeros(3)
    for _ in range(5):
        design = np.column_stack([np.ones(keep.sum()), xc[keep], yc[keep]])
        coef = np.linalg.lstsq(design, values[keep], rcond=None)[0]
        residual = values - (coef[0] + coef[1] * xc + coef[2] * yc)
        keep = np.abs(residual - np.median(residual)) <= 3 * nmad(residual)
    return {
        "offset_m": float(coef[0]),
        "tilt_x_mm_per_km": float(coef[1] * 1e6),
        "tilt_y_mm_per_km": float(coef[2] * 1e6),
        "inliers": int(keep.sum()),
    }


def write_raster(path: Path, array: np.ndarray, grid: Grid, crs: str) -> None:
    with rasterio.open(
        path,
        "w",
        driver="GTiff",
        height=grid.rows,
        width=grid.cols,
        count=1,
        dtype="float32",
        transform=grid.transform(),
        crs=crs,
        nodata=np.nan,
        compress="deflate",
    ) as dst:
        dst.write(array.astype(np.float32), 1)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--site", required=True)
    parser.add_argument("--early", type=Path, required=True)
    parser.add_argument("--late", type=Path, required=True)
    parser.add_argument("--cell", type=float, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--crs", required=True)
    args = parser.parse_args()

    args.out.mkdir(parents=True, exist_ok=True)
    grid = common_grid([args.early, args.late], args.cell)
    early = ground_raster(args.early, grid)
    late = ground_raster(args.late, grid)

    raw_diff = late.mean_z - early.mean_z
    stable = stable_mask(early, late, grid.cell)
    stable_rows, stable_cols = np.nonzero(stable)
    stable_diff = raw_diff[stable]
    plane = robust_plane(stable_rows, stable_cols, stable_diff, grid)

    write_raster(args.out / "dtm_early.tif", early.mean_z, grid, args.crs)
    write_raster(args.out / "dtm_late.tif", late.mean_z, grid, args.crs)
    write_raster(args.out / "ground_count_early.tif", early.count.astype(np.float32), grid, args.crs)
    write_raster(args.out / "ground_count_late.tif", late.count.astype(np.float32), grid, args.crs)
    write_raster(args.out / "diff_raw.tif", raw_diff, grid, args.crs)
    write_raster(args.out / "stable_mask.tif", stable.astype(np.float32), grid, args.crs)

    cells = grid.rows * grid.cols
    summary = {
        "site": args.site,
        "early": args.early.name,
        "late": args.late.name,
        "cell_m": grid.cell,
        "grid": {"x0": grid.x0, "y1": grid.y1, "cols": grid.cols, "rows": grid.rows},
        "cells_with_ground_early_pct": round(100 * float((early.count > 0).sum()) / cells, 1),
        "cells_with_ground_late_pct": round(100 * float((late.count > 0).sum()) / cells, 1),
        "cells_with_ground_both_pct": round(100 * float(np.isfinite(raw_diff).sum()) / cells, 1),
        "stable_rule": f"slope<{STABLE_MAX_SLOPE_DEG} deg on late DTM and >= {STABLE_MIN_GROUND_POINTS} ground points per cell in both",
        "stable_cells": int(stable.sum()),
        "stable_median_diff_m": float(np.median(stable_diff)),
        "stable_nmad_m": nmad(stable_diff),
        "stable_p05_m": float(np.percentile(stable_diff, 5)),
        "stable_p95_m": float(np.percentile(stable_diff, 95)),
        "plane": plane,
    }
    (args.out / "alignment.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
