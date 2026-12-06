from __future__ import annotations

import argparse
import json
from dataclasses import dataclass
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import rasterio
from scipy import ndimage

HORIZONTAL_UNCERTAINTY_M = 0.10
LOD_MULTIPLIER = 1.96
NAIVE_THRESHOLD_M = 0.10
MIN_PATCH_AREA_M2 = 20.0
PATCH_STRUCTURE = np.ones((3, 3), dtype=bool)


@dataclass(frozen=True)
class RasterGrid:
    transform: rasterio.Affine
    crs: rasterio.CRS | None
    shape: tuple[int, int]
    cell_m: float


@dataclass(frozen=True)
class Inputs:
    dtm_late: np.ndarray
    count_early: np.ndarray
    count_late: np.ndarray
    diff_raw: np.ndarray
    stable: np.ndarray
    grid: RasterGrid
    stable_median_diff_m: float
    stable_nmad_m: float


def load_inputs(site_dir: Path) -> Inputs:
    alignment = json.loads((site_dir / "alignment.json").read_text())
    arrays: dict[str, np.ndarray] = {}
    reference: RasterGrid | None = None
    for name in (
        "dtm_early.tif",
        "dtm_late.tif",
        "ground_count_early.tif",
        "ground_count_late.tif",
        "diff_raw.tif",
        "stable_mask.tif",
    ):
        with rasterio.open(site_dir / name) as source:
            array = source.read(1)
            cell_m = float(alignment["cell_m"])
            grid = RasterGrid(source.transform, source.crs, array.shape, cell_m)
            if reference is None:
                reference = grid
            elif grid.shape != reference.shape or grid.transform != reference.transform or grid.crs != reference.crs:
                raise ValueError(f"Raster grid differs from other inputs: {name}")
            if not np.isclose(abs(source.transform.a), cell_m) or not np.isclose(abs(source.transform.e), cell_m):
                raise ValueError(f"Raster cell size differs from alignment.json: {name}")
            arrays[name] = array
    if reference is None:
        raise ValueError("No input rasters were loaded")
    return Inputs(
        arrays["dtm_late.tif"],
        arrays["ground_count_early.tif"],
        arrays["ground_count_late.tif"],
        arrays["diff_raw.tif"],
        arrays["stable_mask.tif"] == 1,
        reference,
        float(alignment["stable_median_diff_m"]),
        float(alignment["stable_nmad_m"]),
    )


def slope_degrees(dtm: np.ndarray, cell_m: float) -> np.ndarray:
    dz_dy, dz_dx = np.gradient(dtm, cell_m)
    return np.degrees(np.arctan(np.hypot(dz_dx, dz_dy)))


def compute_dod(inputs: Inputs, lod_multiplier: float = LOD_MULTIPLIER) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    dod = inputs.diff_raw - inputs.stable_median_diff_m
    stable_counts_early = inputs.count_early[inputs.stable]
    stable_counts_late = inputs.count_late[inputs.stable]
    if stable_counts_early.size == 0:
        raise ValueError("Stable mask contains no cells")
    ref = 1.0 / float(np.median(stable_counts_early)) + 1.0 / float(np.median(stable_counts_late))
    counts_valid = (inputs.count_early >= 1) & (inputs.count_late >= 1)
    sigma_counts = np.full(dod.shape, np.nan, dtype=np.float64)
    sigma_counts[counts_valid] = inputs.stable_nmad_m * np.sqrt(
        (1.0 / inputs.count_early[counts_valid] + 1.0 / inputs.count_late[counts_valid]) / ref
    )
    slope = slope_degrees(inputs.dtm_late, inputs.grid.cell_m)
    sigma_slope = HORIZONTAL_UNCERTAINTY_M * np.tan(np.radians(slope))
    lod95 = lod_multiplier * np.sqrt(sigma_counts**2 + sigma_slope**2)
    valid = np.isfinite(dod) & counts_valid & np.isfinite(lod95)
    classes = np.zeros(dod.shape, dtype=np.uint8)
    classes[valid] = 1
    classes[valid & (dod < -lod95)] = 2
    classes[valid & (dod > lod95)] = 3
    return dod, lod95, classes, valid


def filter_patches(
    classes: np.ndarray, cell_m: float, min_area_m2: float = MIN_PATCH_AREA_M2
) -> tuple[np.ndarray, dict[str, dict[str, int]]]:
    filtered = classes.copy()
    minimum_cells = min_area_m2 / (cell_m * cell_m)
    patch_counts: dict[str, dict[str, int]] = {}
    for class_id, label_name in ((2, "lowering"), (3, "raising")):
        labels, count = ndimage.label(classes == class_id, structure=PATCH_STRUCTURE)
        sizes = np.bincount(labels.ravel())
        small = np.flatnonzero((sizes < minimum_cells) & (np.arange(sizes.size) != 0))
        filtered[np.isin(labels, small)] = 1
        patch_counts[label_name] = {"before": int(count), "after": int(count - small.size)}
    return filtered, patch_counts


def area_summary(classes: np.ndarray, valid: np.ndarray, cell_area: float) -> dict[str, dict[str, float]]:
    valid_area = float(valid.sum()) * cell_area
    result: dict[str, dict[str, float]] = {}
    for class_id, name in ((0, "uncertain"), (1, "no_detectable_change"), (2, "lowering"), (3, "raising")):
        class_cells = classes == class_id
        area_cells = class_cells if class_id == 0 else class_cells & valid
        area = float(area_cells.sum()) * cell_area
        result[name] = {
            "area_m2": area,
            "valid_area_pct": 100.0 * area / valid_area if valid_area and class_id != 0 else None,
        }
    return result


def write_raster(path: Path, array: np.ndarray, grid: RasterGrid, dtype: str, nodata: float | int | None) -> None:
    with rasterio.open(
        path,
        "w",
        driver="GTiff",
        height=grid.shape[0],
        width=grid.shape[1],
        count=1,
        dtype=dtype,
        transform=grid.transform,
        crs=grid.crs,
        nodata=nodata,
        compress="deflate",
    ) as destination:
        destination.write(array.astype(dtype), 1)


def hillshade(dtm: np.ndarray, cell_m: float) -> np.ndarray:
    dz_dy, dz_dx = np.gradient(dtm, cell_m)
    slope = np.pi / 2.0 - np.arctan(np.hypot(dz_dx, dz_dy))
    aspect = np.arctan2(-dz_dx, dz_dy)
    azimuth = np.radians(315.0)
    altitude = np.radians(45.0)
    shade = np.sin(altitude) * np.sin(slope) + np.cos(altitude) * np.cos(slope) * np.cos(azimuth - aspect)
    normalized = (shade - np.nanmin(shade)) / (np.nanmax(shade) - np.nanmin(shade))
    return np.where(np.isfinite(dtm), normalized, np.nan)


def write_plots(site_dir: Path, site_name: str, inputs: Inputs, filtered: np.ndarray, valid: np.ndarray) -> None:
    background = hillshade(inputs.dtm_late, inputs.grid.cell_m)
    figure, axis = plt.subplots(figsize=(12, 9))
    axis.imshow(background, cmap="gray", vmin=0.0, vmax=1.0)
    lowering = np.ma.masked_where(filtered != 2, np.ones(filtered.shape))
    raising = np.ma.masked_where(filtered != 3, np.ones(filtered.shape))
    axis.imshow(lowering, cmap="Blues", vmin=0.0, vmax=1.0, alpha=0.8)
    axis.imshow(raising, cmap="Reds", vmin=0.0, vmax=1.0, alpha=0.8)
    flagged_pct = 100.0 * float(((filtered == 2) | (filtered == 3)).sum()) / float(valid.sum())
    axis.set_title(f"{site_name}: lowering blue, raising red; {flagged_pct:.2f}% of valid area")
    axis.set_axis_off()
    figure.tight_layout()
    figure.savefig(site_dir / "dod_map.png", dpi=150)
    plt.close(figure)

    stable_values = inputs.diff_raw[inputs.stable]
    figure, axis = plt.subplots(figsize=(10, 6))
    axis.hist(stable_values, bins=100, color="#577590")
    axis.axvline(inputs.stable_median_diff_m, color="#d62828", linewidth=2)
    axis.set_title(f"Stable cells: median={inputs.stable_median_diff_m:.4f} m, NMAD={inputs.stable_nmad_m:.4f} m")
    axis.set_xlabel("diff_raw (m)")
    axis.set_ylabel("Cells")
    figure.tight_layout()
    figure.savefig(site_dir / "stable_hist.png", dpi=150)
    plt.close(figure)


def summarize(site_dir: Path, inputs: Inputs, dod: np.ndarray, lod95: np.ndarray, classes: np.ndarray, filtered: np.ndarray, valid: np.ndarray, patches: dict[str, dict[str, int]]) -> dict[str, object]:
    cell_area = inputs.grid.cell_m**2
    valid_area = float(valid.sum()) * cell_area
    filtered_area = float(((filtered == 2) | (filtered == 3)).sum()) * cell_area
    naive_pct = 100.0 * float((valid & (np.abs(inputs.diff_raw) > NAIVE_THRESHOLD_M)).sum()) / float(valid.sum())
    naive_offset_corrected_pct = 100.0 * float((valid & (np.abs(dod) > NAIVE_THRESHOLD_M)).sum()) / float(valid.sum())
    filtered_pct = 100.0 * filtered_area / valid_area if valid_area else 0.0
    detected = (filtered == 2) | (filtered == 3)
    signed_volumes = dod[detected] * cell_area
    return {
        "site": site_dir.name,
        "constants": {
            "horizontal_uncertainty_m": HORIZONTAL_UNCERTAINTY_M,
            "lod_multiplier": LOD_MULTIPLIER,
            "naive_threshold_m": NAIVE_THRESHOLD_M,
            "min_patch_area_m2": MIN_PATCH_AREA_M2,
            "connectivity": 8,
        },
        "cell_m": inputs.grid.cell_m,
        "stable_median_diff_m": inputs.stable_median_diff_m,
        "stable_nmad_m": inputs.stable_nmad_m,
        "lod95_m": {
            "median": float(np.median(lod95[valid])),
            "p05": float(np.percentile(lod95[valid], 5)),
            "p95": float(np.percentile(lod95[valid], 95)),
        },
        "valid_cells": int(valid.sum()),
        "valid_area_m2": valid_area,
        "classes_before_patch_filter": area_summary(classes, valid, cell_area),
        "classes_after_patch_filter": area_summary(filtered, valid, cell_area),
        "patches_before_filter": {name: counts["before"] for name, counts in patches.items()},
        "patches_after_filter": {name: counts["after"] for name, counts in patches.items()},
        "net_volume_m3": float(signed_volumes.sum()),
        "gross_volume_m3": float(np.abs(signed_volumes).sum()),
        "naive_pct": naive_pct,
        "naive_offset_corrected_pct": naive_offset_corrected_pct,
        "filtered_flagged_pct": filtered_pct,
        "inflation_factor": naive_pct / filtered_pct if filtered_pct else None,
        "inflation_factor_offset_corrected": naive_offset_corrected_pct / filtered_pct if filtered_pct else None,
    }


def run(site_dir: Path) -> dict[str, object]:
    inputs = load_inputs(site_dir)
    dod, lod95, classes, valid = compute_dod(inputs)
    filtered, patches = filter_patches(classes, inputs.grid.cell_m)
    write_raster(site_dir / "dod.tif", dod, inputs.grid, "float32", float("nan"))
    write_raster(site_dir / "lod95.tif", lod95, inputs.grid, "float32", float("nan"))
    write_raster(site_dir / "change_class.tif", classes, inputs.grid, "uint8", 0)
    write_raster(site_dir / "change_class_patches.tif", filtered, inputs.grid, "uint8", 0)
    summary = summarize(site_dir, inputs, dod, lod95, classes, filtered, valid, patches)
    (site_dir / "dod_summary.json").write_text(json.dumps(summary, indent=2))
    write_plots(site_dir, str(summary["site"]), inputs, filtered, valid)
    return summary


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--site-dir", type=Path, required=True)
    arguments = parser.parse_args()
    print(json.dumps(run(arguments.site_dir), indent=2))


if __name__ == "__main__":
    main()
