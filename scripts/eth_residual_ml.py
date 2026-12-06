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
from scipy.spatial import cKDTree

from scripts.eth_change_dtm import CHUNK_POINTS, GroundRaster, Grid, common_grid, ground_raster, slope_deg, stable_mask

DATUM_DIFFERENCE_M = 0.1622
BLOCK_SIZE_M = 200.0
FOLDS = 5
SEED = 0
KNN_MAX_TRAIN = 20_000
BOOTSTRAP_REPS = 1000
FEATURES = (
    "early_ground_count", "early_all_count", "early_class_3_share", "early_class_4_share", "early_class_5_share", "early_class_12_share",
    "early_ground_intensity_mean", "early_ground_intensity_sd", "early_ground_last_only_share", "early_ground_intermediate_share",
    "early_ground_returns_mean", "early_ground_z_sd", "early_canopy_proxy", "early_slope_deg", "early_scan_angle_mean",
    "late_ground_count", "late_all_count", "late_class_3_share", "late_class_4_share", "late_class_5_share", "late_class_12_share",
    "late_ground_intensity_mean", "late_ground_intensity_sd", "late_ground_last_only_share", "late_ground_intermediate_share",
    "late_ground_returns_mean", "late_ground_z_sd", "late_canopy_proxy", "late_slope_deg", "late_scan_angle_mean",
)


@dataclass(frozen=True)
class SiteData:
    x: np.ndarray
    y: np.ndarray
    target: np.ndarray
    features: np.ndarray
    rows: np.ndarray
    cols: np.ndarray


def point_features(path: Path, ground: GroundRaster, grid: Grid) -> np.ndarray:
    size = grid.rows * grid.cols
    all_count = np.zeros(size, dtype=np.int64)
    class_count = np.zeros((4, size), dtype=np.int64)
    ground_count = np.zeros(size, dtype=np.int64)
    intensity_sum = np.zeros(size)
    intensity_sq = np.zeros(size)
    ground_z_sum = np.zeros(size)
    ground_z_sq = np.zeros(size)
    ground_returns = np.zeros(size)
    ground_last = np.zeros(size)
    ground_intermediate = np.zeros(size)
    max_z = np.full(size, -np.inf)
    scan_sum = np.zeros(size)
    scan_count = np.zeros(size, dtype=np.int64)
    class_ids = (3, 4, 5, 12)
    with laspy.open(path) as reader:
        has_scan = "scan_angle" in reader.header.point_format.dimension_names or "scan_angle_rank" in reader.header.point_format.dimension_names
        for chunk in reader.chunk_iterator(CHUNK_POINTS):
            x = np.asarray(chunk.x)
            y = np.asarray(chunk.y)
            z = np.asarray(chunk.z)
            cls = np.asarray(chunk.classification)
            col = np.floor((x - grid.x0) / grid.cell).astype(np.int64)
            row = np.floor((grid.y1 - y) / grid.cell).astype(np.int64)
            inside = (col >= 0) & (col < grid.cols) & (row >= 0) & (row < grid.rows)
            idx = row[inside] * grid.cols + col[inside]
            classes = cls[inside]
            zz = z[inside]
            all_count += np.bincount(idx, minlength=size)
            for class_index, class_id in enumerate(class_ids):
                class_count[class_index] += np.bincount(idx[classes == class_id], minlength=size)
            np.maximum.at(max_z, idx, zz)
            is_ground = classes == 2
            ground_idx = idx[is_ground]
            ground_count += np.bincount(ground_idx, minlength=size)
            gz = zz[is_ground]
            ground_z_sum += np.bincount(ground_idx, weights=gz, minlength=size)
            ground_z_sq += np.bincount(ground_idx, weights=gz * gz, minlength=size)
            returns = np.asarray(chunk.number_of_returns)[inside][is_ground].astype(float)
            ground_returns += np.bincount(ground_idx, weights=returns, minlength=size)
            return_num = np.asarray(chunk.return_number)[inside][is_ground]
            ground_last += np.bincount(ground_idx, weights=((return_num == returns.astype(int)) | (returns.astype(int) == 1)).astype(float), minlength=size)
            ground_intermediate += np.bincount(ground_idx, weights=((return_num > 1) & (return_num < returns.astype(int))).astype(float), minlength=size)
            intensity = np.asarray(chunk.intensity)[inside][is_ground].astype(float)
            intensity_sum += np.bincount(ground_idx, weights=intensity, minlength=size)
            intensity_sq += np.bincount(ground_idx, weights=intensity * intensity, minlength=size)
            if has_scan:
                dimensions = set(reader.header.point_format.dimension_names)
                angles = np.asarray(chunk.scan_angle if "scan_angle" in dimensions else chunk.scan_angle_rank)[inside][is_ground].astype(float)
                scan_sum += np.bincount(ground_idx, weights=angles, minlength=size)
                scan_count += np.bincount(ground_idx, minlength=size)
    valid_ground = ground_count > 0
    output = np.full((size, 15), np.nan)
    output[:, 0] = ground_count
    output[:, 1] = all_count
    output[:, 2:6] = np.divide(class_count, all_count, out=np.zeros_like(class_count, dtype=float), where=all_count > 0).T
    output[:, 6] = np.divide(intensity_sum, ground_count, out=np.full(size, np.nan), where=valid_ground)
    variance_i = np.divide(intensity_sq, ground_count, out=np.zeros(size), where=valid_ground) - output[:, 6] ** 2
    output[:, 7] = np.sqrt(np.maximum(variance_i, 0.0))
    output[:, 8] = np.divide(ground_last, ground_count, out=np.full(size, np.nan), where=valid_ground)
    output[:, 9] = np.divide(ground_intermediate, ground_count, out=np.full(size, np.nan), where=valid_ground)
    output[:, 10] = np.divide(ground_returns, ground_count, out=np.full(size, np.nan), where=valid_ground)
    mean_z = np.divide(ground_z_sum, ground_count, out=np.full(size, np.nan), where=valid_ground)
    variance_z = np.divide(ground_z_sq, ground_count, out=np.zeros(size), where=valid_ground) - mean_z ** 2
    output[:, 11] = np.sqrt(np.maximum(variance_z, 0.0))
    output[:, 12] = np.maximum(max_z - mean_z, 0.0)
    output[:, 13] = slope_deg(ground.mean_z, grid.cell).ravel()
    output[:, 14] = np.divide(scan_sum, scan_count, out=np.full(size, np.nan), where=scan_count > 0)
    return output


def load_site(early: Path, late: Path, datum: float) -> SiteData:
    grid = common_grid([early, late], 2.0)
    ground_early = ground_raster(early, grid)
    ground_late = ground_raster(late, grid)
    stable = stable_mask(ground_early, ground_late, grid.cell)
    early_features = point_features(early, ground_early, grid)
    late_features = point_features(late, ground_late, grid)
    all_features = np.column_stack((early_features, late_features))
    target_grid = ground_late.mean_z - ground_early.mean_z - datum
    rows, cols = np.nonzero(stable)
    values = all_features[stable.ravel()]
    complete = np.isfinite(target_grid[stable]) & np.isfinite(values).all(axis=1)
    rows = rows[complete]
    cols = cols[complete]
    values = values[complete]
    x = grid.x0 + (cols + 0.5) * grid.cell
    y = grid.y1 - (rows + 0.5) * grid.cell
    return SiteData(x, y, target_grid[stable][complete], values, rows, cols)


def block_ids(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    keys = np.column_stack((np.floor(y / BLOCK_SIZE_M), np.floor(x / BLOCK_SIZE_M)))
    return np.unique(keys, axis=0, return_inverse=True)[1]


def assign_folds(ids: np.ndarray, folds: int = FOLDS, seed: int = SEED) -> np.ndarray:
    unique = np.unique(ids)
    if unique.size < folds:
        raise ValueError(f"Need at least {folds} spatial blocks; found {unique.size}")
    rng = np.random.default_rng(seed)
    shuffled = rng.permutation(unique)
    mapping = {int(block): index % folds for index, block in enumerate(shuffled)}
    return np.asarray([mapping[int(block)] for block in ids], dtype=np.int64)


def standardize(train: np.ndarray, test: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    mean = train.mean(axis=0)
    scale = train.std(axis=0)
    scale[scale == 0] = 1.0
    return (train - mean) / scale, (test - mean) / scale, mean, scale


def ols_fit_predict(train_x: np.ndarray, train_y: np.ndarray, test_x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    x_mean = train_x.mean(axis=0)
    x_scale = train_x.std(axis=0)
    x_scale[x_scale == 0] = 1.0
    y_mean = float(train_y.mean())
    y_scale = float(train_y.std())
    if y_scale == 0:
        y_scale = 1.0
    train_z = (train_x - x_mean) / x_scale
    test_z = (test_x - x_mean) / x_scale
    coef = np.linalg.lstsq(np.column_stack((np.ones(train_z.shape[0]), train_z)), (train_y - y_mean) / y_scale, rcond=None)[0]
    prediction = (np.column_stack((np.ones(test_z.shape[0]), test_z)) @ coef) * y_scale + y_mean
    return prediction, coef[1:]


def knn_predict(train_x: np.ndarray, train_y: np.ndarray, query_x: np.ndarray, k: int, rng: np.random.Generator) -> np.ndarray:
    if train_y.size > KNN_MAX_TRAIN:
        chosen = rng.choice(train_y.size, size=KNN_MAX_TRAIN, replace=False)
        train_x, train_y = train_x[chosen], train_y[chosen]
    effective_k = min(k, train_y.size)
    _, indexes = cKDTree(train_x).query(query_x, k=effective_k, workers=-1)
    return train_y[indexes.reshape(query_x.shape[0], effective_k)].mean(axis=1)


def choose_k(train_x: np.ndarray, train_y: np.ndarray, train_ids: np.ndarray) -> int:
    folds = assign_folds(train_ids, folds=min(FOLDS, np.unique(train_ids).size), seed=SEED + 1)
    scores = []
    for k in (5, 15, 50):
        errors: list[float] = []
        for fold in np.unique(folds):
            tr = folds != fold
            va = folds == fold
            tx, vx, _, _ = standardize(train_x[tr], train_x[va])
            pred = knn_predict(tx, train_y[tr], vx, k, np.random.default_rng(SEED + k))
            errors.extend(np.abs(train_y[va] - pred).tolist())
        scores.append((float(np.mean(errors)), k))
    return min(scores)[1]


def r2_score(observed: np.ndarray, predicted: np.ndarray) -> float:
    denominator = float(np.sum((observed - observed.mean()) ** 2))
    return 0.0 if denominator == 0 else 1.0 - float(np.sum((observed - predicted) ** 2)) / denominator


def evaluate(features: np.ndarray, target: np.ndarray, ids: np.ndarray) -> dict[str, object]:
    folds = assign_folds(ids)
    pred_ols = np.full(target.size, np.nan)
    pred_knn = np.full(target.size, np.nan)
    baseline = np.full(target.size, np.nan)
    permuted_ols = np.full((features.shape[1], target.size), np.nan)
    permuted_knn = np.full((features.shape[1], target.size), np.nan)
    coefficients: list[np.ndarray] = []
    fold_k: list[int] = []
    for fold in range(FOLDS):
        tr = folds != fold
        va = folds == fold
        pred_ols[va], coef = ols_fit_predict(features[tr], target[tr], features[va])
        coefficients.append(coef)
        baseline[va] = np.median(target[tr])
        k = choose_k(features[tr], target[tr], ids[tr])
        fold_k.append(k)
        tx, vx, _, _ = standardize(features[tr], features[va])
        pred_knn[va] = knn_predict(tx, target[tr], vx, k, np.random.default_rng(SEED + fold))
        rng = np.random.default_rng(SEED + fold)
        for feature_index in range(features.shape[1]):
            shuffled = features[va].copy()
            shuffled[:, feature_index] = rng.permutation(shuffled[:, feature_index])
            permuted_ols[feature_index, va], _ = ols_fit_predict(features[tr], target[tr], shuffled)
            _, shuffled_scaled, _, _ = standardize(features[tr], shuffled)
            permuted_knn[feature_index, va] = knn_predict(tx, target[tr], shuffled_scaled, k, np.random.default_rng(SEED + fold))
    metrics: dict[str, object] = {}
    for name, prediction, permuted in (("ols", pred_ols, permuted_ols), ("knn", pred_knn, permuted_knn)):
        baseline_r2 = r2_score(target, prediction)
        importance = {feature: baseline_r2 - r2_score(target, permuted[index]) for index, feature in enumerate(FEATURES)}
        metrics[name] = {"r2": baseline_r2, "mae": float(np.mean(np.abs(target - prediction))), "permutation_importance_r2_drop": importance}
    metrics["null"] = {"mae": float(np.mean(np.abs(target - baseline)))}
    coefficients_array = np.asarray(coefficients)
    rng = np.random.default_rng(SEED)
    boot = np.empty((BOOTSTRAP_REPS, features.shape[1]))
    block_values = np.unique(ids)
    for iteration in range(BOOTSTRAP_REPS):
        sampled = rng.choice(block_values, size=block_values.size, replace=True)
        indices = np.concatenate([np.flatnonzero(ids == block) for block in sampled])
        sample_x = features[indices]
        sample_y = target[indices]
        x_scale = sample_x.std(axis=0)
        x_scale[x_scale == 0] = 1.0
        y_scale = float(sample_y.std())
        if y_scale == 0:
            y_scale = 1.0
        standardized_x = (sample_x - sample_x.mean(axis=0)) / x_scale
        standardized_y = (sample_y - sample_y.mean()) / y_scale
        boot[iteration] = np.linalg.lstsq(standardized_x, standardized_y, rcond=None)[0]
    metrics["ols_coefficients"] = {feature: {"standardized_coefficient": float(np.mean(coefficients_array[:, index])), "block_bootstrap_ci95": [float(v) for v in np.percentile(boot[:, index], [2.5, 97.5])]} for index, feature in enumerate(FEATURES)}
    metrics["knn_selected_k_by_fold"] = fold_k
    return metrics


def write_outputs(summary: dict[str, object], output: Path) -> None:
    output.mkdir(parents=True, exist_ok=True)
    (output / "residual_ml_summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False))
    figure, axes = plt.subplots(1, 2, figsize=(14, 6))
    for axis, site in zip(axes, ("janowskie", "veluwe"), strict=True):
        importance = summary[site]["ols_coefficients"]
        names = list(importance)
        values = [importance[name]["standardized_coefficient"] for name in names]
        axis.barh(names, values)
        axis.set_title(site.capitalize())
    figure.tight_layout()
    figure.savefig(output / "importance.png", dpi=150)
    plt.close(figure)
    paragraphs = ["# Point-cloud residual prediction", ""]
    for site in ("janowskie", "veluwe"):
        result = summary[site]
        line = f"{site.capitalize()}: OLS out-of-fold R² {result['ols']['r2']:.4f}, MAE {result['ols']['mae']:.4f} m; k-NN out-of-fold R² {result['knn']['r2']:.4f}, MAE {result['knn']['mae']:.4f} m; null median MAE {result['null']['mae']:.4f} m."
        if result["ols"]["r2"] < 0.05 or result["knn"]["r2"] < 0.05:
            line += " The predictive result is negative (out-of-fold R² below 0.05)."
        paragraphs.append(line)
    paragraphs.extend(["", "The held-out scores estimate spatial transfer to unseen 200 m blocks. They do not establish a physical cause for any association.", ""])
    (output / "RESULTS.md").write_text("\n".join(paragraphs))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--early", type=Path, required=True)
    parser.add_argument("--late", type=Path, required=True)
    parser.add_argument("--veluwe-early", type=Path, required=True)
    parser.add_argument("--veluwe-late", type=Path, required=True)
    parser.add_argument("--out", type=Path, default=Path("data/results/residual_ml"))
    args = parser.parse_args()
    sites = {
        "janowskie": load_site(args.early, args.late, DATUM_DIFFERENCE_M),
        "veluwe": load_site(args.veluwe_early, args.veluwe_late, 0.0),
    }
    summary: dict[str, object] = {"features": {name: "Per-epoch cell statistic; shares use the epoch all-point count, ground statistics use class 2, slope is in degrees, scan angle is mean degrees when present and missing otherwise." for name in FEATURES}, "block_size_m": BLOCK_SIZE_M, "folds": FOLDS, "seed": SEED}
    for name, site in sites.items():
        summary[name] = {"stable_cells": int(site.target.size), **evaluate(site.features, site.target, block_ids(site.x, site.y))}
    write_outputs(summary, args.out)
    print(json.dumps({name: {"stable_cells": value["stable_cells"], "ols": value["ols"], "knn": value["knn"], "null": value["null"]} for name, value in summary.items() if name in sites}, indent=2))


if __name__ == "__main__":
    main()
