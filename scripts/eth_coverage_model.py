from __future__ import annotations

import argparse
import hashlib
import json
from dataclasses import dataclass
from enum import Enum
from pathlib import Path

import laspy
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import bootstrap

from scripts.eth_change_dtm import CHUNK_POINTS, GROUND_CLASS, Grid, common_grid

BASE_CELL_M = 1.0
GRID_CELLS_M = (1.0, 2.0)
WINDOW_M = 10.0
BLOCK_M = 100.0
CANOPY_HEIGHT_M = 2.0
MIN_VALID_BLOCK_SHARE = 0.5
BOOTSTRAP_REPS = 2000
BOOTSTRAP_SEED = 20261206
MAE_LIMIT_PP = 10.0
DISPERSION_LIMIT = 1.5
G_MIN_FIRST_RETURNS = 4
CANOPY_EDGES = (0.3, 0.7)
CANOPY_LABELS = ("canopy<0.3", "canopy 0.3-0.7", "canopy>0.7")
DENSITY_LABELS = ("density<=median", "density>median")
V2_PREREGISTRATION_SHA256 = "2aaeb8bd71bb3a901e709cda5f682f9b630ff8d5d96c63b079febfea1f320979"


class GroundShare(Enum):
    FIRST_RETURN = "first_return"
    ANY_RETURN = "any_return"


@dataclass(frozen=True)
class Prediction:
    name: str
    site: str
    target: str
    source: str
    falsification: bool


PREDICTIONS = (
    Prediction("P1", "veluwe", "AHN6", "AHN3", True),
    Prediction("P2", "veluwe", "AHN3", "AHN6", True),
    Prediction("P3", "janowskie", "2025", "2013", False),
    Prediction("P4", "janowskie", "2013", "2025", False),
)


@dataclass(frozen=True)
class EpochCounts:
    pulses: np.ndarray
    ground_first: np.ndarray
    ground_any: np.ndarray
    canopy_first: np.ndarray


@dataclass(frozen=True)
class ReturnCheck:
    points: int
    first_returns: int
    last_returns: int
    invalid_return_fields: int
    max_return_number: int
    max_number_of_returns: int

    def as_dict(self) -> dict[str, object]:
        return {
            "points": self.points,
            "first_returns": self.first_returns,
            "last_returns": self.last_returns,
            "first_to_last_ratio": round(self.first_returns / self.last_returns, 4),
            "invalid_return_fields": self.invalid_return_fields,
            "max_return_number": self.max_return_number,
            "max_number_of_returns": self.max_number_of_returns,
        }


@dataclass(frozen=True)
class BlockComparison:
    observed: np.ndarray
    model: np.ndarray
    model_window_rho: np.ndarray
    baseline: np.ndarray
    density: np.ndarray
    canopy: np.ndarray
    blocks_total: int
    valid_cells: int


def block_grid(paths: list[Path]) -> Grid:
    outer = common_grid(paths, BLOCK_M)
    factor = round(BLOCK_M / BASE_CELL_M)
    return Grid(outer.x0, outer.y1, BASE_CELL_M, outer.cols * factor, outer.rows * factor)


def aggregate(values: np.ndarray, factor: int) -> np.ndarray:
    rows, cols = values.shape
    return values.reshape(rows // factor, factor, cols // factor, factor).sum(axis=(1, 3))


def expand(values: np.ndarray, factor: int) -> np.ndarray:
    return np.repeat(np.repeat(values, factor, axis=0), factor, axis=1)


def ratio(numerator: np.ndarray, denominator: np.ndarray) -> np.ndarray:
    out = np.full(numerator.shape, np.nan)
    np.divide(numerator, denominator, out=out, where=denominator > 0)
    return out


def cell_index(x: np.ndarray, y: np.ndarray, grid: Grid) -> tuple[np.ndarray, np.ndarray]:
    col = np.floor((x - grid.x0) / grid.cell).astype(np.int64)
    row = np.floor((grid.y1 - y) / grid.cell).astype(np.int64)
    inside = (col >= 0) & (col < grid.cols) & (row >= 0) & (row < grid.rows)
    return row * grid.cols + col, inside


def window_of_cell(index: np.ndarray, grid: Grid, factor: int) -> np.ndarray:
    row = index // grid.cols
    col = index % grid.cols
    return (row // factor) * (grid.cols // factor) + col // factor


def count_cells(index: np.ndarray, mask: np.ndarray, size: int) -> np.ndarray:
    return np.bincount(index[mask], minlength=size)


def read_epoch(path: Path, grid: Grid, ground_share: GroundShare = GroundShare.FIRST_RETURN) -> tuple[EpochCounts, ReturnCheck]:
    size = grid.rows * grid.cols
    window = round(WINDOW_M / grid.cell)
    pulse_keys: list[np.ndarray] = []
    pulse_cells: list[np.ndarray] = []
    pulse_ground: list[np.ndarray] = []
    pulses = np.zeros(size, dtype=np.int64)
    ground_first = np.zeros(size, dtype=np.int64)
    ground_any = np.zeros(size, dtype=np.int64)
    ground_z = np.zeros(size, dtype=np.float64)
    points = last = invalid = max_rn = max_nr = 0
    with laspy.open(path) as reader:
        for chunk in reader.chunk_iterator(CHUNK_POINTS):
            rn = np.asarray(chunk.return_number)
            nr = np.asarray(chunk.number_of_returns)
            ground = np.asarray(chunk.classification) == GROUND_CLASS
            first = rn == 1
            points += rn.size
            last += int(((rn == nr) & (rn > 0)).sum())
            invalid += int(((rn == 0) | (nr == 0) | (rn > nr)).sum())
            max_rn = max(max_rn, int(rn.max()))
            max_nr = max(max_nr, int(nr.max()))
            index, inside = cell_index(np.asarray(chunk.x), np.asarray(chunk.y), grid)
            if ground_share is GroundShare.FIRST_RETURN:
                pulses += count_cells(index, inside & first, size)
            else:
                point_source = np.asarray(chunk.point_source_id)
                gps_time = np.asarray(chunk.gps_time)
                key_dtype = np.dtype([("gps", gps_time.dtype), ("source", point_source.dtype)])
                keys = np.empty(rn.size, dtype=key_dtype)
                keys["gps"] = gps_time
                keys["source"] = point_source
                pulse_keys.append(keys)
                pulse_cells.append(np.where(inside & first, index, -1))
                pulse_ground.append(ground & inside)
            ground_first += count_cells(index, inside & first & ground, size)
            if ground_share is GroundShare.FIRST_RETURN:
                ground_any += count_cells(index, inside & ground, size)
            keep = inside & ground
            ground_z += np.bincount(index[keep], weights=np.asarray(chunk.z)[keep], minlength=size)
    if ground_share is GroundShare.ANY_RETURN:
        all_keys = np.concatenate(pulse_keys)
        all_cells = np.concatenate(pulse_cells)
        all_ground = np.concatenate(pulse_ground)
        order = np.argsort(all_keys, order=("gps", "source"), kind="stable")
        sorted_keys = all_keys[order]
        sorted_cells = all_cells[order]
        sorted_ground = all_ground[order]
        starts = np.empty(sorted_keys.size, dtype=bool)
        starts[0] = True
        starts[1:] = sorted_keys[1:] != sorted_keys[:-1]
        groups = np.cumsum(starts) - 1
        first_positions = np.flatnonzero(sorted_cells >= 0)
        unique_cells = np.full(int(starts.sum()), -1, dtype=np.int64)
        unique_cells[groups[first_positions]] = sorted_cells[first_positions]
        unique_ground = np.logical_or.reduceat(sorted_ground, np.flatnonzero(starts))
        inside_pulse = unique_cells >= 0
        pulses = np.bincount(unique_cells[inside_pulse], minlength=size)
        ground_any = np.bincount(unique_cells[inside_pulse & unique_ground], minlength=size)
    shape = (grid.rows, grid.cols)
    window_ground_z = ratio(aggregate(ground_z.reshape(shape), window), aggregate(ground_any.reshape(shape), window)).ravel()
    canopy_first = np.zeros(size, dtype=np.int64)
    with laspy.open(path) as reader:
        for chunk in reader.chunk_iterator(CHUNK_POINTS):
            first = np.asarray(chunk.return_number) == 1
            index, inside = cell_index(np.asarray(chunk.x), np.asarray(chunk.y), grid)
            keep = inside & first
            height = np.asarray(chunk.z)[keep] - window_ground_z[window_of_cell(index[keep], grid, window)]
            canopy_first += np.bincount(index[keep][height > CANOPY_HEIGHT_M], minlength=size)
    counts = EpochCounts(
        pulses.reshape(shape),
        ground_first.reshape(shape),
        ground_any.reshape(shape),
        canopy_first.reshape(shape),
    )
    check = ReturnCheck(points, int(pulses.sum()), last, invalid, max_rn, max_nr)
    return counts, check


def verify_v2_preregistration(path: Path) -> None:
    actual = hashlib.sha256(path.read_bytes()).hexdigest()
    if actual != V2_PREREGISTRATION_SHA256:
        raise ValueError(f"v2 preregistration hash mismatch: expected {V2_PREREGISTRATION_SHA256}, got {actual}")


def at_cell(counts: EpochCounts, cell_m: float) -> EpochCounts:
    factor = round(cell_m / BASE_CELL_M)
    return EpochCounts(
        aggregate(counts.pulses, factor),
        aggregate(counts.ground_first, factor),
        aggregate(counts.ground_any, factor),
        aggregate(counts.canopy_first, factor),
    )


def predicted_coverage(expected_ground_pulses: np.ndarray) -> np.ndarray:
    return 1.0 - np.exp(-expected_ground_pulses)


def dispersion_index(pulses: np.ndarray, cell_m: float) -> dict[str, float]:
    window = round(WINDOW_M / cell_m)
    footprint = expand(aggregate(pulses, window) > 0, window)
    values = pulses[footprint].astype(np.float64)
    local_mean = expand(aggregate(pulses, window) / window**2, window)[footprint]
    cells_per_window = window**2
    local = float(((values - local_mean) ** 2).sum() / local_mean.sum() * cells_per_window / (cells_per_window - 1))
    return {
        "global": float(values.var() / values.mean()),
        "local_10m": local,
        "mean_pulses_per_cell": float(values.mean()),
        "cells": int(values.size),
    }


def g_variability(pulses: np.ndarray, ground_first: np.ndarray, cell_m: float) -> dict[str, float]:
    window = round(WINDOW_M / cell_m)
    g_window = expand(ratio(aggregate(ground_first, window), aggregate(pulses, window)), window)
    eligible = (pulses >= G_MIN_FIRST_RETURNS) & (g_window > 0) & (g_window < 1)
    per_window = aggregate(eligible.astype(np.int64), window)
    eligible &= expand(per_window >= 2, window)
    g_cell = np.where(eligible, ratio(ground_first, pulses), 0.0)
    count = aggregate(eligible.astype(np.int64), window)
    sum_g = aggregate(g_cell, window)
    sum_g2 = aggregate(g_cell**2, window)
    used = count >= 2
    sd = np.sqrt(np.maximum(sum_g2[used] - sum_g[used] ** 2 / count[used], 0.0) / (count[used] - 1))
    n = pulses[eligible]
    g = g_window[eligible]
    chi2 = float(((ground_first[eligible] - n * g) ** 2 / (n * g * (1 - g))).sum())
    dof = int((count[used] - 1).sum())
    return {
        "median_within_window_sd": float(np.median(sd)),
        "chi2_per_dof_vs_binomial": chi2 / dof,
        "windows": int(used.sum()),
        "cells": int(eligible.sum()),
    }


def compare_epochs(target: EpochCounts, source: EpochCounts, cell_m: float, ground_share: GroundShare = GroundShare.FIRST_RETURN) -> BlockComparison:
    window = round(WINDOW_M / cell_m)
    block = round(BLOCK_M / cell_m)
    valid = (target.pulses > 0) & (source.pulses > 0)
    valid_int = valid.astype(np.int64)
    ground_counts = {GroundShare.FIRST_RETURN: source.ground_first, GroundShare.ANY_RETURN: source.ground_any}[ground_share]
    g_source = expand(ratio(aggregate(ground_counts, window), aggregate(source.pulses, window)), window)
    model_cell = predicted_coverage(target.pulses * g_source)
    target_pulses_valid = np.where(valid, target.pulses, 0)
    source_pulses_valid = np.where(valid, source.pulses, 0)
    valid_window = aggregate(valid_int, window)
    target_rho_window = ratio(aggregate(target_pulses_valid, window), valid_window)
    model_window_cell = predicted_coverage(expand(target_rho_window, window) * g_source)
    source_covered = ratio(aggregate((source.ground_any > 0) & valid, window), valid_window)
    density_ratio = ratio(aggregate(target_pulses_valid, window), aggregate(source_pulses_valid, window))
    baseline_cell = expand(np.minimum(1.0, source_covered * density_ratio), window)
    valid_block = aggregate(valid_int, block)
    included = valid_block >= MIN_VALID_BLOCK_SHARE * block**2

    def block_mean(values: np.ndarray) -> np.ndarray:
        return (aggregate(np.where(valid, values, 0.0), block) / np.maximum(valid_block, 1))[included]

    canopy_share = ratio(aggregate(np.where(valid, target.canopy_first, 0), block), aggregate(target_pulses_valid, block))
    target_ground = {GroundShare.FIRST_RETURN: target.ground_first, GroundShare.ANY_RETURN: target.ground_any}[ground_share]
    return BlockComparison(
        observed=block_mean((target_ground > 0).astype(np.float64)),
        model=block_mean(model_cell),
        model_window_rho=block_mean(model_window_cell),
        baseline=block_mean(baseline_cell),
        density=block_mean(target.pulses.astype(np.float64)) / cell_m**2,
        canopy=canopy_share[included],
        blocks_total=int(valid_block.size),
        valid_cells=int(valid.sum()),
    )


def mae_pp(predicted: np.ndarray, observed: np.ndarray) -> float:
    return float(100.0 * np.abs(predicted - observed).mean())


def interval(values: np.ndarray) -> tuple[float, float]:
    low, high = np.percentile(values, [2.5, 97.5])
    return round(float(low), 3), round(float(high), 3)


@dataclass(frozen=True)
class BootstrapResult:
    mae_model_ci95_pp: tuple[float, float]
    mae_baseline_ci95_pp: tuple[float, float]
    diff_ci95_pp: tuple[float, float]
    diff_quantiles_pp: dict[str, float]
    share_reps_model_better: float

    def as_dict(self) -> dict[str, object]:
        return {
            "reps": BOOTSTRAP_REPS,
            "mae_model_ci95_pp": list(self.mae_model_ci95_pp),
            "mae_baseline_ci95_pp": list(self.mae_baseline_ci95_pp),
            "diff_model_minus_baseline_ci95_pp": list(self.diff_ci95_pp),
            "diff_quantiles_pp": self.diff_quantiles_pp,
            "share_reps_model_better": self.share_reps_model_better,
        }


def paired_bootstrap(model_error: np.ndarray, baseline_error: np.ndarray, rng: np.random.Generator) -> BootstrapResult:
    picks = rng.integers(0, model_error.size, size=(BOOTSTRAP_REPS, model_error.size))
    model = 100.0 * model_error[picks].mean(axis=1)
    baseline = 100.0 * baseline_error[picks].mean(axis=1)
    diff = model - baseline
    return BootstrapResult(
        interval(model),
        interval(baseline),
        interval(diff),
        {f"q{q:02d}": round(float(np.percentile(diff, q)), 3) for q in (5, 25, 50, 75, 95)},
        round(float((diff < 0).mean()), 4),
    )


def strata(comparison: BlockComparison) -> list[dict[str, object]]:
    density_class = (comparison.density > np.median(comparison.density)).astype(np.int64)
    canopy_class = np.digitize(comparison.canopy, CANOPY_EDGES)
    rows: list[dict[str, object]] = []
    for d, d_label in enumerate(DENSITY_LABELS):
        for c, c_label in enumerate(CANOPY_LABELS):
            members = (density_class == d) & (canopy_class == c)
            if not members.any():
                continue
            observed = comparison.observed[members]
            rows.append({
                "density": d_label,
                "canopy": c_label,
                "blocks": int(members.sum()),
                "observed_mean_pct": round(100 * float(observed.mean()), 2),
                "model_mean_pct": round(100 * float(comparison.model[members].mean()), 2),
                "baseline_mean_pct": round(100 * float(comparison.baseline[members].mean()), 2),
                "mae_model_pp": round(mae_pp(comparison.model[members], observed), 3),
                "mae_baseline_pp": round(mae_pp(comparison.baseline[members], observed), 3),
            })
    return rows


@dataclass(frozen=True)
class Evaluation:
    mae_model_pp: float
    mae_baseline_pp: float
    blocks_included: int
    report: dict[str, object]


def evaluate(comparison: BlockComparison, cell_m: float, rng: np.random.Generator, ground_share: GroundShare = GroundShare.FIRST_RETURN) -> Evaluation:
    model_error = np.abs(comparison.model - comparison.observed)
    baseline_error = np.abs(comparison.baseline - comparison.observed)
    included = int(comparison.observed.size)
    mae_model = round(mae_pp(comparison.model, comparison.observed), 3)
    mae_baseline = round(mae_pp(comparison.baseline, comparison.observed), 3)
    report: dict[str, object] = {
        "cell_m": cell_m,
        "blocks_included": included,
        "blocks_excluded": comparison.blocks_total - included,
        "cells_valid_both_epochs": comparison.valid_cells,
        "observed_mean_pct": round(100 * float(comparison.observed.mean()), 2),
        "model_mean_pct": round(100 * float(comparison.model.mean()), 2),
        "baseline_mean_pct": round(100 * float(comparison.baseline.mean()), 2),
        "mae_model_pp": mae_model,
        "mae_baseline_pp": mae_baseline,
        "mae_model_window_rho_pp": round(mae_pp(comparison.model_window_rho, comparison.observed), 3),
        "bootstrap": paired_bootstrap(model_error, baseline_error, rng).as_dict(),
        "strata": strata(comparison),
    }
    if ground_share is GroundShare.ANY_RETURN:
        report["ground_share"] = ground_share.value
    return Evaluation(mae_model, mae_baseline, included, report)


def falsification_verdict(results: dict[str, dict[str, Evaluation]], ground_share: GroundShare = GroundShare.FIRST_RETURN) -> dict[str, object]:
    failures: list[str] = []
    for prediction in PREDICTIONS:
        if not prediction.falsification:
            continue
        for key, result in results[prediction.name].items():
            if result.mae_model_pp > MAE_LIMIT_PP:
                failures.append(f"{prediction.name} {key}: MAE {result.mae_model_pp} pp > {MAE_LIMIT_PP} pp")
            if result.mae_model_pp >= result.mae_baseline_pp:
                failures.append(f"{prediction.name} {key}: MAE {result.mae_model_pp} pp >= baseline {result.mae_baseline_pp} pp")
    verdict: dict[str, object] = {
        "rule": f"reject if any of P1,P2 x 1 m,2 m has MAE > {MAE_LIMIT_PP} pp or MAE >= baseline MAE",
        "rejected": bool(failures),
        "failures": failures,
    }
    if ground_share is GroundShare.ANY_RETURN:
        verdict["ground_share"] = ground_share.value
    return verdict


def grid_key(cell_m: float) -> str:
    return f"{cell_m:g}m"


def rasterize(site: str, epochs: list[tuple[str, Path]], out: Path, ground_share: GroundShare = GroundShare.FIRST_RETURN, preregistration: Path | None = None) -> None:
    if ground_share is GroundShare.ANY_RETURN:
        if preregistration is None:
            raise ValueError("v2 rasterization requires a preregistration file")
        verify_v2_preregistration(preregistration)
    epoch_dir = out / "epochs"
    epoch_dir.mkdir(parents=True, exist_ok=True)
    grid = block_grid([path for _, path in epochs])
    diagnostics: dict[str, object] = {
        "grid": {"x0": grid.x0, "y1": grid.y1, "cols_1m": grid.cols, "rows_1m": grid.rows},
    }
    for label, path in epochs:
        counts, check = read_epoch(path, grid, ground_share)
        suffix = "_v2" if ground_share is GroundShare.ANY_RETURN else ""
        np.savez_compressed(
            epoch_dir / f"{site}_{label}{suffix}.npz",
            pulses=counts.pulses,
            ground_first=counts.ground_first,
            ground_any=counts.ground_any,
            canopy_first=counts.canopy_first,
        )
        per_grid: dict[str, object] = {}
        for cell_m in GRID_CELLS_M:
            grid_counts = at_cell(counts, cell_m)
            per_grid[grid_key(cell_m)] = {
                "pulse_dispersion": dispersion_index(grid_counts.pulses, cell_m),
                "g_within_window": g_variability(grid_counts.pulses, grid_counts.ground_first if ground_share is GroundShare.FIRST_RETURN else grid_counts.ground_any, cell_m),
                "cells_with_ground_pct_of_cells_with_pulses": round(
                    100 * float(((grid_counts.ground_any > 0) & (grid_counts.pulses > 0)).sum() / (grid_counts.pulses > 0).sum()), 2
                ),
            }
        diagnostics[label] = {"file": path.name, "return_fields": check.as_dict(), "grids": per_grid}
    (out / f"diagnostics_{site}{suffix}.json").write_text(json.dumps(diagnostics, indent=2))
    print(json.dumps(diagnostics, indent=2))


def load_epoch(path: Path, ground_share: GroundShare = GroundShare.FIRST_RETURN) -> EpochCounts:
    with np.load(path) as data:
        return EpochCounts(data["pulses"], data["ground_first"], data["ground_any"], data["canopy_first"])


def dispersion_flags(epochs: dict[tuple[str, str], EpochCounts]) -> dict[str, object]:
    flags: dict[str, object] = {}
    for prediction in PREDICTIONS:
        per_grid: dict[str, object] = {}
        for cell_m in GRID_CELLS_M:
            worst = max(
                dispersion_index(at_cell(epochs[(prediction.site, label)], cell_m).pulses, cell_m)["global"]
                for label in (prediction.target, prediction.source)
            )
            per_grid[grid_key(cell_m)] = {
                "max_global_dispersion": round(worst, 3),
                "mean_approximation_only": worst > DISPERSION_LIMIT,
            }
        flags[prediction.name] = per_grid
    return flags


def plot(comparisons: dict[tuple[str, float], BlockComparison], results: dict[str, dict[str, Evaluation]], path: Path) -> None:
    fig, axes = plt.subplots(len(GRID_CELLS_M), len(PREDICTIONS), figsize=(16, 8.5), sharex=True, sharey=True)
    colors = ("#4C9F70", "#D9A441", "#8E3B46")
    markers = ("o", "^")
    for row, cell_m in enumerate(GRID_CELLS_M):
        for col, prediction in enumerate(PREDICTIONS):
            ax = axes[row, col]
            comparison = comparisons[(prediction.name, cell_m)]
            density_class = (comparison.density > np.median(comparison.density)).astype(np.int64)
            canopy_class = np.digitize(comparison.canopy, CANOPY_EDGES)
            ax.plot([0, 100], [0, 100], color="0.6", linewidth=0.8)
            ax.scatter(100 * comparison.baseline, 100 * comparison.observed, s=8, color="0.75", label="baseline")
            for d, d_label in enumerate(DENSITY_LABELS):
                for c, c_label in enumerate(CANOPY_LABELS):
                    members = (density_class == d) & (canopy_class == c)
                    ax.scatter(
                        100 * comparison.model[members],
                        100 * comparison.observed[members],
                        s=16,
                        marker=markers[d],
                        color=colors[c],
                        label=f"model, {d_label}, {c_label}",
                    )
            result = results[prediction.name][grid_key(cell_m)]
            ax.set_title(
                f"{prediction.name} {prediction.site} {prediction.source}->{prediction.target}, {cell_m:g} m\n"
                f"MAE model {result.mae_model_pp} pp, baseline {result.mae_baseline_pp} pp, n={result.blocks_included}",
                fontsize=9,
            )
            ax.set_xlim(0, 100)
            ax.set_ylim(0, 100)
            if row == len(GRID_CELLS_M) - 1:
                ax.set_xlabel("predicted coverage per 100 m block (%)")
            if col == 0:
                ax.set_ylabel("observed coverage (%)")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=4, fontsize=8)
    fig.tight_layout(rect=(0, 0.1, 1, 1))
    fig.savefig(path, dpi=150)
    plt.close(fig)


def run_tests(out: Path, ground_share: GroundShare = GroundShare.FIRST_RETURN, preregistration: Path | None = None) -> dict[str, object]:
    if ground_share is GroundShare.ANY_RETURN:
        if preregistration is None:
            raise ValueError("v2 evaluation requires a preregistration file")
        verify_v2_preregistration(preregistration)
    else:
        preregistration = out / "PREREGISTRATION.md"
    suffix = "_v2" if ground_share is GroundShare.ANY_RETURN else ""
    output_summary = "coverage_v2_summary.json" if suffix else "coverage_summary.json"
    output_plot = "observed_vs_predicted_v2.png" if suffix else "observed_vs_predicted.png"
    sites = sorted({p.site for p in PREDICTIONS})
    diagnostics = {site: json.loads((out / f"diagnostics_{site}{suffix}.json").read_text()) for site in sites}
    epochs = {
        (p.site, label): load_epoch(out / "epochs" / f"{p.site}_{label}{suffix}.npz", ground_share)
        for p in PREDICTIONS
        for label in (p.target, p.source)
    }
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    results: dict[str, dict[str, Evaluation]] = {}
    comparisons: dict[tuple[str, float], BlockComparison] = {}
    for prediction in PREDICTIONS:
        target = epochs[(prediction.site, prediction.target)]
        source = epochs[(prediction.site, prediction.source)]
        results[prediction.name] = {}
        for cell_m in GRID_CELLS_M:
            comparison = compare_epochs(at_cell(target, cell_m), at_cell(source, cell_m), cell_m, ground_share)
            comparisons[(prediction.name, cell_m)] = comparison
            results[prediction.name][grid_key(cell_m)] = evaluate(comparison, cell_m, rng, ground_share)
    summary: dict[str, object] = {
        "predictions": {
            p.name: {"site": p.site, "target": p.target, "g_source": p.source, "role": "falsification" if p.falsification else "epoch_transfer"}
            for p in PREDICTIONS
        },
        "results": {name: {key: e.report for key, e in per_grid.items()} for name, per_grid in results.items()},
        "falsification": falsification_verdict(results, ground_share),
        "dispersion_rule": {"limit": DISPERSION_LIMIT, "by_prediction": dispersion_flags(epochs)},
        "diagnostics": diagnostics,
    }
    if ground_share is GroundShare.ANY_RETURN:
        if preregistration is None:
            raise ValueError("v2 evaluation requires a preregistration file")
        summary["preregistration_sha256"] = hashlib.sha256(preregistration.read_bytes()).hexdigest()
    else:
        summary["preregistration_sha256"] = hashlib.sha256(preregistration.read_bytes()).hexdigest()
    (out / output_summary).write_text(json.dumps(summary, indent=2))
    plot(comparisons, results, out / output_plot)
    if suffix:
        write_results_v2(summary, out)
    return summary


def write_results_v2(summary: dict[str, object], out: Path) -> None:
    results = summary["results"]
    verdict = summary["falsification"]
    v1 = json.loads((out.parent / "coverage" / "coverage_summary.json").read_text())
    lines = ["# Coverage model v2 results", "", f"Preregistration SHA-256: `{summary['preregistration_sha256']}`", "", f"Verdict: **{'REJECTED' if verdict['rejected'] else 'NOT REJECTED'}**", "", "| Prediction | Grid | v1 MAE (pp) | v2 MAE (pp) | v2 MAE paired 95% CI (pp) | v1 baseline (pp) | v2 baseline (pp) |", "|---|---:|---:|---:|---:|---:|---:|"]
    for prediction in PREDICTIONS:
        for key in ("1m", "2m"):
            old = v1["results"][prediction.name][key]
            new = results[prediction.name][key]
            lines.append(f"| {prediction.name} | {key} | {old['mae_model_pp']:.3f} | {new['mae_model_pp']:.3f} | {new['bootstrap']['mae_model_ci95_pp']} | {old['mae_baseline_pp']:.3f} | {new['mae_baseline_pp']:.3f} |")
    lines.extend(["", "## Falsification rule", "", verdict["rule"], ""])
    lines.extend(f"- {failure}" for failure in verdict["failures"])
    lines.extend(["", "## P3/P4 transfer results", ""])
    for name in ("P3", "P4"):
        for key in ("1m", "2m"):
            row = results[name][key]
            lines.append(f"- {name} {key}: MAE {row['mae_model_pp']:.3f} pp (paired 95% CI {row['bootstrap']['mae_model_ci95_pp']})")
    lines.extend(["", "## Dispersion", "", f"Dispersion limit: {summary['dispersion_rule']['limit']}; results above it are mean approximations only.", ""])
    for prediction in PREDICTIONS:
        for key in ("1m", "2m"):
            item = summary["dispersion_rule"]["by_prediction"][prediction.name][key]
            lines.append(f"- {prediction.name} {key}: max dispersion {item['max_global_dispersion']:.3f}; mean approximation only: {item['mean_approximation_only']}")
    (out / "RESULTS.md").write_text("\n".join(lines) + "\n")


def main() -> None:
    parser = argparse.ArgumentParser(description="Run with `python -m scripts.eth_coverage_model` from the checkout root.")
    sub = parser.add_subparsers(dest="stage", required=True)
    raster = sub.add_parser("rasterize")
    raster.add_argument("--site", required=True)
    raster.add_argument("--epoch", nargs=2, action="append", metavar=("LABEL", "PATH"), required=True)
    raster.add_argument("--out", type=Path, required=True)
    test = sub.add_parser("test")
    test.add_argument("--out", type=Path, required=True)
    test.add_argument("--preregistration", type=Path)
    v2 = sub.add_parser("v2")
    v2.add_argument("--preregistration", type=Path, required=True)
    v2.add_argument("--out", type=Path, required=True)
    v2.add_argument("--epoch", nargs=3, action="append", metavar=("SITE", "LABEL", "PATH"))
    args = parser.parse_args()
    if args.stage == "rasterize":
        rasterize(args.site, [(label, Path(path)) for label, path in args.epoch], args.out)
    elif args.stage == "test":
        ground_share = GroundShare.ANY_RETURN if args.preregistration else GroundShare.FIRST_RETURN
        summary = run_tests(args.out, ground_share, args.preregistration)
        print(json.dumps({"falsification": summary["falsification"], "dispersion_rule": summary["dispersion_rule"]}, indent=2))
    else:
        verify_v2_preregistration(args.preregistration)
        if not args.epoch:
            raise ValueError("v2 requires --epoch SITE LABEL PATH for each input epoch")
        grouped = {site: [] for site in sorted({item[0] for item in args.epoch})}
        for site, label, path in args.epoch:
            grouped[site].append((label, Path(path)))
        for site, epochs in grouped.items():
            rasterize(site, epochs, args.out, GroundShare.ANY_RETURN, args.preregistration)
        summary = run_tests(args.out, GroundShare.ANY_RETURN, args.preregistration)
        print(json.dumps({"falsification": summary["falsification"], "preregistration_sha256": summary["preregistration_sha256"]}, indent=2))


if __name__ == "__main__":
    main()
