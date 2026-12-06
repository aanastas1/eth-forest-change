from __future__ import annotations

import argparse
import csv
import json
from dataclasses import asdict, dataclass
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

TILES = (
    ("Veluwe 1", "veluwe-1m"),
    ("Veluwe 2", "veluwe2-1m"),
    ("Janowskie 1", "janowskie-2m"),
    ("Janowskie 2", "janowskie2-2m"),
)
DETECTION_STRATUM = "forest"
FALSIFICATION_PREDICTIONS = ("P1", "P2")
GRIDS = ("1m", "2m")
LOD_COLORS = {68: "#d17a22", 95: "#264653"}


@dataclass(frozen=True)
class NumberSource:
    value: float
    source_file: str
    key_path: str


@dataclass(frozen=True)
class TileInflation:
    label: str
    naive_pct: float
    filtered_pct: float
    inflation: float


@dataclass(frozen=True)
class DetectionPoint:
    depth_m: float
    width_m: float
    density: str
    rate: float
    ci_low: float
    ci_high: float
    n_polygons: int


@dataclass(frozen=True)
class SpecOutcome:
    site: str
    lod_confidence_pct: int
    flagged_pct: float


@dataclass(frozen=True)
class CoverageScore:
    label: str
    mae_v1: float
    mae_v2: float
    mae_baseline: float


class Ledger:
    def __init__(self, root: Path) -> None:
        self.root = root
        self.numbers: dict[str, NumberSource] = {}

    def add(self, label: str, value: float, path: Path, key_path: str) -> float:
        self.numbers[label] = NumberSource(value, str(path.relative_to(self.root)), key_path)
        return value


def read_object(path: Path) -> dict[str, object]:
    document = json.loads(path.read_text())
    if not isinstance(document, dict):
        raise ValueError(f"Expected a JSON object in {path}")
    return document


def number(document: dict[str, object], key: str, path: Path) -> float:
    value = document[key]
    if not isinstance(value, (int, float)):
        raise ValueError(f"{path}: {key} is not a number")
    return float(value)


def load_inflation(results: Path, ledger: Ledger) -> list[TileInflation]:
    tiles: list[TileInflation] = []
    for label, folder in TILES:
        path = results / folder / "dod_summary.json"
        summary = read_object(path)
        tiles.append(
            TileInflation(
                label,
                ledger.add(f"inflation.{folder}.naive_pct", number(summary, "naive_offset_corrected_pct", path), path, "naive_offset_corrected_pct"),
                ledger.add(f"inflation.{folder}.filtered_pct", number(summary, "filtered_flagged_pct", path), path, "filtered_flagged_pct"),
                ledger.add(f"inflation.{folder}.factor", number(summary, "inflation_factor_offset_corrected", path), path, "inflation_factor_offset_corrected"),
            )
        )
    return tiles


def load_detection(path: Path, ledger: Ledger) -> list[DetectionPoint]:
    cells = read_object(path)["cells"]
    if not isinstance(cells, dict):
        raise ValueError(f"{path}: cells must be an object")
    points: list[DetectionPoint] = []
    for key, cell in cells.items():
        depth, width, density, stratum = key.split("|")
        if stratum != DETECTION_STRATUM or not isinstance(cell, dict) or cell["detection_rate"] is None:
            continue
        low, high = cell["ci95"]
        rate = ledger.add(f"detection.{key}.rate", float(cell["detection_rate"]), path, f"cells.{key}.detection_rate")
        ledger.add(f"detection.{key}.ci_low", float(low), path, f"cells.{key}.ci95[0]")
        ledger.add(f"detection.{key}.ci_high", float(high), path, f"cells.{key}.ci95[1]")
        ledger.add(f"detection.{key}.n_polygons", float(cell["n_polygons"]), path, f"cells.{key}.n_polygons")
        points.append(DetectionPoint(float(depth), float(width), density, rate, float(low), float(high), int(cell["n_polygons"])))
    if not points:
        raise ValueError(f"{path}: no {DETECTION_STRATUM} detection cells")
    return points


def load_multiverse(path: Path) -> list[SpecOutcome]:
    with path.open(newline="") as handle:
        outcomes = [SpecOutcome(row["site"], int(row["lod_confidence_pct"]), float(row["flagged_pct"])) for row in csv.DictReader(handle)]
    if not outcomes:
        raise ValueError(f"{path}: no specifications")
    return outcomes


def load_coverage(v1_path: Path, v2_path: Path, ledger: Ledger) -> list[CoverageScore]:
    v1 = read_object(v1_path)["results"]
    v2 = read_object(v2_path)["results"]
    if not isinstance(v1, dict) or not isinstance(v2, dict):
        raise ValueError("coverage summaries must contain a results object")
    scores: list[CoverageScore] = []
    for prediction in FALSIFICATION_PREDICTIONS:
        for grid in GRIDS:
            key = f"results.{prediction}.{grid}"
            scores.append(
                CoverageScore(
                    f"{prediction} {grid}",
                    ledger.add(f"coverage.v1.{prediction}.{grid}.mae_pp", float(v1[prediction][grid]["mae_model_pp"]), v1_path, f"{key}.mae_model_pp"),
                    ledger.add(f"coverage.v2.{prediction}.{grid}.mae_pp", float(v2[prediction][grid]["mae_model_pp"]), v2_path, f"{key}.mae_model_pp"),
                    ledger.add(f"coverage.baseline.{prediction}.{grid}.mae_pp", float(v1[prediction][grid]["mae_baseline_pp"]), v1_path, f"{key}.mae_baseline_pp"),
                )
            )
    return scores


def draw_inflation(axis: plt.Axes, tiles: list[TileInflation]) -> None:
    x = np.arange(len(tiles))
    axis.bar(x - 0.2, [tile.naive_pct for tile in tiles], 0.4, color="#c9c9c9", label="naive 10 cm")
    axis.bar(x + 0.2, [tile.filtered_pct for tile in tiles], 0.4, color="#264653", label="LoD95 + patch filter")
    for position, tile in zip(x, tiles):
        axis.annotate(f"×{tile.inflation:.1f}", (position, tile.naive_pct), textcoords="offset points", xytext=(0, 4), ha="center", fontsize=8)
    axis.set_xticks(x, [tile.label for tile in tiles], fontsize=8)
    axis.set(ylabel="Area flagged as change (%)", title="A. Naive thresholds inflate change on every tile")
    axis.legend(frameon=False, fontsize=8)


def draw_detection(axis: plt.Axes, points: list[DetectionPoint]) -> None:
    styles = {"full": "-", "thinned": "--"}
    colors = {3.0: "#2a6f4e", 6.0: "#7fb069"}
    for width in sorted({point.width_m for point in points}):
        for density in ("full", "thinned"):
            series = sorted((point for point in points if point.width_m == width and point.density == density), key=lambda point: point.depth_m)
            depths = [100 * point.depth_m for point in series]
            axis.plot(depths, [point.rate for point in series], styles[density], marker="o", color=colors[width], label=f"{width:g} m, {density}")
            axis.fill_between(depths, [point.ci_low for point in series], [point.ci_high for point in series], color=colors[width], alpha=0.12)
    axis.set(xlabel="Injected road depth (cm)", ylabel="Detection rate (forest)", ylim=(0, 1.02), title="B. Synthetic roads under canopy, Veluwe")
    axis.legend(frameon=False, fontsize=8)


def draw_multiverse(axis: plt.Axes, outcomes: list[SpecOutcome]) -> None:
    for offset, site in enumerate(sorted({outcome.site for outcome in outcomes})):
        marker = "o" if offset == 0 else "^"
        ordered = sorted((outcome for outcome in outcomes if outcome.site == site), key=lambda outcome: outcome.flagged_pct)
        ranks = np.linspace(0, 1, len(ordered))
        axis.scatter(ranks, [outcome.flagged_pct for outcome in ordered], s=9, marker=marker, c=[LOD_COLORS[outcome.lod_confidence_pct] for outcome in ordered])
        axis.scatter([], [], marker=marker, facecolors="none", edgecolors="#555555", s=16, label=site)
    for confidence, color in LOD_COLORS.items():
        axis.scatter([], [], marker="s", color=color, s=16, label=f"LoD {confidence}%")
    axis.set(xlabel="Specification rank (sorted)", ylabel="Area flagged as change (%)", title="C. 162 defensible analyses per site")
    axis.legend(frameon=False, fontsize=8)


def draw_coverage(axis: plt.Axes, scores: list[CoverageScore]) -> None:
    x = np.arange(len(scores))
    axis.bar(x - 0.27, [score.mae_v1 for score in scores], 0.27, color="#e76f51", label="model v1")
    axis.bar(x, [score.mae_v2 for score in scores], 0.27, color="#f4a261", label="model v2")
    axis.bar(x + 0.27, [score.mae_baseline for score in scores], 0.27, color="#8d99ae", label="baseline")
    axis.axhline(10, color="black", linewidth=0.8, linestyle=":")
    axis.set_xticks(x, [score.label for score in scores], fontsize=8)
    axis.set(ylabel="MAE of block coverage (pp)", title="D. Pre-registered coverage model: both versions rejected")
    axis.legend(frameon=False, fontsize=8)


def run(root: Path) -> tuple[Path, Path]:
    results = root / "data/results"
    ledger = Ledger(root)
    tiles = load_inflation(results, ledger)
    detection = load_detection(results / "inject/recovery_summary.json", ledger)
    multiverse = load_multiverse(results / "multiverse_full/multiverse_full.csv")
    coverage = load_coverage(results / "coverage/coverage_summary.json", results / "coverage/coverage_v2_summary.json", ledger)
    figure, axes = plt.subplots(2, 2, figsize=(13, 9.5))
    draw_inflation(axes[0, 0], tiles)
    draw_detection(axes[0, 1], detection)
    draw_multiverse(axes[1, 0], multiverse)
    draw_coverage(axes[1, 1], coverage)
    figure.tight_layout()
    output = results / "synthesis"
    output.mkdir(parents=True, exist_ok=True)
    image = output / "synthesis.png"
    figure.savefig(image, dpi=200)
    plt.close(figure)
    numbers = output / "FINDINGS_numbers.json"
    numbers.write_text(json.dumps({label: asdict(source) for label, source in sorted(ledger.numbers.items())}, indent=2))
    return image, numbers


def main() -> None:
    parser = argparse.ArgumentParser(description="Run with `python -m scripts.eth_figures` from the checkout root.")
    parser.add_argument("--root", type=Path, default=Path.cwd())
    arguments = parser.parse_args()
    image, numbers = run(arguments.root.resolve())
    print(image)
    print(numbers)


if __name__ == "__main__":
    main()
