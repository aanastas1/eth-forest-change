from __future__ import annotations

import argparse
import csv
import json
from dataclasses import dataclass
from pathlib import Path
from typing import TypeAlias

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import rasterio

from scripts.eth_change_dod import hillshade, load_inputs

JsonValue: TypeAlias = dict[str, object] | list[object] | str | int | float | bool | None


@dataclass(frozen=True)
class NumberSource:
    value: int | float
    source_file: str
    json_key_path: str


@dataclass(frozen=True)
class DetectionCell:
    depth_m: float
    width_m: float
    density: str
    stratum: str
    detection_rate: float
    ci_low: float
    ci_high: float
    n_polygons: int
    n_blocks: int
    key_path: str


@dataclass(frozen=True)
class CoveragePoint:
    prediction: str
    cell_m: float
    observed: float
    predicted: float
    key_path: str


@dataclass(frozen=True)
class MultiversePoint:
    site: str
    varied: str
    value: float
    flagged_pct: float
    key_path: str


def read_json(path: Path) -> JsonValue:
    return json.loads(path.read_text())


def load_detection(path: Path) -> list[DetectionCell]:
    if not path.is_file():
        raise FileNotFoundError(f"Required injection recovery summary is missing: {path}")
    document = read_json(path)
    if not isinstance(document, dict) or not isinstance(document.get("cells"), list):
        raise ValueError(f"Invalid detection summary schema: {path}")
    cells: list[DetectionCell] = []
    for index, raw in enumerate(document["cells"]):
        if not isinstance(raw, dict):
            raise ValueError(f"Invalid detection cell at cells[{index}]")
        density = raw["density"]
        stratum = raw["stratum"]
        if density not in ("full", "thinned") or stratum not in ("forest", "open"):
            raise ValueError(f"Invalid detection category at cells[{index}]")
        cells.append(DetectionCell(float(raw["depth_m"]), float(raw["width_m"]), str(density), str(stratum), float(raw["detection_rate"]), float(raw["ci_low"]), float(raw["ci_high"]), int(raw["n_polygons"]), int(raw["n_blocks"]), f"cells[{index}]"))
    if not cells:
        raise ValueError(f"Detection summary has no cells: {path}")
    return cells


def load_coverage(path: Path) -> list[CoveragePoint]:
    document = read_json(path)
    if not isinstance(document, dict) or not isinstance(document.get("results"), dict):
        raise ValueError(f"Invalid coverage summary schema: {path}")
    points: list[CoveragePoint] = []
    results = document["results"]
    for prediction, prediction_data in results.items():
        if not isinstance(prediction_data, dict):
            raise ValueError(f"Invalid coverage prediction: {prediction}")
        for cell, metrics in prediction_data.items():
            if not isinstance(metrics, dict):
                raise ValueError(f"Invalid coverage cell: {prediction}/{cell}")
            points.append(CoveragePoint(str(prediction), float(metrics["cell_m"]), float(metrics["observed_mean_pct"]), float(metrics["model_mean_pct"]), f"results.{prediction}.{cell}"))
    if not points:
        raise ValueError(f"Coverage summary has no result points: {path}")
    return points


def load_multiverse(path: Path) -> list[MultiversePoint]:
    points: list[MultiversePoint] = []
    with path.open(newline="") as stream:
        for index, row in enumerate(csv.DictReader(stream)):
            points.append(MultiversePoint(row["site"], row["varied"], float(row["cell_m"]), float(row["flagged_pct"]), f"row[{index}]"))
    sites = {point.site for point in points}
    if not points or len(sites) < 2:
        raise ValueError(f"Multiverse CSV must contain both sites: {path}")
    return points


def add_number(numbers: dict[str, NumberSource], label: str, value: int | float, source: Path, key_path: str) -> None:
    numbers[label] = NumberSource(value, str(source), key_path)


def draw_detection(axis: plt.Axes, path: Path, numbers: dict[str, NumberSource]) -> None:
    cells = load_detection(path)
    categories = sorted({(cell.density, cell.stratum, cell.width_m) for cell in cells})
    colors = {"forest": "#2a6f4e", "open": "#d17a22"}
    for density, stratum, width in categories:
        subset = sorted((cell for cell in cells if (cell.density, cell.stratum, cell.width_m) == (density, stratum, width)), key=lambda cell: cell.depth_m)
        x = [cell.depth_m for cell in subset]
        y = [cell.detection_rate for cell in subset]
        low = [cell.detection_rate - cell.ci_low for cell in subset]
        high = [cell.ci_high - cell.detection_rate for cell in subset]
        axis.errorbar(x, y, yerr=[low, high], marker="o", color=colors[stratum], linestyle="-" if density == "full" else "--", label=f"{stratum}, {density}, {width:g} m")
        for i, cell in enumerate(subset):
            stem = f"detection.{density}.{stratum}.{width:g}m.point{i}"
            for suffix, value, key in (("depth_m", cell.depth_m, "depth_m"), ("rate", cell.detection_rate, "detection_rate"), ("ci_low", cell.ci_low, "ci_low"), ("ci_high", cell.ci_high, "ci_high")):
                add_number(numbers, f"{stem}.{suffix}", value, path, f"{cell.key_path}.{key}")
    axis.set(xlabel="Burial depth (m)", ylabel="Detection rate", ylim=(0, 1.04))
    axis.legend(frameon=False, fontsize=7)


def draw_coverage(axis: plt.Axes, path: Path, numbers: dict[str, NumberSource]) -> None:
    points = load_coverage(path)
    x = np.arange(len(points))
    axis.plot(x, [point.observed for point in points], "o", label="Observed", color="#264653")
    axis.plot(x, [point.predicted for point in points], "s", label="Predicted", color="#e76f51")
    axis.set_xticks(x, [f"{point.prediction}\n{point.cell_m:g} m" for point in points], fontsize=7)
    axis.set(ylabel="Coverage (%)", ylim=(0, 105))
    axis.legend(frameon=False)
    for index, point in enumerate(points):
        add_number(numbers, f"coverage.{point.prediction}.{point.cell_m:g}m.observed_pct", point.observed, path, f"{point.key_path}.observed_mean_pct")
        add_number(numbers, f"coverage.{point.prediction}.{point.cell_m:g}m.predicted_pct", point.predicted, path, f"{point.key_path}.model_mean_pct")


def draw_multiverse(axis: plt.Axes, path: Path, numbers: dict[str, NumberSource]) -> None:
    points = load_multiverse(path)
    sites = sorted({point.site for point in points})
    offsets = {site: index * 0.13 for index, site in enumerate(sites)}
    for site in sites:
        subset = [point for point in points if point.site == site]
        for index, point in enumerate(subset):
            key = f"multiverse.{site}.{point.varied}.row{index}"
            axis.scatter(index + offsets[site], point.flagged_pct, s=12, label=site if index == 0 else None)
            add_number(numbers, f"{key}.varied_value", point.value, path, f"{point.key_path}.cell_m")
            add_number(numbers, f"{key}.flagged_pct", point.flagged_pct, path, f"{point.key_path}.flagged_pct")
    axis.set(xlabel="Specification rows (grouped by varied decision)", ylabel="Flagged area (%)")
    axis.legend(frameon=False)


def draw_dod(axis: plt.Axes, site_dir: Path, numbers: dict[str, NumberSource]) -> None:
    dtm_path = site_dir / "dtm_late.tif"
    patches_path = site_dir / "change_class_patches.tif"
    if not dtm_path.is_file() or not patches_path.is_file():
        raise FileNotFoundError(f"DoD panel requires both source rasters: {dtm_path} and {patches_path}")
    inputs = load_inputs(site_dir)
    with rasterio.open(patches_path) as source:
        patches = source.read(1)
        if patches.shape != inputs.dtm_late.shape or source.transform != inputs.grid.transform or source.crs != inputs.grid.crs:
            raise ValueError(f"Patch classes do not align with DTM grid: {patches_path}")
    axis.imshow(hillshade(inputs.dtm_late, inputs.grid.cell_m), cmap="gray", vmin=0.0, vmax=1.0)
    axis.imshow(np.ma.masked_where(patches != 2, np.ones(patches.shape)), cmap="Blues", vmin=0, vmax=1, alpha=0.8)
    axis.imshow(np.ma.masked_where(patches != 3, np.ones(patches.shape)), cmap="Reds", vmin=0, vmax=1, alpha=0.8)
    axis.set_axis_off()
    numbers["dod.raster"] = NumberSource(1, str(patches_path), "band[1] pixel values {0,1,2,3}; class 2=lowering, 3=raising")
    numbers["dod.cell_size_m"] = NumberSource(inputs.grid.cell_m, str(site_dir / "alignment.json"), "cell_m")


def run(root: Path) -> tuple[Path, Path]:
    results = root / "data/results"
    detection_path = results / "inject/recovery_summary.json"
    coverage_path = results / "coverage/coverage_summary.json"
    multiverse_path = results / "multiverse/multiverse.csv"
    site_dir = results / "veluwe-1m"
    numbers: dict[str, NumberSource] = {}
    figure, axes = plt.subplots(2, 2, figsize=(12, 9), constrained_layout=True)
    try:
        draw_detection(axes[0, 0], detection_path, numbers)
        axes[0, 0].set_title("(a) Injection detection")
        draw_coverage(axes[0, 1], coverage_path, numbers)
        axes[0, 1].set_title("(b) Coverage: observed vs predicted")
        draw_multiverse(axes[1, 0], multiverse_path, numbers)
        axes[1, 0].set_title("(c) Multiverse specification curve")
        draw_dod(axes[1, 1], site_dir, numbers)
        axes[1, 1].set_title("(d) Veluwe DoD map")
        output = results / "synthesis"
        output.mkdir(parents=True, exist_ok=True)
        image_path = output / "synthesis.png"
        findings_path = output / "FINDINGS_numbers.json"
        figure.savefig(image_path, dpi=200)
        findings = {key: {"value": item.value, "source_file": item.source_file, "json_key_path": item.json_key_path} for key, item in numbers.items()}
        findings_path.write_text(json.dumps(findings, indent=2) + "\n")
    finally:
        plt.close(figure)
    return image_path, findings_path


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    args = parser.parse_args()
    image_path, findings_path = run(args.root)
    print(f"Wrote {image_path}")
    print(f"Wrote {findings_path}")


if __name__ == "__main__":
    main()
