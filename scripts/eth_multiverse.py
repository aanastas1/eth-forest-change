from __future__ import annotations

import argparse
import csv
import itertools
import json
from dataclasses import asdict, dataclass, replace
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from scripts.eth_change_dod import Inputs, RasterGrid, area_summary, compute_dod, filter_patches
from scripts.eth_change_dtm import Grid, GroundRaster, common_grid, ground_raster, nmad, stable_mask

CELL_SIZES_M = (1.0, 2.0, 5.0)
STABLE_SLOPES_DEG = (3.0, 5.0, 10.0)
MIN_GROUND_POINTS = (1, 2, 4)
LOD_MULTIPLIERS = {68: 1.0, 95: 1.96}
PATCH_AREAS_M2 = (0.0, 20.0, 50.0)
DECISIONS = ("cell_m", "max_slope_deg", "min_ground_points", "lod_confidence_pct", "patch_area_m2")
DECISION_LABELS = {
    "cell_m": "cell {} m",
    "max_slope_deg": "stable slope < {}°",
    "min_ground_points": "min ground pts {}",
    "lod_confidence_pct": "LoD {}%",
    "patch_area_m2": "patch filter {} m²",
}
DEFAULT_RAW_DIR = Path.home() / "Desktop/Projects/eth-forest-change/data/raw"


@dataclass(frozen=True)
class Spec:
    cell_m: float
    max_slope_deg: float
    min_ground_points: int
    lod_confidence_pct: int
    patch_area_m2: float

    def value(self, decision: str) -> float:
        return float(asdict(self)[decision])


@dataclass(frozen=True)
class Site:
    name: str
    early: Path
    late: Path
    baseline: Spec


@dataclass(frozen=True)
class Outcome:
    flagged_pct: float
    lowering_pct: float
    raising_pct: float
    offset_m: float
    nmad_m: float
    stable_cells: int
    valid_cells: int


@dataclass(frozen=True)
class Run:
    site: str
    varied: str
    spec: Spec
    outcome: Outcome

    def row(self) -> dict[str, str | float | int]:
        return {"site": self.site, "varied": self.varied, **asdict(self.spec), **asdict(self.outcome)}


@dataclass(frozen=True)
class Influence:
    rank: int
    decision: str
    baseline_value: float
    flagged_pct_by_value: dict[str, float]
    range_pp: float


@dataclass(frozen=True)
class Spread:
    min: float
    median: float
    max: float


@dataclass(frozen=True)
class SiteSummary:
    runs: int
    baseline: Spec
    baseline_flagged_pct: float
    flagged_pct: Spread
    offset_m: Spread
    nmad_m: Spread
    influence_ranked: list[Influence]


@dataclass(frozen=True)
class GroundPair:
    grid: Grid
    early: GroundRaster
    late: GroundRaster


@dataclass(frozen=True)
class FullSummary:
    runs: int
    outcome: dict[str, float]
    baseline_outcome: float
    baseline_rank: int
    main_effects: dict[str, dict[str, float]]
    strongest_main_effect: str
    interactions: dict[str, dict[str, float]]
    strongest_interaction: str
    r_squared_main: float
    r_squared_pairwise: float


def sites(raw_dir: Path) -> list[Site]:
    baseline = Spec(1.0, 5.0, 2, 95, 20.0)
    return [
        Site(
            "veluwe",
            raw_dir / "ahn-veluwe-177000_454000/AHN3_C_177000_454000.COPC.LAZ",
            raw_dir / "ahn-veluwe-177000_454000/AHN6_2025_C_177000_454000.COPC.LAZ",
            baseline,
        ),
        Site(
            "janowskie",
            raw_dir / "gugik-M-34-57-B-b-1-4-2-2013/5406_514269_M-34-57-B-b-1-4-2.laz",
            raw_dir / "gugik-M-34-57-B-b-1-4-2-2025/83501_1762551_M-34-57-B-b-1-4-2.laz",
            replace(baseline, cell_m=2.0),
        ),
    ]


def custom_sites(definitions: list[list[str]]) -> list[Site]:
    return [Site(name, Path(early), Path(late), Spec(float(cell), 5.0, 2, 95, 20.0)) for name, early, late, cell in definitions]


def one_at_a_time(baseline: Spec) -> list[tuple[str, Spec]]:
    return [
        ("baseline", baseline),
        *(("cell_m", replace(baseline, cell_m=v)) for v in CELL_SIZES_M if v != baseline.cell_m),
        *(("max_slope_deg", replace(baseline, max_slope_deg=v)) for v in STABLE_SLOPES_DEG if v != baseline.max_slope_deg),
        *(("min_ground_points", replace(baseline, min_ground_points=v)) for v in MIN_GROUND_POINTS if v != baseline.min_ground_points),
        *(("lod_confidence_pct", replace(baseline, lod_confidence_pct=v)) for v in LOD_MULTIPLIERS if v != baseline.lod_confidence_pct),
        *(("patch_area_m2", replace(baseline, patch_area_m2=v)) for v in PATCH_AREAS_M2 if v != baseline.patch_area_m2),
    ]


def full_grid() -> list[Spec]:
    specs = [
        Spec(cell, slope, points, lod, patch)
        for cell, slope, points, lod, patch in itertools.product(
            CELL_SIZES_M, STABLE_SLOPES_DEG, MIN_GROUND_POINTS, LOD_MULTIPLIERS, PATCH_AREAS_M2
        )
    ]
    if len(specs) != 162 or len(set(specs)) != 162:
        raise ValueError("Full specification grid must contain 162 unique specifications")
    return specs


def full_site(site: Site, cache_dir: Path) -> list[Run]:
    specs = full_grid()
    grounds = {
        cell: load_ground(site.early, site.late, cell, cache_dir / f"{site.name}_{cell:g}m.npz")
        for cell in CELL_SIZES_M
    }
    return [Run(site.name, "full", spec, evaluate(grounds[spec.cell_m], spec)) for spec in specs]


def load_ground(early: Path, late: Path, cell_m: float, cache: Path) -> GroundPair:
    early_resolved = early.resolve()
    late_resolved = late.resolve()
    early_stat = early.stat()
    late_stat = late.stat()
    metadata = {
        "early_path": str(early_resolved),
        "early_size": early_stat.st_size,
        "early_mtime_ns": early_stat.st_mtime_ns,
        "late_path": str(late_resolved),
        "late_size": late_stat.st_size,
        "late_mtime_ns": late_stat.st_mtime_ns,
        "cell_m": cell_m,
    }
    if cache.exists():
        with np.load(cache) as stored:
            stored_metadata = json.loads(str(stored["metadata"].item()))
            if stored_metadata == metadata:
                grid = Grid(*(float(v) for v in stored["grid_xyc"]), *(int(v) for v in stored["grid_shape"]))
                return GroundPair(
                    grid,
                    GroundRaster(stored["early_mean_z"], stored["early_count"]),
                    GroundRaster(stored["late_mean_z"], stored["late_count"]),
                )
    grid = common_grid([early, late], cell_m)
    pair = GroundPair(grid, ground_raster(early, grid), ground_raster(late, grid))
    cache.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        cache,
        grid_xyc=np.array([grid.x0, grid.y1, grid.cell]),
        grid_shape=np.array([grid.cols, grid.rows]),
        early_mean_z=pair.early.mean_z,
        early_count=pair.early.count,
        late_mean_z=pair.late.mean_z,
        late_count=pair.late.count,
        metadata=np.array(json.dumps(metadata)),
    )
    return pair


def evaluate(ground: GroundPair, spec: Spec) -> Outcome:
    cell = ground.grid.cell
    if not np.isclose(cell, spec.cell_m):
        raise ValueError(f"Ground rasters have cell {cell} m, spec asks for {spec.cell_m} m")
    stable = stable_mask(ground.early, ground.late, cell, spec.max_slope_deg, spec.min_ground_points)
    if not stable.any():
        raise ValueError("Stable mask contains no cells; cannot compute the stable offset or NMAD")
    diff = ground.late.mean_z - ground.early.mean_z
    stable_diff = diff[stable]
    inputs = Inputs(
        ground.late.mean_z,
        ground.early.count,
        ground.late.count,
        diff,
        stable,
        RasterGrid(ground.grid.transform(), None, diff.shape, cell),
        float(np.median(stable_diff)),
        nmad(stable_diff),
    )
    _, _, classes, valid = compute_dod(inputs, LOD_MULTIPLIERS[spec.lod_confidence_pct])
    filtered, _ = filter_patches(classes, cell, spec.patch_area_m2)
    areas = area_summary(filtered, valid, cell * cell)
    lowering = areas["lowering"]["valid_area_pct"]
    raising = areas["raising"]["valid_area_pct"]
    return Outcome(
        lowering + raising,
        lowering,
        raising,
        inputs.stable_median_diff_m,
        inputs.stable_nmad_m,
        int(stable.sum()),
        int(valid.sum()),
    )


def run_site(site: Site, cache_dir: Path) -> list[Run]:
    specs = one_at_a_time(site.baseline)
    grounds = {
        cell: load_ground(site.early, site.late, cell, cache_dir / f"{site.name}_{cell:g}m.npz")
        for cell in sorted({spec.cell_m for _, spec in specs})
    }
    return [Run(site.name, varied, spec, evaluate(grounds[spec.cell_m], spec)) for varied, spec in specs]


def influences(runs: list[Run]) -> list[Influence]:
    baseline = baseline_run(runs)
    unranked: list[tuple[str, dict[str, float], float]] = []
    for decision in DECISIONS:
        group = sorted([baseline, *(run for run in runs if run.varied == decision)], key=lambda run: run.spec.value(decision))
        flagged = [run.outcome.flagged_pct for run in group]
        by_value = {f"{run.spec.value(decision):g}": run.outcome.flagged_pct for run in group}
        unranked.append((decision, by_value, max(flagged) - min(flagged)))
    unranked.sort(key=lambda item: -item[2])
    return [
        Influence(rank, decision, baseline.spec.value(decision), by_value, range_pp)
        for rank, (decision, by_value, range_pp) in enumerate(unranked, start=1)
    ]


def baseline_run(runs: list[Run]) -> Run:
    return next(run for run in runs if run.varied == "baseline")


def site_summary(runs: list[Run]) -> SiteSummary:
    flagged = np.array([run.outcome.flagged_pct for run in runs])
    offsets = [run.outcome.offset_m for run in runs]
    nmads = [run.outcome.nmad_m for run in runs]
    baseline = baseline_run(runs)
    return SiteSummary(
        len(runs),
        baseline.spec,
        baseline.outcome.flagged_pct,
        Spread(float(flagged.min()), float(np.median(flagged)), float(flagged.max())),
        Spread(min(offsets), float(np.median(offsets)), max(offsets)),
        Spread(min(nmads), float(np.median(nmads)), max(nmads)),
        influences(runs),
    )


def write_csv(path: Path, runs: list[Run]) -> None:
    rows = [run.row() for run in runs]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def design_matrix(runs: list[Run], pairwise: bool) -> np.ndarray:
    columns = [np.ones(len(runs))]
    encoded: dict[str, list[np.ndarray]] = {}
    for decision in DECISIONS:
        values = sorted({run.spec.value(decision) for run in runs})
        encoded[decision] = [
            np.array([float(run.spec.value(decision) == value) for run in runs]) for value in values[1:]
        ]
        columns.extend(encoded[decision])
    if pairwise:
        columns.extend(
            left * right
            for first, second in itertools.combinations(DECISIONS, 2)
            for left in encoded[first]
            for right in encoded[second]
        )
    return np.column_stack(columns)


def r_squared(matrix: np.ndarray, outcomes: np.ndarray) -> float:
    fitted = matrix @ np.linalg.lstsq(matrix, outcomes, rcond=None)[0]
    total = float(np.sum((outcomes - outcomes.mean()) ** 2))
    residual = float(np.sum((outcomes - fitted) ** 2))
    return 1.0 if np.isclose(total, 0.0) and np.isclose(residual, 0.0) else 1.0 - residual / total


def full_summary(runs: list[Run], baseline: Spec) -> FullSummary:
    ordered = sorted(runs, key=lambda run: run.outcome.flagged_pct)
    outcomes = np.array([run.outcome.flagged_pct for run in runs])
    main_effects: dict[str, dict[str, float]] = {}
    main_ranges: dict[str, float] = {}
    for decision in DECISIONS:
        means = {
            f"{value:g}": float(np.mean([run.outcome.flagged_pct for run in runs if run.spec.value(decision) == value]))
            for value in sorted({run.spec.value(decision) for run in runs})
        }
        main_effects[decision] = means
        main_ranges[decision] = max(means.values()) - min(means.values())
    interactions: dict[str, dict[str, float]] = {}
    for first, second in itertools.combinations(DECISIONS, 2):
        differences = []
        first_values = sorted({run.spec.value(first) for run in runs})
        second_values = sorted({run.spec.value(second) for run in runs})
        for a1, a2 in itertools.combinations(first_values, 2):
            for b1, b2 in itertools.combinations(second_values, 2):
                cell_means = {
                    (a, b): float(np.mean([
                        run.outcome.flagged_pct for run in runs
                        if run.spec.value(first) == a and run.spec.value(second) == b
                    ]))
                    for a, b in itertools.product((a1, a2), (b1, b2))
                }
                differences.append(abs(cell_means[(a2, b2)] - cell_means[(a2, b1)] - cell_means[(a1, b2)] + cell_means[(a1, b1)]))
        interactions[f"{first} × {second}"] = {"difference_of_differences_range": max(differences)}
    strongest_main = max(main_ranges, key=main_ranges.get)
    strongest_interaction = max(interactions, key=lambda pair: interactions[pair]["difference_of_differences_range"])
    baseline_values = asdict(baseline)
    baseline_rows = [run for run in runs if asdict(run.spec) == baseline_values]
    if len(baseline_rows) != 1:
        raise ValueError("Full grid must contain exactly one baseline specification")
    baseline_run_item = baseline_rows[0]
    baseline_rank = next(index for index, run in enumerate(ordered, start=1) if run is baseline_run_item)
    return FullSummary(
        len(runs),
        {
            "min": float(outcomes.min()), "p05": float(np.percentile(outcomes, 5)),
            "median": float(np.median(outcomes)), "p95": float(np.percentile(outcomes, 95)),
            "max": float(outcomes.max()),
        },
        baseline_run_item.outcome.flagged_pct,
        baseline_rank,
        main_effects,
        strongest_main,
        interactions,
        strongest_interaction,
        r_squared(design_matrix(runs, False), outcomes),
        r_squared(design_matrix(runs, True), outcomes),
    )


def write_full_plot(path: Path, runs_by_site: dict[str, list[Run]], baselines: dict[str, Spec]) -> None:
    figure, axes = plt.subplots(2, len(runs_by_site), figsize=(8 * len(runs_by_site), 10), squeeze=False,
                                gridspec_kw={"height_ratios": [1, 1.4]})
    for column, (site, runs) in enumerate(runs_by_site.items()):
        ordered = sorted(runs, key=lambda run: run.outcome.flagged_pct)
        positions = np.arange(len(ordered))
        baseline_values = asdict(baselines[site])
        baseline_positions = [i for i, run in enumerate(ordered) if asdict(run.spec) == baseline_values]
        top, bottom = axes[0, column], axes[1, column]
        top.scatter(positions, [run.outcome.flagged_pct for run in ordered], color="#264653", s=14)
        top.scatter(baseline_positions, [ordered[i].outcome.flagged_pct for i in baseline_positions], color="#d62828", s=42, zorder=3)
        top.set_title(f"{site}: 162 specifications; baseline in red")
        top.set_ylabel("Flagged change, % of valid area")
        top.grid(axis="y", color="#dddddd")
        labels = indicator_labels(ordered)
        for row, (decision, value) in enumerate(labels):
            used = [i for i, run in enumerate(ordered) if run.spec.value(decision) == value]
            bottom.scatter(used, [row] * len(used), marker="s", s=5, color="#264653")
        bottom.set_yticks(range(len(labels)))
        bottom.set_yticklabels([DECISION_LABELS[decision].format(f"{value:g}") for decision, value in labels])
        bottom.set_ylim(len(labels) - 0.5, -0.5)
        bottom.set_xlabel("Specifications sorted by flagged area")
        bottom.grid(axis="y", color="#eeeeee")
    figure.tight_layout()
    figure.savefig(path, dpi=150)
    plt.close(figure)


def full_results_markdown(summary: dict[str, FullSummary]) -> str:
    lines = ["# Full multiverse results", "", "Values are read from `multiverse_full_summary.json`.", ""]
    for site, data in summary.items():
        effect = data.main_effects[data.strongest_main_effect]
        lines.extend([
            f"## {site}", "",
            f"- Outcome range: {data.outcome['min']:.4f}% to {data.outcome['max']:.4f}%.",
            f"- Baseline outcome: {data.baseline_outcome:.4f}%; rank {data.baseline_rank} of {data.runs}.",
            f"- Largest main effect: {data.strongest_main_effect} (value means: {effect}).",
            f"- Strongest interaction: {data.strongest_interaction} (difference-of-differences range {data.interactions[data.strongest_interaction]['difference_of_differences_range']:.4f}).",
            f"- OLS R²: main effects {data.r_squared_main:.6f}; main plus pairwise interactions {data.r_squared_pairwise:.6f}.", "",
        ])
    return "\n".join(lines)


def indicator_labels(runs: list[Run]) -> list[tuple[str, float]]:
    return [(decision, value) for decision in DECISIONS for value in sorted({run.spec.value(decision) for run in runs})]


def write_plot(path: Path, runs_by_site: dict[str, list[Run]]) -> None:
    figure, axes = plt.subplots(
        2, len(runs_by_site), figsize=(6.5 * len(runs_by_site), 8), sharex="col", gridspec_kw={"height_ratios": [1, 1.3]}
    )
    for column, (site, runs) in enumerate(runs_by_site.items()):
        ordered = sorted(runs, key=lambda run: run.outcome.flagged_pct)
        positions = np.arange(len(ordered))
        top, bottom = axes[0, column], axes[1, column]
        colors = ["#d62828" if run.varied == "baseline" else "#264653" for run in ordered]
        top.scatter(positions, [run.outcome.flagged_pct for run in ordered], c=colors, s=40, zorder=3)
        top.set_title(f"{site}: {len(ordered)} runs, baseline in red")
        top.set_ylabel("Flagged change, % of valid area")
        top.grid(axis="y", color="#dddddd")
        labels = indicator_labels(ordered)
        for row, (decision, value) in enumerate(labels):
            used = [i for i, run in enumerate(ordered) if np.isclose(run.spec.value(decision), value)]
            bottom.scatter(used, [row] * len(used), marker="s", s=30, color="#264653")
        bottom.set_yticks(range(len(labels)))
        bottom.set_yticklabels([DECISION_LABELS[decision].format(f"{value:g}") for decision, value in labels])
        bottom.set_ylim(len(labels) - 0.5, -0.5)
        bottom.set_xticks(positions)
        bottom.set_xlabel("Runs sorted by outcome")
        bottom.grid(axis="y", color="#eeeeee")
    figure.tight_layout()
    figure.savefig(path, dpi=150)
    plt.close(figure)


def results_markdown(summary: dict[str, SiteSummary]) -> str:
    lines = [
        "# Multiverse: jak decyzje analityka zmieniają procent powierzchni ze zmianą",
        "",
        "Liczby pochodzą z `multiverse_summary.json` i `multiverse.csv` (`scripts/eth_multiverse.py`).",
        "Schemat: każda decyzja zmieniana osobno wokół wariantu bazowego; pełnej siatki 162 wariantów nie liczono.",
        "Wynik: procent ważnej powierzchni oznaczony jako zmiana (obniżenie + podniesienie) po filtrze łat.",
        "Wpływ decyzji = zakres wyniku (max minus min, w punktach procentowych), gdy zmienia się tylko ta decyzja.",
        "",
    ]
    for site, data in summary.items():
        base = data.baseline
        lines += [
            f"## {site}",
            "",
            f"- Wariant bazowy: oczko {base.cell_m:g} m, nachylenie < {base.max_slope_deg:g}°, min. {base.min_ground_points} pkt gruntu, "
            f"LoD {base.lod_confidence_pct}%, filtr łat {base.patch_area_m2:g} m²; wynik **{data.baseline_flagged_pct:.2f}%**.",
            f"- {data.runs} wariantów: min {data.flagged_pct.min:.2f}%, "
            f"mediana {data.flagged_pct.median:.2f}%, max {data.flagged_pct.max:.2f}%.",
            f"- Przesunięcie (mediana komórek stabilnych): {data.offset_m.min:.4f} do {data.offset_m.max:.4f} m; "
            f"NMAD: {data.nmad_m.min:.4f} do {data.nmad_m.max:.4f} m.",
            "",
            "| ranga | decyzja | baza | wynik dla wartości (%) | zakres (pp) |",
            "|---|---|---|---|---|",
        ]
        for item in data.influence_ranked:
            values = ", ".join(f"{key}: {pct:.2f}" for key, pct in item.flagged_pct_by_value.items())
            lines.append(f"| {item.rank} | {item.decision} | {item.baseline_value:g} | {values} | {item.range_pp:.2f} |")
        lines.append("")
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--raw-dir", type=Path, default=DEFAULT_RAW_DIR)
    parser.add_argument("--out", type=Path, default=Path("data/results/multiverse"))
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--site", nargs=4, action="append", metavar=("NAME", "EARLY", "LATE", "CELL_M"))
    arguments = parser.parse_args()
    chosen = custom_sites(arguments.site) if arguments.site else sites(arguments.raw_dir)

    arguments.out.mkdir(parents=True, exist_ok=True)
    if arguments.full:
        full_runs_by_site = {site.name: full_site(site, arguments.out / "cache") for site in chosen}
        full_runs = [run for runs in full_runs_by_site.values() for run in runs]
        baseline_by_site = {site.name: site.baseline for site in chosen}
        full_summaries = {
            site: full_summary(runs, baseline_by_site[site]) for site, runs in full_runs_by_site.items()
        }
        write_csv(arguments.out / "multiverse_full.csv", full_runs)
        summary_json = json.dumps({site: asdict(data) for site, data in full_summaries.items()}, indent=2, ensure_ascii=False)
        (arguments.out / "multiverse_full_summary.json").write_text(summary_json)
        write_full_plot(arguments.out / "specification_curve.png", full_runs_by_site, baseline_by_site)
        (arguments.out / "RESULTS.md").write_text(full_results_markdown(full_summaries))
        print(summary_json)
        return
    runs_by_site = {site.name: run_site(site, arguments.out / "cache") for site in chosen}
    all_runs = [run for runs in runs_by_site.values() for run in runs]
    summary = {site: site_summary(runs) for site, runs in runs_by_site.items()}
    write_csv(arguments.out / "multiverse.csv", all_runs)
    summary_json = json.dumps({site: asdict(data) for site, data in summary.items()}, indent=2, ensure_ascii=False)
    (arguments.out / "multiverse_summary.json").write_text(summary_json)
    write_plot(arguments.out / "multiverse.png", runs_by_site)
    (arguments.out / "RESULTS.md").write_text(results_markdown(summary))
    print(summary_json)


if __name__ == "__main__":
    main()
