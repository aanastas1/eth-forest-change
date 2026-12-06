# Pre-registration: predictions for a third, uncomputed Veluwe tile

Written on 6.12.2026, before any data of this tile were downloaded or computed. The tile is chosen here and fixed: **AHN 176000_454000** (1 km west of tile 1), AHN3 → AHN6, the same pipeline and settings as tiles 1 and 2 (1 m grid, stable ground: slope < 5° and ≥ 2 ground points in both epochs, LoD95, 20 m² patch filter, H = 0.10 m). The only prior information is tiles 1 and 2 (`data/results/veluwe-1m/`, `data/results/veluwe2-1m/`). Each interval is a 2-tile range widened by judgement, because two tiles cannot give a proper interval.

## Predictions

| # | Quantity (source key after the run) | Tiles 1 / 2 | Predicted interval |
|---|---|---|---|
| P1 | inflation of the naive 10 cm threshold, offset-corrected (`dod_summary.json` `inflation_factor_offset_corrected`) | 2.98 / 1.68 | **1.4 – 3.5** |
| P2 | area flagged after LoD95 + patch filter, % of valid area (`filtered_flagged_pct`) | 2.22 / 4.15 | **1.5 – 5.5** |
| P3 | median offset AHN6 − AHN3 on stable ground (`alignment.json` `stable_median_diff_m`) | −0.039 / −0.015 m | **−0.060 – 0.000 m** |
| P4 | NMAD on stable ground (`stable_nmad_m`) | 0.041 / 0.036 m | **0.030 – 0.050 m** |
| P5 | median LoD95 (`lod95_m.median`) | 0.0845 / 0.0760 m | **0.065 – 0.100 m** |
| P6 | full multiverse, 5th and 95th percentile of flagged area over 162 specifications (`multiverse_full_summary.json` `outcome.p05`, `outcome.p95`) | tile 1: 1.5 / 29.7 % | **p05 0.5 – 4 %, p95 18 – 40 %** |
| P7 | decision with the largest main effect in the full multiverse | LoD confidence on both sites | **lod_confidence_pct** |

## Rules

- A prediction is a **hit** if the computed value lies inside its interval (inclusive). P6 is a hit only if both percentiles are inside, and P7 only if the named decision is first.
- **Overall verdict.** The tile-1/2 picture is **confirmed** if at least 5 of the 7 predictions are hits **and** P1 is a hit. Otherwise it is **not confirmed**.
- Every miss is reported with its value and the side it fell on. The intervals are not changed after the run.
- If the tile has less than 50% valid cells (no ground in either epoch), the test is void and reported as such, not re-run on another tile.

## Integrity

The SHA-256 of this file is recorded in the commit that adds it (`data/results/tile3/PREREGISTRATION_tile3.sha256`). Downloading the data happens only after that commit.
