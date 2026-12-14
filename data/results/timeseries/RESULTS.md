# AHN time series on Veluwe tile 1 (177000_454000)

Four AHN epochs of the same 1 km² tile, processed with the same code and settings as the main analysis (1 m grid, stable ground: slope < 5° and ≥ 2 ground points in both epochs, LoD95, 20 m² patch filter). Each pair folder holds `alignment.json` and `dod_summary.json`; the numbers below come from them. Ground density is the mean of `ground_count_*.tif` (not in the repository; recreated by the run).

## Epochs

| Epoch | File | Bytes | SHA-256 | Survey date |
|---|---|---|---|---|
| AHN1 | none: only a 5 m DTM exists, no point cloud | | | skipped |
| AHN2 | `AHN2_C_177000_454000.COPC.LAZ` | 87 308 199 | 9feb07c87778158693897478f059924fa3683eb03c284daaf173ae9bc9c11ae7 | not in the file (GPS time is 0); AHN2 was flown 2007–2012 |
| AHN3 | `AHN3_C_177000_454000.COPC.LAZ` | 175 251 579 | ac1a6e2b7f8ffab3fdd1bba3b4ee5791336830ac6153e2bffcaf342f6e086304 | 21 Jan 2018 |
| AHN4 | `AHN4_C_177000_454000.COPC.LAZ` | 334 217 527 | 494d919ade05bea34121d139f22efc5d236315e38f859b32741c981cac6cf472 | 12 Feb 2022 (from GPS time) |
| AHN5 | none as a 1 km tile: only 5 × 6.25 km sheets of several GB | | | skipped |
| AHN6 | `AHN6_2025_C_177000_454000.COPC.LAZ` | 569 328 184 | a25d7a49cb60ec098cf911a447f4e3ebd47034bc9ecfb116a2b902cbdee59311 | 17 Feb 2025 |

AHN2 and AHN4 were downloaded on 6.12.2026 from https://basisdata.nl/hwh-ahn/.

## Per epoch

| Epoch | 1 m cells with ground | Mean ground points/m² |
|---|---|---|
| AHN2 | 89.8% | 7.7 |
| AHN3 | 90.0% | 6.9 |
| AHN4 | 92.9% | 14.2 |
| AHN6 | 92.1% | 13.9 |

## Per pair

| Pair | Offset (median, stable) | NMAD | Median LoD95 | Naive 10 cm | LoD95 + patch filter | Inflation |
|---|---|---|---|---|---|---|
| AHN2 → AHN3 | −0.3 cm | 6.2 cm | 12.8 cm | 14.97% | 2.58% | ×5.81 |
| AHN3 → AHN4 | −3.1 cm | 3.9 cm | 8.0 cm | 6.58% | 3.10% | ×2.13 |
| AHN4 → AHN6 | −0.9 cm | 2.2 cm | 4.6 cm | 1.94% | 2.01% | ×0.96 |
| AHN2 → AHN6 | −4.6 cm | 6.2 cm | 12.5 cm | 15.40% | 3.02% | ×5.10 |
| AHN3 → AHN6 (main analysis) | −3.9 cm | 4.1 cm | 8.45 cm | 6.62% | 2.22% | ×2.98 |

## What this shows

- **Survey precision improves across generations.** NMAD on stable ground falls from 6.2 cm (pairs with AHN2) to 2.2 cm (AHN4 → AHN6), and the median LoD95 from 12.8 to 4.6 cm. The minimum depth that LoD95 can separate from noise therefore falls about threefold. The median LoD95 is used as a proxy here; injection was run only for AHN3 → AHN6.
- **Area flagged after the LoD95 + patch filter is stable.** It is 2.0–3.1% for every pair, while the naive area ranges from 1.9% to 15.4%.
- **Inflation follows LoD95.** Across all 9 pairs in the project (these 4, tiles 1–3 and both Janowskie sheets), Spearman ρ between median LoD95 and inflation is 0.85 (p = 0.004).
  - Inflation was absent only in the two pairs with the lowest median LoD95 (×0.96 at 4.6 cm here, ×1.0 at 6.5 cm on tile 3). A median below 10 cm is not enough on its own: three pairs at 7.6–8.5 cm still show ×1.7–3.0. An earlier version said inflation disappears below 10 cm; that was wrong.
  - This relationship was found after the tile 3 prediction failed. It is post hoc, not pre-registered, and the 9 pairs are not independent: they share epochs and tiles.
