# Replication on neighbouring tiles

## Veluwe tile 2 (AHN 178000_454000, 1 km east of tile 1)

Raw files (not in the repository; downloaded 6.12.2026 from https://basisdata.nl/hwh-ahn/):

| file | bytes | SHA-256 |
|---|---|---|
| `AHN3_C_178000_454000.COPC.LAZ` | 146 552 007 | a52b4262e59728d0295598bdede7eae1eaaa956551f870bd3a8ea68a564d970d |
| `AHN6_2025_C_178000_454000.COPC.LAZ` | 537 681 467 | 28d1dd415e429648aef30f0de0dd2cb0cffb66d0b89c42154c28094a8ceaf36d |

Same code and settings as tile 1 (1 m grid, LoD95, 20 m² patch filter). Numbers from `data/results/veluwe2-1m/alignment.json` and `dod_summary.json`.

| | tile 1 (177000_454000) | tile 2 (178000_454000) |
|---|---|---|
| 1 m cells with ≥1 ground point, AHN3 / AHN6 | 90.0% / 92.0% | 93.5% / 94.7% |
| offset (median, stable ground) | −3.9 cm | −1.5 cm |
| NMAD on stable ground | 4.1 cm | 3.6 cm |
| median LoD95 | 8.45 cm | 7.60 cm |
| naive 10 cm, offset-corrected | 6.62% | 6.99% |
| LoD95 + patch filter | 2.22% | 4.15% |
| inflation (offset-corrected) | ×2.98 | **×1.68** |

**Verdict:** the direction replicates (the naive threshold still flags more change than LoD95 supports), but the size does not. Inflation is ×1.7 on tile 2 against ×3.0 on tile 1. The claim "3–4×" from tile 1 and Janowskie must be stated as a range across tiles, not as a constant. The offset between AHN3 and AHN6 is small on both tiles but not identical (−3.9 vs −1.5 cm).

## Janowskie sheet 2 (M-34-57-B-b-1-4-4, directly south of sheet 1)

Raw files (not in the repository; downloaded 6.12.2026 from https://opendata.geoportal.gov.pl/NumDaneWys/DanePomiaroweLAZ/). The sheet was found with the GUGiK WMS index `https://mapy.geoportal.gov.pl/wss/service/PZGIK/DanePomiaroweNMT/WMS/SkorowidzeUklad<KRON86|EVRF2007>`, layers SkorowidzeLIDAR2017iStarsze and SkorowidzeLIDAR2025. The 2013 flight date (2013-11-08) is the same as sheet 1. BDOT10k forest share is about 99%.

| file | bytes | SHA-256 |
|---|---|---|
| `5406/5406_514271_M-34-57-B-b-1-4-4.laz` | 113 040 905 | 38efc38f3eb9d27d0cb0bc574e47dde0e7fd9d1eeab725ce407e496f9812b57b |
| `83501/83501_1762553_M-34-57-B-b-1-4-4.laz` | 475 572 496 | c12afc258ddbd2dbc9af8a863b372301956a8ae82f2a25725cdd6ec360bcc359 |

The official KRON86 → EVRF2007 difference at three points in the sheet is 0.1624–0.1625 m (GUGiK WMS RozniceWysokosci_Kronsztad86_EVRF2007, GetFeatureInfo). The analysis subtracts 0.1624 m.

Numbers come from `data/results/janowskie2-2m/alignment.json`, `dod_summary.json` and `data/results/bias-tile2/bias_summary.json`. The 1 m coverage values come from a 1 m run of `eth_change_dtm` on the same files.

| | sheet 1 (1-4-2) | sheet 2 (1-4-4) |
|---|---|---|
| 1 m cells with ≥1 ground point, 2013 / 2025 | 60.2% / 53.3% | 59.3% / 61.6% |
| offset (median, stable ground, 2 m) | +25.7 cm | +22.9 cm |
| residual after official datum difference | +9.5 cm (CI 8.9–10.1) | **+6.6 cm (CI 6.0–7.2)** |
| NMAD on stable ground | 6.4 cm | 6.2 cm |
| Spearman ρ, residual vs near-ground vegetation share | +0.056 | **−0.116** |
| plane tilt X / Y | 0.2 / 1.4 cm/km | −1.0 / 3.7 cm/km |
| median LoD95 | 13.88 cm | 13.56 cm |
| naive 10 cm, offset-corrected | 16.25% | 15.12% |
| LoD95 + patch filter | 3.97% | 3.16% |
| inflation (offset-corrected) | ×4.09 | **×4.78** |

**Verdict:**
- **Inflation replicates.** It is ×4.1 on sheet 1 and ×4.8 on sheet 2.
- **The residual replicates in sign but not in size.** It is positive on both sheets, but +6.6 cm against +9.5 cm, and the intervals do not overlap. "About 9.5 cm" is therefore a property of sheet 1, not a constant. A residual of 6–10 cm left after the official datum difference is reproduced.
- **The vegetation explanation weakens further.** The correlation is weak and changes sign between the sheets.
- **"The leaf-on survey covers the ground worse" does NOT replicate.** On sheet 2, ground coverage in 2025 is slightly higher than in 2013 (61.6% vs 59.3%). The drop on sheet 1 is local and must not be stated as a general season effect.
