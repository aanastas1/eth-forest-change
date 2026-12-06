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
