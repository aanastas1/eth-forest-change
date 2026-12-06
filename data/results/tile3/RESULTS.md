# Tile 3: scoring the pre-registered predictions

The prediction file `PREREGISTRATION_tile3.md` was committed (25cc20c) before any data of this tile were downloaded. Its SHA-256 is unchanged: dcc59b6721d6b77be857a4029aaf742fd2f61486aee8fa86362aee9940e494e6.

Raw files, downloaded 6.12.2026 from https://basisdata.nl/hwh-ahn/ after the commit:

| file | bytes | SHA-256 |
|---|---|---|
| `AHN3_C_176000_454000.COPC.LAZ` | 135 738 878 | e4b1b48d96a807a95d1a81709aebde3ad4ecb680ed612f5af86e763e0098743b |
| `AHN6_2025_C_176000_454000.COPC.LAZ` | 456 563 660 | cde246bcbd5d3730a8ffc94f595a71ea52aa0565374c2d5bbf351c01551f2f17 |

Same code and settings as tiles 1 and 2. Valid cells: 71.9% (above the 50% void rule). Values come from `data/results/veluwe3-1m/alignment.json`, `dod_summary.json` and `data/results/tile3/multiverse_full/multiverse_full_summary.json`.

| # | Quantity | Predicted | Observed | Result |
|---|---|---|---|---|
| P1 | inflation, offset-corrected | 1.4 – 3.5 | **0.996** | **miss, below** |
| P2 | area flagged after LoD95 + patch filter | 1.5 – 5.5 % | **7.80 %** | **miss, above** |
| P3 | median offset on stable ground | −0.060 – 0.000 m | −0.024 m | hit |
| P4 | NMAD on stable ground | 0.030 – 0.050 m | 0.032 m | hit |
| P5 | median LoD95 | 0.065 – 0.100 m | 0.0652 m | hit (at the lower edge) |
| P6 | multiverse p05 / p95 | 0.5 – 4 % / 18 – 40 % | **7.16 %** / 31.3 % | **miss, p05 above** |
| P7 | largest main effect | lod_confidence_pct | lod_confidence_pct | hit |

**Verdict: not confirmed.** Four of seven predictions hit, below the required five, and P1 missed.

What failed is the part of the picture that concerns change, not survey quality. The survey-quality predictions (P3–P5) and the dominance of the LoD choice (P7) held. On tile 3 the LoD95 + patch filter rule flags 7.80% of the valid area, slightly more than the naive 10 cm threshold after offset correction (7.76%). With a median LoD95 of 6.5 cm, below the 10 cm naive threshold, the naive threshold is no longer the looser rule, so inflation disappears. The inflation result is therefore conditional on LoD95 relative to the fixed threshold, not a general property of naive thresholds. The AHN time series on tile 1 (`data/results/timeseries/`) tests that explanation.

Whether the extra 7.8% is real terrain change (for example forestry or heath management) is not checked here.
