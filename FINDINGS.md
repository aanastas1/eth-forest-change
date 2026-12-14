# What I found

**Question.** When two airborne LiDAR surveys of a forest disagree about the ground, how much of the disagreement is real terrain change, and how much comes from the surveys themselves (season, vertical datum, point density) and from the analyst's choices?

**Data.** Five tiles of open government data, each about 1 km². Sections 1 to 5 use the first four unless stated otherwise; the third Veluwe tile tests a prediction in section 1:

| Site | Tiles | Surveys | Datum | Grid |
|---|---|---|---|---|
| Veluwe, NL | 177000_454000 and the neighbour 178000_454000; later 176000_454000 | AHN3 (Jan 2018) → AHN6 (Feb 2025), both winter | same | 1 m |
| Lasy Janowskie, PL | sheet M-34-57-B-b-1-4-2 and the neighbour 1-4-4 | Nov 2013, leaf-off → Jun 2025, leaf-on | KRON86 → EVRF2007 | 2 m |

Every number below points to the file it comes from. `data/results/synthesis/FINDINGS_numbers.json` lists the value, source file and JSON key for every number in the figure.

![Synthesis figure](data/results/synthesis/synthesis.png)

---

## 1. A naive threshold inflates change when the surveys are noisy, and only then (figure A)

The method subtracts the stable-ground offset first. A cell counts as changed only if its difference exceeds a per-cell 95% level of detection (LoD95), built from point counts and slope. Isolated patches under 20 m² are removed.

| | Veluwe 1 | Veluwe 2 | Janowskie 1 | Janowskie 2 |
|---|---|---|---|---|
| Naive 10 cm threshold, offset-corrected | 6.62% | 6.99% | 16.25% | 15.12% |
| LoD95 + patch filter | 2.22% | 4.15% | 3.97% | 3.16% |
| **Inflation** | **×2.98** | **×1.68** | **×4.09** | **×4.78** |

**Replication.** The direction holds on these four tiles. The size depends on the tile, so it is a range, not a constant. Without the datum correction, the naive threshold flags 96.6% of Janowskie 1 as changed.

Sources: `data/results/{veluwe-1m,veluwe2-1m,janowskie-2m,janowskie2-2m}/dod_summary.json` and `data/results/replication/RESULTS.md`.

**A pre-registered prediction failed.** Before downloading a third Veluwe tile, I wrote down seven predictions with intervals and a scoring rule. Four of seven hit. The key prediction missed: inflation came out at ×1.00 against a predicted 1.4–3.5. The verdict is therefore **not confirmed** (`data/results/tile3/RESULTS.md`).

**Why: inflation follows survey precision.** I then processed four AHN generations of tile 1 (AHN2, 3, 4 and 6):

| Pair | NMAD, stable ground | Median LoD95 | Naive 10 cm | LoD95 + patch filter | Inflation |
|---|---|---|---|---|---|
| AHN2 → AHN3 | 6.2 cm | 12.8 cm | 14.97% | 2.58% | ×5.81 |
| AHN3 → AHN4 | 3.9 cm | 8.0 cm | 6.58% | 3.10% | ×2.13 |
| AHN4 → AHN6 | 2.2 cm | 4.6 cm | 1.94% | 2.01% | ×0.96 |

The area flagged after the LoD95 + patch filter stays at 2–3% for every pair, while the naive area moves with survey noise. Across all 9 pairs in the project, the median LoD95 and the inflation are rank-correlated (Spearman ρ = 0.85, p = 0.004). Inflation was absent only in the two pairs with the lowest median LoD95 (4.6 and 6.5 cm). A median below 10 cm is not enough on its own: three pairs at 7.6–8.5 cm still show ×1.7–3.0. The naive rule also has no patch filter, which can add to its area. This explanation came after the failed prediction, so it is post hoc. The 9 pairs share epochs and tiles, so they are not independent (`data/results/timeseries/RESULTS.md`).

## 2. Below 10 cm, roads under canopy are mostly invisible (figure B)

I injected 3 m and 6 m wide synthetic road depressions into the real 2025 Veluwe survey, then re-ran the whole pipeline: DTM, offset, LoD and patch filter. I used four independent layouts with at least 35 forest polygons per cell. Intervals are 95% block-bootstrap CIs.

Forest detection rate, 3 m wide road:

| Depth | Full density | Thinned to 4 ground pts/m² |
|---|---|---|
| 5 cm | 0% | 0% |
| 10 cm | 40% (26–55) | 27.5% (15–43) |
| 20 cm | 82.5% (70–93) | 60% (45–75) |
| 40 cm | 95% (87–100) | 80% (68–90) |

A 6 m wide road is detected slightly more often: 51% at 10 cm and 93% at 20 cm at full density. No false positives appeared at 0 cm. The open stratum had at most 5 polygons per cell, so it is flagged as underpowered.

Source: `data/results/inject/recovery_summary.json`.

**Point-based comparison (M3C2).** On the same 2 m core points, M3C2 (Lague et al. 2013) and the raster DoD agree closely on the size of change: Spearman ρ = 0.82 at Veluwe and 0.92 at Janowskie. M3C2 also gives a value in 14–27% of places where the raster has no data. It detects shallow injected roads more often, for example 80% against 40% for a 3 m road 10 cm deep. That comparison used one layout of about 10 roads per cell, so it is only an indication. M3C2 flags 4–7× more area on the real tiles, mostly because it has no patch filter (`data/results/m3c2/`).

**New roads from two surveys.** A detector keeps the elongated lowering patches of the DoD. It finds injected roads almost as often as the DoD itself does: 42.5% at 10 cm, 70% at 20 cm and 90% at 40 cm (3 m, forest). On the real tiles it marks 11–62 candidates per km². These are unverified until they are checked against forest records or in the field (`data/results/new_roads/`).

## 3. The analyst's confidence level matters more than any other choice (figure C)

I ran all 162 combinations of five defensible decisions per site:

- cell size;
- stable-slope limit;
- minimum ground points;
- LoD confidence;
- patch filter.

| | Veluwe | Janowskie |
|---|---|---|
| Area flagged, 5th–95th percentile of the 162 analyses | 1.5–29.7% | 2.2–27.8% |
| Baseline analysis | 2.22% (rank 17 of 162) | 3.97% (rank 35 of 162) |
| Mean result at LoD 68% | 24.0% | 20.2% |
| Mean result at LoD 95% | 4.6% | 5.0% |

Main effects alone explain R² = 0.94 (Veluwe) and 0.86 (Janowskie) of the variation in the result. Adding pairwise interactions raises it to 0.99 and 0.98. The strongest interaction on both sites is cell size × patch filter. The stable-ground rules move the result by less than 1 pp.

Sources: `data/results/multiverse_full/multiverse_full_summary.json` and `data/results/multiverse/` (one-at-a-time version).

## 4. An unexplained 6–10 cm remains after the official datum correction

At Janowskie, the offset between surveys is +25.7 cm on sheet 1 and +22.9 cm on sheet 2. The official GUGiK KRON86 → EVRF2007 difference explains 16.22–16.24 cm of it. What remains:

- **sheet 1:** +9.5 cm (95% CI 8.9–10.1);
- **sheet 2:** +6.6 cm (95% CI 6.0–7.2).

The sign replicates; the size does not.

My hypothesis was that leaf-on vegetation gets mis-classified as ground. It explains almost nothing: Spearman ρ between the remainder and low-vegetation share is +0.06 on sheet 1 and −0.12 on sheet 2. **The cause is open.** I tested whether point-cloud features predict the remainder cell by cell. I used two models, linear and k-nearest-neighbour, on 15 features per epoch and evaluated them on 200 m blocks held out by spatial cross-validation. Out-of-fold R² is 0.13–0.15 on Janowskie (MAE 5.1–5.2 cm against 5.7 cm for the median) and 0.14 on Veluwe. These features therefore explain only a small part of the cell-to-cell variation, and by design none of the mean offset. At Janowskie, the strongest predictor in both models is the mean scan angle of the 2013 survey, followed by the share of strip-overlap points (class 12). Vegetation classes rank lower. This points to **survey geometry (flight strips) of the 2013 acquisition** as the next hypothesis to test, not vegetation (`data/results/residual_ml/`).

For comparison, both Veluwe tiles (same datum) show −3.9 and −1.5 cm.

**The same offset appears in Warsaw.** Las Kabacki has five sheets with two GUGiK surveys, both flown in April (4.04.2018 in KRON86 and 27.04.2025 in EVRF2007). After the official difference of 17.73 cm, +6.7 to +9.6 cm remain on every sheet. This does not rule out the season: leaf-out had progressed further by 27 April, and ground coverage fell from 92–94% to 64–88% of cells. Sheets that lost more coverage tend to have a larger offset (Spearman ρ = 0.9, but only five sheets, p = 0.08). In both Polish regions the comparison is also a 2025 EVRF2007 product against an older KRON86 product. Height reference and leaf growth both remain open hypotheses, and these data do not separate them (`data/results/kabacki/RESULTS.md`). An earlier version of this page ruled out the season; that claim is withdrawn.

Sources: `data/results/bias/` and `data/results/bias-tile2/`.

## 5. A pre-registered model failed twice (figure D)

I predicted the ground coverage of 100 m blocks from pulse density with a Poisson model, 1 − exp(−ρ·g·A). The rejection rule was frozen before each test: MAE > 10 pp, or not better than a proportional baseline, in any of four combinations.

| Version | How g is defined | Result |
|---|---|---|
| v1 | share of first returns on ground | **rejected** in 3 of 4 combinations |
| v2 | share of pulses with any ground return (pre-registered after v1 failed) | **rejected**: on Veluwe at 2 m it beats the baseline nowhere (2.16 vs 1.74 pp) and only ties it at 1 m (5.15 vs 5.16 pp) |

v2 cuts the error 3–4× compared with v1 (P2 at 1 m: 25.2 → 6.3 pp). It still does not beat the simple baseline on P1. Pulse clustering is strong (dispersion index 3.5–20), which a Poisson model does not capture.

Sources: `data/results/coverage/RESULTS.md` and `data/results/coverage/RESULTS_v2.md`.

## What did not replicate

On Janowskie sheet 1, the leaf-on 2025 survey covers less ground than the 2013 survey (53.3% vs 60.2% of 1 m cells). On sheet 2 it covers more (61.6% vs 59.3%). An earlier draft of this page called this a season effect; that claim was withdrawn after replication.

---

## Limits

- **Sample size.** Five tiles of about 1 km² in two regions are case studies, not a population estimate.
- **Assumed uncertainty.** LoD assumes 10 cm of horizontal uncertainty; this is not measured.
- **Bootstrap.** Intervals assume that 100 m blocks are independent.
- **Novelty.** I found no prior work on injection–recovery with a real pair of ALS epochs, or on a multiverse over DoD decisions. I searched the web and Crossref, but not Scopus or WoS (`docs/LITERATURE_check_2026-12-06.md`).

## Reproduce

See `README.md`.

- All tests run with `.venv/bin/python -m unittest discover -s tests`.
- `scripts/mutation_check.py` checks that the tests catch 14 deliberate bugs.
