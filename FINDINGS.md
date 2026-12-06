# What I found

**Question.** When two airborne LiDAR surveys of a forest disagree about the ground, how much of that disagreement is real terrain change? How much comes from the surveys themselves: season, vertical datum, point density, and the analyst's choices?

**Data.**

| Site | Surveys | Datum | Grid | Note |
|---|---|---|---|---|
| Veluwe, NL | AHN3, Jan 2018 → AHN6, Feb 2025 | same | 1 m | both winter, control site |
| Lasy Janowskie, PL | Nov 2013, leaf-off → Jun 2025, leaf-on | different (KRON86 → EVRF2007) | 2 m | |

Each site is one 1 km² tile of open government data.

Every number below links to the file it comes from. Pre-registered tests are marked as such.

---

## 1. A naive comparison sees 3–4 times more "change" than the data can support

I subtract the stable-ground offset first. A cell counts as changed only if its difference exceeds a per-cell 95% level of detection (LoD95). LoD95 is built from point counts and slope, and isolated patches under 20 m² are removed.

| | Veluwe | Janowskie |
|---|---|---|
| Area flagged by a naive 10 cm threshold (offset-corrected) | 6.62% | 16.25% |
| Area flagged with LoD95 and the patch filter | **2.22%** | **3.97%** |
| Inflation of the naive method | **×2.98** | **×4.09** |
| Median LoD95 | 8.45 cm | 13.88 cm |

Without the datum correction, the naive threshold flags **96.6%** of Janowskie as changed.

Source: `data/results/veluwe-1m/dod_summary.json`, `data/results/janowskie-2m/dod_summary.json`.

## 2. Season matters more than point density, and part of the offset is still unexplained

**Ground coverage.** The share of 1 m cells with at least one ground point:

| Site | Earlier survey | Later survey |
|---|---|---|
| Janowskie | 2013, leaf-off: **60.2%** | 2025, leaf-on: **53.3%** |
| Veluwe (both winter) | 90.0% | 92.0% |

The 2025 Janowskie survey has about 3× more points than 2013 but covers the ground worse, because it was flown with leaves on. Source: `data/results/README.md` (steps 1 and 1b).

**Offset between surveys at Janowskie: +25.7 cm** (NMAD 6.4 cm). It splits into two parts:

- **+16.22 cm** is the official GUGiK difference between the KRON86 and EVRF2007 datums at this location.
- **+9.5 cm** remains (95% block-bootstrap CI 8.9–10.1 cm) and is not explained.

My hypothesis was that leaf-on vegetation is mis-classified as ground. Low vegetation explains almost none of the remainder (Spearman ρ = 0.056). The remainder is also nearly constant across the tile (tilt ≤ 1.4 cm/km), so a geoid-model or processing difference is just as likely. **The cause is open.**

Veluwe shows −3.9 cm (NMAD 4.1 cm) between surveys in the same datum.

Source: `data/results/janowskie-2m/alignment.json`, `data/results/bias/bias_summary.json`.

## 3. The analyst's confidence level changes the answer more than anything else

I varied one decision at a time around the baseline (`data/results/multiverse/`):

| Decision | Effect on flagged area |
|---|---|
| LoD confidence, 68% vs 95% | Veluwe 17.61% vs 2.22%; Janowskie 18.14% vs 3.97% (≈15 pp) |
| Patch filter size | 3.6–7.0 pp |
| Cell size | 3.7–4.5 pp |
| Stable-ground rules | < 1 pp |

A reported "percent of forest floor disturbed" is therefore mostly a statement about the threshold unless the threshold is reported with it.

## 4. A pre-registered model that failed

**Model.** I predicted ground coverage from pulse density with a Poisson model, 1 − exp(−ρ·g·A). The rejection rule was written down before testing (`data/results/coverage/PREREGISTRATION.md`).

**v1 result: rejected.** Three of the four test combinations fail. For example, Veluwe P1 at 1 m has MAE 15.0 pp against 5.2 pp for the baseline. The likely cause is that g counted only first returns. Source: `data/results/coverage/RESULTS.md`.

**v2: corrected ground share.** The new definition of g is the share of pulses with *any* ground return. It was pre-registered as a new hypothesis, frozen by SHA-256, before running. **Result: pending.**

## 5. Detection limits measured with synthetic roads

I injected synthetic road depressions (5–40 cm deep, 3 or 6 m wide) into the real 2025 Veluwe survey and re-ran the whole pipeline. This tests whether each road is recovered, at full density and at a thinned density of ~3.5 ground pts/m². **Result: pending.** The first run failed inspection, and corrected results will replace this line.

---

## Limits

- The study covers two tiles of 1 km² each, so these are case studies, not a population estimate.
- The level of detection assumes 10 cm horizontal uncertainty. This value is not measured.
- Block-bootstrap intervals assume that 100 m blocks are independent.
- I did not find prior work with injection–recovery on a real ALS epoch pair, or with a multiverse analysis of DoD decisions. I searched the web and Crossref, but not Scopus or WoS, so precedents may exist (`docs/LITERATURE_check_2026-12-06.md`).

## Reproduce

See `README.md`. All tests run with `.venv/bin/python -m unittest discover -s tests`. The mutation check (`scripts/mutation_check.py`) verifies that the tests catch 14 deliberate bugs.
