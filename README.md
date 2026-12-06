# What really changed under the canopy?

Two airborne LiDAR surveys of the same forest never agree exactly. This project measures how much of that disagreement is real terrain change, and how much comes from season, vertical datum, point density and the analyst's own choices.

**Sites**

- **Veluwe, NL:** AHN3 2018 → AHN6 2025. Both surveys were flown in winter in the same datum, so this site is the control.
- **Lasy Janowskie, PL:** 2013 leaf-off → 2025 leaf-on, in two different datums.

Each site is one 1 km² tile of open government data.

**Main results:** see **[FINDINGS.md](FINDINGS.md)** (one page).

- A naive 10 cm threshold flags 3–4 times more change than a per-cell level of detection supports.
- At Janowskie, the summer survey has 3× more points but covers the ground worse than the winter one (53% vs 60% of 1 m cells).
- Of the +25.7 cm offset at Janowskie, the official datum shift explains 16.2 cm. The remaining 9.5 cm is still unexplained.
- The confidence level chosen for detection changes the result by about 15 percentage points. That is more than all the other decisions tested.
- A pre-registered Poisson coverage model was rejected. A revised model, v2, was pre-registered before it was tested.

## Method in one paragraph

1. Build a ground-mean DTM per cell from class-2 points only, with no interpolation.
2. Estimate the offset between epochs as the median difference on stable ground (slope < 5°, at least 2 ground points in both epochs).
3. Compute a DEM of difference (DoD) with a spatially variable LoD95, built from point counts and slope (following Wheaton et al. 2010 and Lane et al. 2003).
4. Remove patches smaller than 20 m².

**Three additional tests:**

- a one-at-a-time multiverse over the analyst's decisions;
- a Poisson model of ground coverage, with falsification rules written before testing;
- injection–recovery of synthetic road depressions into the real later epoch.

## Repository map

| Path | What |
|---|---|
| `FINDINGS.md` | the results, each number with its source file |
| `scripts/eth_change_dtm.py` | DTMs, stable ground, offset (steps 2–3) |
| `scripts/eth_change_dod.py` | DoD, LoD95, classes, patch filter (step 4) |
| `scripts/eth_multiverse.py` | multiverse over the analyst's decisions |
| `scripts/eth_coverage_model.py` | pre-registered coverage model (v1, v2) |
| `scripts/eth_bias_janowskie.py` | where the residual 9.5 cm comes from |
| `scripts/eth_figures.py` | summary figure and number-to-source table |
| `scripts/mutation_check.py` | checks that the tests catch deliberate bugs |
| `data/results/` | outputs: JSON, PNG, and per-step notes (in Polish) |
| `docs/` | research plan, review notes, literature check |

## Run

```bash
python3.12 -m venv .venv && .venv/bin/pip install rasterio numpy "laspy[lazrs]" matplotlib scipy
.venv/bin/python -m unittest discover -s tests
.venv/bin/python scripts/mutation_check.py
```

Scripts run as modules from the repository root, for example `.venv/bin/python -m scripts.eth_coverage_model --help`.

The raw LAZ files are not in the repository. Their download sources and SHA-256 hashes are listed in `data/results/README.md`.

## Data licences

- AHN (Netherlands): CC0 / CC BY 4.0, from basisdata.nl.
- Polish ALS: open data from GUGiK (geoportal.gov.pl).
