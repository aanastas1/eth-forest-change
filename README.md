# What really changed under the canopy?

Two airborne LiDAR surveys of the same forest never agree exactly. This project measures how much of that disagreement is real terrain change, and how much comes from season, vertical datum, point density and the analyst's own choices.

**Sites.** Two main sites with five tiles of about 1 km² in total, all open government data:

- **Veluwe, NL (three tiles):** AHN3 2018 → AHN6 2025. Both surveys were flown in winter in the same vertical datum, so this site is the control.
- **Lasy Janowskie, PL (two tiles):** 2013 leaf-off → 2025 leaf-on, in two different vertical datums.

**Main results.** One page with the figure: **[FINDINGS.md](FINDINGS.md)**.

- **Inflated change, with a condition.** A naive 10 cm threshold flags 1.7–4.8× more change than a per-cell level of detection supports on the first 4 tiles. A pre-registered prediction for a 5th tile failed (×1.0). An AHN2–AHN6 time series suggests why: inflation grows with survey noise (Spearman ρ = 0.85 over 9 pairs, found post hoc). It was absent only in the two pairs with the lowest median level of detection (4.6 and 6.5 cm).
- **Roads under canopy.** A synthetic road 3 m wide and 10 cm deep is found 40% of the time; at 20 cm deep, 82.5%. Thinning the cloud to 4 ground points/m² lowers this to 27.5% and 60%.
- **The analyst's choices.** Across 162 defensible analyses per site, the middle 90% of results spans 1.5–30% (Veluwe) and 2.2–28% (Janowskie) of the area flagged as change. The LoD confidence level is the dominant choice.
- **Unexplained offset.** At Janowskie, 6–10 cm of offset remains after the official datum correction. Its cause is open, and low vegetation does not explain it.
- **Failed model.** A Poisson model of ground coverage was rejected twice by rules written before each test.

## Method in one paragraph

1. Build a ground-mean DTM per cell from class-2 points only, with no interpolation.
2. Estimate the offset between epochs as the median difference on stable ground (slope < 5°, at least 2 ground points in both epochs).
3. Compute a DEM of difference (DoD) with a spatially variable LoD95, built from point counts and slope (following Wheaton et al. 2010 and Lane et al. 2003).
4. Remove patches smaller than 20 m².

**Additional tests:**

- a full multiverse of 162 combinations of the analyst's decisions;
- a Poisson model of ground coverage, with falsification rules written before testing;
- injection–recovery of synthetic road depressions into the real later epoch;
- replication of every result on a neighbouring tile at each site.
- a pre-registered prediction for a third Veluwe tile (failed) and an AHN2–AHN6 time series;
- a point-based M3C2 comparison and a detector of new roads from two surveys.

## Repository map

| Path | What |
|---|---|
| `FINDINGS.md` | the results, each number with its source file |
| `scripts/eth_change_dtm.py` | DTMs, stable ground, offset (steps 2–3) |
| `scripts/eth_change_dod.py` | DoD, LoD95, classes, patch filter (step 4) |
| `scripts/eth_multiverse.py` | multiverse over the analyst's decisions (one-at-a-time and full 162) |
| `scripts/eth_inject_recover.py` | injection–recovery of synthetic roads |
| `scripts/eth_residual_ml.py` | can point-cloud features predict the remaining offset? |
| `scripts/eth_coverage_model.py` | pre-registered coverage model (v1, v2) |
| `scripts/eth_bias_janowskie.py` | the offset left after the datum correction, and its link to vegetation |
| `scripts/eth_m3c2.py` | point-based M3C2 compared with the raster DoD |
| `scripts/eth_new_roads.py` | candidate new roads from elongated lowering patches |
| `scripts/eth_field_segments.py` | lidar profiles of path segments for the Las Kabacki field check |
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

## How this was made

I wrote the code with AI coding assistants: Claude (Anthropic) coordinated the work and Codex (OpenAI) implemented most scripts from written work orders. My part:

- the research question and the choice of sites;
- the decisions recorded in `docs/`;
- reviewing every result and the interpretation in `FINDINGS.md`.

Results went through several checks before entering FINDINGS:

- independent code inspection;
- unit tests on synthetic data;
- a mutation check that the tests catch deliberate bugs;
- regression checks against earlier outputs.

Several errors were found and fixed this way, for example a road-width mismatch in the first injection run and a refactor that silently changed the coverage model. The planning notes in `docs/` and the pre-registration files keep their original wording, including mentions of the assistants. The SHA-256 hashes show that the pre-registration files have not changed since they were committed. They do not prove when the files were written: the order of prediction and test rests on local commit dates, with no independent timestamp.

## Licence

The code and results in this repository are released under the MIT License (`LICENSE`). The input data keep their own licences (below).

## Data licences

- AHN (Netherlands): CC0 / CC BY 4.0, from basisdata.nl.
- Polish ALS: open data from GUGiK (geoportal.gov.pl).
- OpenStreetMap data in `data/results/kabacki/osm_input.json`: © OpenStreetMap contributors, ODbL.
