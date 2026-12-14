# Las Kabacki, Warsaw: two spring surveys, 2018 → 2025

This analysis prepares a field check (`docs/FIELD_kabacki.md`). It is not a change-detection site of the main study. The surveys were found with the GUGiK WMS index `SkorowidzeLIDAR2018` and `SkorowidzeLIDAR2025` and downloaded on 6.12.2026 from https://opendata.geoportal.gov.pl/NumDaneWys/DanePomiaroweLAZ/.

## Raw files

The files are not in the repository.

| Sheet | 2018-04-04, KRON86 (bytes, SHA-256) | 2025-04-27, EVRF2007 (bytes, SHA-256) |
|---|---|---|
| N-34-139-C-a-1-4-3-4 | `70707_846599`: 66 407 178, ff9aec147c964be79aaddebac8254d29d8e435e63f5fdc22a19322ecb35feee9 | `83230_1743722`: 158 798 172, 9534415a2b58ed144323fd8525978a854eadba06044a03e53a768064dc9b27e7 |
| N-34-139-C-a-3-2-2-3 | `70707_846690`: 60 334 194, e7e5abb4482520021a6f683194e005a9e8551fce3d48fbda109a24db8f9c7922 | `83230_1743813`: 276 690 328, b0b623d5df6997f496fd7459961cf4c8cc10bd04474188f8974789237e7ca097 |
| N-34-139-C-a-3-2-2-4 | `70707_846691`: 68 703 380, 58639129ac5665c332fef251e4cb040766640766fcadbaa04c4c7a5de8cf6009 | `83230_1743814`: 138 240 660, 70b5695491b207c4c19cf5e82feeed2356cdfc2a0ea1b36911d016267071233d |
| N-34-139-C-a-3-2-4-2 | `70707_846697`: 61 670 483, e02b5ddb3ad3e83f770b053f3b34cbf716759c5e5acf111090c237f1c50ad1e4 | `83230_1743820`: 154 986 901, 046c7ef420b7bef8e7e1f6728ab4bd8e4a64f24875cb2d92bdb2576dfb014c53 |
| N-34-139-C-a-4-1-3-3 | `70707_846742`: 59 777 794, d5a88c5238e7d213a4cc6bbc1e245753a4f9048362481a9bc22936c232ca7645 | `83230_1743865`: 298 266 850, 68a01c2f31de2dd5fec9422140510520a3cba9c03d2b836641e8bc9e2662099d |

The index metadata gives 12 points/m² for both surveys. The vertical error is 0.10 m for 2018 and 0.05 m for 2025.

The official KRON86 → EVRF2007 difference is 0.1772–0.1775 m at five points across the forest (GUGiK WMS `RozniceWysokosci_Kronsztad86_EVRF2007`, GetFeatureInfo). The analysis uses 0.1773 m.

## DTM and DoD per sheet

These use the same code and settings as the main analysis: 1 m grid, stable ground with slope < 5° and ≥ 2 ground points in both epochs, LoD95, and the 20 m² patch filter. Numbers come from `dod-<sheet>/alignment.json` and `dod-<sheet>/dod_summary.json`.

| Sheet | Cells with ground 2018 / 2025 | Offset (median, stable) | Left after datum | NMAD | Median LoD95 | LoD95 + patch filter |
|---|---|---|---|---|---|---|
| 1-4-3-4 | 93.7% / 77.0% | +24.7 cm | **+7.0 cm** | 4.8 cm | 9.9 cm | 1.42% |
| 3-2-2-3 | 93.8% / 72.4% | +27.3 cm | **+9.6 cm** | 4.0 cm | 8.4 cm | 0.11% |
| 3-2-2-4 | 93.8% / 64.2% | +25.7 cm | **+8.0 cm** | 4.9 cm | 10.1 cm | 0.10% |
| 3-2-4-2 | 94.0% / 74.8% | +25.2 cm | **+7.5 cm** | 4.5 cm | 9.0 cm | 0.06% |
| 4-1-3-3 | 92.3% / 88.4% | +24.4 cm | **+6.7 cm** | 3.4 cm | 7.1 cm | 1.23% |

## What this shows

- **The unexplained offset also appears in Warsaw.** After the official datum difference, +6.7 to +9.6 cm remain on all five sheets. This matches Janowskie (+6.6 and +9.5 cm).
  - Both surveys are from April, but this does not rule out the season. The 2025 survey was flown on 27 April, after leaf-out had progressed, and the 2018 survey on 4 April. Ground coverage fell on every sheet.
  - Sheets that lost more ground coverage tend to have a larger offset (Spearman ρ = 0.9). With five sheets this is only suggestive (p = 0.08, two-sided exact).
  - An earlier version of this page said the season cannot explain the offset. That claim is withdrawn.
  - In both regions the later survey is a 2025 EVRF2007 product compared with an older KRON86 product. The height reference of one of the products is therefore one candidate cause and leaf growth is another. These data do not separate them.
- **Ground coverage drops in 2025** (64–88% of 1 m cells against 92–94% in 2018). The 27 April survey came later in the leaf-out than the 4 April survey.
- **Almost no change is flagged** after LoD95 and the patch filter: 0.06–1.4% of the valid area. This fits a protected forest.

## Path segments for the field check

`osm_input.json` contains OpenStreetMap data © OpenStreetMap contributors, available under the ODbL. It was fetched on 6.12.2026 from the Overpass API for the box 52.095–52.14 N, 21.02–21.09 E, and has three parts:

- highways and ditches;
- the reserve relation 11008493 (Las Kabacki). It is tagged only `leisure=nature_reserve` in OSM, so `boundary=protected_area` was added in this file to mark it for the script. The Warsaw landscape-protection area was removed, so that `in_protected_area` means the reserve only.
- hiking and bicycle route relations with their member ways.

`scripts/eth_field_segments.py` split the ways (highway types track, path, footway, cycleway, bridleway, unclassified and service) into 50 m pieces. For each piece it measured a ground profile across the path in both surveys. Only 246 pieces fall inside the five downloaded sheets (`segments/summary.json`); no ditch does. `field_segments.csv` lists the 8 pieces chosen for `docs/FIELD_kabacki.md`. Only their profile plots are kept in the repository; the script recreates the rest.

The median ground difference along the chosen paths (`median_cell_diff_m`, 2025 − 2018 after the datum difference) is +2.3 to +8.3 cm. That is the same unexplained offset as in the sheet table, not change of the paths.
