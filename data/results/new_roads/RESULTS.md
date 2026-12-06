# New forest road candidates

All mapped features are unverified candidates; they are not confirmed roads.

## Recall by depth, width, density, and stratum

| Density | Stratum | Depth (m) | Width (m) | Recall | 95% block-bootstrap interval | Truths |
|---|---|---:|---:|---:|---:|---:|
| full | all | 0.05 | 3 | 0.000 | 0.000–0.000 | 43 |
| full | all | 0.05 | 6 | 0.049 | 0.000–0.122 | 41 |
| full | all | 0.1 | 3 | 0.429 | 0.293–0.585 | 42 |
| full | all | 0.1 | 6 | 0.463 | 0.309–0.628 | 41 |
| full | all | 0.2 | 3 | 0.698 | 0.558–0.837 | 43 |
| full | all | 0.2 | 6 | 0.698 | 0.581–0.825 | 43 |
| full | all | 0.4 | 3 | 0.902 | 0.805–0.976 | 41 |
| full | all | 0.4 | 6 | 0.857 | 0.738–0.952 | 42 |
| full | forest | 0.05 | 3 | 0.000 | 0.000–0.000 | 42 |
| full | forest | 0.05 | 6 | 0.056 | 0.000–0.139 | 36 |
| full | forest | 0.1 | 3 | 0.425 | 0.282–0.575 | 40 |
| full | forest | 0.1 | 6 | 0.487 | 0.333–0.659 | 39 |
| full | forest | 0.2 | 3 | 0.700 | 0.550–0.850 | 40 |
| full | forest | 0.2 | 6 | 0.698 | 0.581–0.818 | 43 |
| full | forest | 0.4 | 3 | 0.900 | 0.800–0.975 | 40 |
| full | forest | 0.4 | 6 | 0.872 | 0.763–0.974 | 39 |
| thinned | all | 0.05 | 3 | 0.000 | 0.000–0.000 | 43 |
| thinned | all | 0.05 | 6 | 0.049 | 0.000–0.122 | 41 |
| thinned | all | 0.1 | 3 | 0.238 | 0.116–0.381 | 42 |
| thinned | all | 0.1 | 6 | 0.317 | 0.186–0.463 | 41 |
| thinned | all | 0.2 | 3 | 0.488 | 0.349–0.651 | 43 |
| thinned | all | 0.2 | 6 | 0.465 | 0.319–0.628 | 43 |
| thinned | all | 0.4 | 3 | 0.610 | 0.452–0.756 | 41 |
| thinned | all | 0.4 | 6 | 0.690 | 0.548–0.818 | 42 |
| thinned | forest | 0.05 | 3 | 0.000 | 0.000–0.000 | 42 |
| thinned | forest | 0.05 | 6 | 0.056 | 0.000–0.139 | 36 |
| thinned | forest | 0.1 | 3 | 0.225 | 0.100–0.359 | 40 |
| thinned | forest | 0.1 | 6 | 0.333 | 0.190–0.500 | 39 |
| thinned | forest | 0.2 | 3 | 0.475 | 0.325–0.625 | 40 |
| thinned | forest | 0.2 | 6 | 0.465 | 0.318–0.619 | 43 |
| thinned | forest | 0.4 | 3 | 0.600 | 0.442–0.769 | 40 |
| thinned | forest | 0.4 | 6 | 0.692 | 0.553–0.825 | 39 |

## Candidate precision and false positives

| Density | Precision | False positives | False positives/km² |
|---|---:|---:|---:|
| full | 0.610 | 122 | 30.500 |
| thinned | 0.697 | 61 | 15.250 |

## Sensitivity

Recall for 20 cm depth, 3 m width, full density, forest stratum.

| Minimum length (m) | Minimum elongation | Recall | False positives/km² |
|---:|---:|---:|---:|
| 10 | 3 | 0.725 | 140.500 |
| 10 | 4 | 0.725 | 119.000 |
| 10 | 6 | 0.675 | 42.500 |
| 20 | 3 | 0.700 | 31.250 |
| 20 | 4 | 0.700 | 30.500 |
| 20 | 6 | 0.675 | 23.250 |
| 40 | 3 | 0.425 | 2.250 |
| 40 | 4 | 0.425 | 2.250 |
| 40 | 6 | 0.425 | 2.250 |

## Real tiles

| Tile | Candidates | Total length (m) | Candidates/km² | Length (m)/km² |
|---|---:|---:|---:|---:|
| veluwe-1m | 47 | 1528.9 | 47.00 | 1528.9 |
| veluwe2-1m | 62 | 2106.2 | 62.00 | 2106.2 |
| janowskie-2m | 16 | 438.8 | 11.42 | 313.2 |
| janowskie2-2m | 28 | 899.2 | 19.92 | 639.6 |

At depth 0.40 m and full density, 73 of 81 polygons detected by the patch-filtered DoD were recovered by a candidate; per-polygon failure reasons are in `new_roads_summary.json`.

Numbers in this report are generated from `new_roads_summary.json`; confidence intervals resample pooled layout:block groups.
