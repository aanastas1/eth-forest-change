# Coverage model v2 results

Preregistration SHA-256: `2aaeb8bd71bb3a901e709cda5f682f9b630ff8d5d96c63b079febfea1f320979`

Verdict: **REJECTED**

| Prediction | Grid | v1 MAE (pp) | v2 MAE (pp) | v2 MAE paired 95% CI (pp) | v1 baseline (pp) | v2 baseline (pp) |
|---|---:|---:|---:|---:|---:|---:|
| P1 | 1m | 15.034 | 5.151 | [4.103, 6.247] | 5.164 | 5.164 |
| P1 | 2m | 5.089 | 2.161 | [1.607, 2.794] | 1.743 | 1.743 |
| P2 | 1m | 25.216 | 6.276 | [5.021, 7.62] | 31.908 | 31.908 |
| P2 | 2m | 8.768 | 3.028 | [2.192, 3.964] | 34.965 | 34.965 |
| P3 | 1m | 19.576 | 35.079 | [33.119, 37.228] | 36.391 | 36.391 |
| P3 | 2m | 13.918 | 18.294 | [16.749, 19.921] | 17.901 | 17.901 |
| P4 | 1m | 43.281 | 16.619 | [14.341, 19.101] | 39.137 | 39.137 |
| P4 | 2m | 41.027 | 8.732 | [7.53, 9.993] | 50.812 | 50.812 |

## Falsification rule

reject if any of P1,P2 x 1 m,2 m has MAE > 10.0 pp or MAE >= baseline MAE

- P1 2m: MAE 2.161 pp >= baseline 1.743 pp

## P3/P4 transfer results

- P3 1m: MAE 35.079 pp (paired 95% CI [33.119, 37.228])
- P3 2m: MAE 18.294 pp (paired 95% CI [16.749, 19.921])
- P4 1m: MAE 16.619 pp (paired 95% CI [14.341, 19.101])
- P4 2m: MAE 8.732 pp (paired 95% CI [7.53, 9.993])

## Dispersion

Dispersion limit: 1.5; results above it are mean approximations only.

- P1 1m: max dispersion 7.210; mean approximation only: True
- P1 2m: max dispersion 20.045; mean approximation only: True
- P2 1m: max dispersion 7.210; mean approximation only: True
- P2 2m: max dispersion 20.045; mean approximation only: True
- P3 1m: max dispersion 6.873; mean approximation only: True
- P3 2m: max dispersion 19.620; mean approximation only: True
- P4 1m: max dispersion 6.873; mean approximation only: True
- P4 2m: max dispersion 19.620; mean approximation only: True
