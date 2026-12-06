# Mutation check

| ID | File | Result | Why |
|---|---|---|---|
| dod-sign | `scripts/eth_change_dod.py` | killed | Stable-terrain offset must be removed from the elevation difference. |
| lod-multiplier-ignored | `scripts/eth_change_dod.py` | killed | The caller-selected confidence multiplier must control the level of detection. |
| patch-boundary | `scripts/eth_change_dod.py` | killed | Patches exactly at the minimum mapped area must be retained. |
| nmad-constant | `scripts/eth_change_dtm.py` | killed | NMAD needs the normal-consistency scaling factor. |
| dtm-sum-instead-of-mean | `scripts/eth_change_dtm.py` | killed | A raster cell represents mean ground elevation, not the sum of its returns. |
| all-classes-as-ground | `scripts/eth_change_dtm.py` | killed | Only LAS ground-class points may contribute to the terrain model. |
| robust-plane-no-rejection | `scripts/eth_change_dtm.py` | killed | Robust plane fitting must reject residual outliers between fitting passes. |
| slope-ignored-in-lod | `scripts/eth_change_dod.py` | killed | Horizontal alignment uncertainty contributes more vertical uncertainty on slopes. |
| coverage-zero-denominator | `scripts/eth_coverage_model.py` | killed | Zero denominators must remain undefined rather than be divided into. |
| coverage-rate-halved | `scripts/eth_coverage_model.py` | killed | Poisson coverage probability must use the full expected ground-pulse rate. |
| valid-block-boundary | `scripts/eth_coverage_model.py` | killed | A block with exactly the configured minimum valid share must be included. |
| multiverse-lod-fixed | `scripts/eth_multiverse.py` | killed | Each multiverse run must apply the confidence level in its own specification. |
| multiverse-patch-area-fixed | `scripts/eth_multiverse.py` | killed | Each run must apply its specified minimum patch area. |
| multiverse-baseline-selection | `scripts/eth_multiverse.py` | killed | Sensitivity summaries must compare variants with the actual baseline run. |

Killed: 14; survived: 0.
