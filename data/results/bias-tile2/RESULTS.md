# Janowskie residual bias analysis

After subtracting the official 0.1624 m datum difference, Janowskie stable-cell residual median is 0.0663 m (NMAD 0.0618 m; block-bootstrap 95% CI 0.0603 to 0.0721 m).
The near-ground vegetation share correlation is Spearman rho=-0.116. The fitted spatial plane has X/Y tilt -10.46/37.14 mm/km.
Veluwe control residual median is -0.0146 m (NMAD 0.0337 m).

The residual rises modestly across near-ground vegetation-share quartiles (rho is reported above), and forest cells have a higher median than open cells. The association is weak and the Veluwe control also has a negative residual, so these results provide limited support for H1 and do not rule out acquisition or processing differences. Janowskie's small fitted spatial tilt makes a spatially varying H2 explanation less apparent, but cannot distinguish a constant geoid or datum offset. This is observational evidence and does not establish cause.

## LAS class inventory

- janowskie_early: class 2: 2546430, class 3: 1427844, class 4: 265198, class 5: 9006048, class 7: 30, class 12: 4714358
- janowskie_late: class 2: 4294314, class 3: 3510202, class 4: 901710, class 5: 30906189, class 6: 77, class 7: 1269, class 12: 15677138
- veluwe_early: class 1: 14015603, class 2: 7930579
- veluwe_late: class 1: 26871727, class 2: 15734220

Detailed per-bin medians, NMADs and block-bootstrap intervals are in `bias_summary.json`.
