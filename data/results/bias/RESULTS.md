# Janowskie residual bias analysis

After subtracting the official 0.1622 m datum difference, Janowskie stable-cell residual median is 0.0951 m (NMAD 0.0640 m; block-bootstrap 95% CI 0.0892 to 0.1015 m).
The near-ground vegetation share correlation is Spearman rho=0.056. The fitted spatial plane has X/Y tilt 2.28/13.62 mm/km.
Veluwe control residual median is -0.0393 m (NMAD 0.0389 m).

The residual rises modestly across near-ground vegetation-share quartiles (rho is reported above), and forest cells have a higher median than open cells. The association is weak and the Veluwe control also has a negative residual, so these results provide limited support for H1 and do not rule out acquisition or processing differences. Janowskie's small fitted spatial tilt makes a spatially varying H2 explanation less apparent, but cannot distinguish a constant geoid or datum offset. This is observational evidence and does not establish cause.

## LAS class inventory

- janowskie_early: class 0: 50, class 2: 3000233, class 3: 1520480, class 4: 320540, class 5: 9023059, class 7: 32, class 12: 4766847
- janowskie_late: class 2: 3729602, class 3: 2405003, class 4: 901756, class 5: 33993797, class 7: 2886, class 12: 15253675
- veluwe_early: class 1: 18707115, class 2: 6890416
- veluwe_late: class 1: 30576596, class 2: 13864259, class 9: 3478

Detailed per-bin medians, NMADs and block-bootstrap intervals are in `bias_summary.json`.
