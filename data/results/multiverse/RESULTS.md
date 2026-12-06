# Multiverse: jak decyzje analityka zmieniają procent powierzchni ze zmianą

Liczby pochodzą z `multiverse_summary.json` i `multiverse.csv` (`scripts/eth_multiverse.py`).
Schemat: każda decyzja zmieniana osobno wokół wariantu bazowego; pełnej siatki 162 wariantów nie liczono.
Wynik: procent ważnej powierzchni oznaczony jako zmiana (obniżenie + podniesienie) po filtrze łat.
Wpływ decyzji = zakres wyniku (max minus min, w punktach procentowych), gdy zmienia się tylko ta decyzja.

## veluwe

- Wariant bazowy: oczko 1 m, nachylenie < 5°, min. 2 pkt gruntu, LoD 95%, filtr łat 20 m²; wynik **2.22%**.
- 10 wariantów: min 1.22%, mediana 2.50%, max 17.61%.
- Przesunięcie (mediana komórek stabilnych): -0.0396 do -0.0387 m; NMAD: 0.0359 do 0.0422 m.

| ranga | decyzja | baza | wynik dla wartości (%) | zakres (pp) |
|---|---|---|---|---|
| 1 | lod_confidence_pct | 95 | 68: 17.61, 95: 2.22 | 15.39 |
| 2 | patch_area_m2 | 20 | 0: 8.26, 20: 2.22, 50: 1.22 | 7.04 |
| 3 | cell_m | 1 | 1: 2.22, 2: 3.83, 5: 5.89 | 3.67 |
| 4 | max_slope_deg | 5 | 3: 2.78, 5: 2.22, 10: 2.01 | 0.77 |
| 5 | min_ground_points | 2 | 1: 2.03, 2: 2.22, 4: 2.16 | 0.19 |

## janowskie

- Wariant bazowy: oczko 2 m, nachylenie < 5°, min. 2 pkt gruntu, LoD 95%, filtr łat 20 m²; wynik **3.97%**.
- 10 wariantów: min 2.78%, mediana 3.94%, max 18.14%.
- Przesunięcie (mediana komórek stabilnych): 0.2550 do 0.2592 m; NMAD: 0.0581 do 0.0655 m.

| ranga | decyzja | baza | wynik dla wartości (%) | zakres (pp) |
|---|---|---|---|---|
| 1 | lod_confidence_pct | 95 | 68: 18.14, 95: 3.97 | 14.17 |
| 2 | cell_m | 2 | 1: 2.78, 2: 3.97, 5: 7.30 | 4.53 |
| 3 | patch_area_m2 | 20 | 0: 6.77, 20: 3.97, 50: 3.17 | 3.61 |
| 4 | min_ground_points | 2 | 1: 3.87, 2: 3.97, 4: 3.62 | 0.35 |
| 5 | max_slope_deg | 5 | 3: 4.06, 5: 3.97, 10: 3.90 | 0.16 |
