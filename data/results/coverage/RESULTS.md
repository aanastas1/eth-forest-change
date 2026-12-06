# Model pokrycia gruntu (kierunek 2): wyniki, 6.12.2026

Wszystkie liczby pochodzą z `coverage_summary.json` (diagnostyka także z `diagnostics_veluwe.json` i `diagnostics_janowskie.json`).
Kryteria zapisano przed prognozami w `PREREGISTRATION.md` (SHA-256 f71409d3…caf3ff, ten sam hash jest w JSON).
Kod: `scripts/eth_coverage_model.py`, etapy `rasterize` (krok 0, krok 1, diagnostyka) i `test` (prognozy, bootstrap, werdykt).

## Krok 0: pola ReturnNumber i NumberOfReturns

Pola są wypełnione sensownie we wszystkich czterech plikach. Liczba pierwszych odbić prawie równa się liczbie ostatnich (każdy impuls ma jedno i drugie).

| plik | punkty | pierwsze odbicia | pierwsze / ostatnie | błędne pola (RN=0, NR=0 lub RN>NR) | maks. RN / NR |
|---|---|---|---|---|---|
| Veluwe AHN3 | 25 597 531 | 12 482 024 | 1,0027 | 0 | 5 / 5 |
| Veluwe AHN6 | 44 444 333 | 21 291 207 | 0,9961 | 1 | 8 / 7 |
| Janowskie 2013 | 18 631 241 | 11 664 416 | 1,0072 | 32 | 7 / 7 |
| Janowskie 2025 | 56 286 719 | 28 082 036 | 0,9766 | 0 | 7 / 7 |

## Diagnostyka przed testem

Indeks dyspersji impulsów na komórkę (wariancja/średnia, globalnie; w nawiasie lokalnie wokół średniej okna 10 m):

| epoka | 1 m | 2 m |
|---|---|---|
| Veluwe AHN3 | 3,75 (3,08) | 9,98 (7,47) |
| Veluwe AHN6 | 7,21 (5,27) | 20,04 (12,58) |
| Janowskie 2013 | 3,51 (2,31) | 10,05 (5,40) |
| Janowskie 2025 | 6,87 (4,50) | 19,62 (10,37) |

Wszystkie wartości są > 1,5, także lokalnie. Impulsy są silnie skupione (pasy skanowania, nakładki), więc zgodnie z regułą model opisuję **tylko jako przybliżenie średniej**, bez wniosków dla pojedynczych komórek.

Zmienność g wewnątrz okien 10 m (χ²/df względem dwumianu ze stałym g okna; ≈ 1 oznacza stałe g):

| epoka | 1 m: χ²/df, mediana SD g | 2 m: χ²/df, mediana SD g |
|---|---|---|
| Veluwe AHN3 | 3,83; 0,204 | 10,40; 0,165 |
| Veluwe AHN6 | 5,97; 0,179 | 16,18; 0,138 |
| Janowskie 2013 | 2,69; 0,170 | 6,01; 0,126 |
| Janowskie 2025 | 4,66; 0,070 | 10,52; 0,047 |

g nie jest stałe w oknach 10 m: założenie „stałe g w komórce” jest naruszone na każdej siatce.

## Test przewidywania

MAE pokrycia po blokach 100×100 m, w punktach procentowych, przedziały 95% z bootstrapu sparowanego (2000 powtórzeń). Mianownik: bloki z ≥ 50% komórek ważnych w obu epokach.

| prognoza | siatka | bloki (wykluczone) | obserwowane | model | baza | MAE model [95% CI] | MAE baza [95% CI] | różnica model − baza [95% CI] |
|---|---|---|---|---|---|---|---|---|
| P1 AHN3→AHN6 | 1 m | 100 (0) | 92,28% | 78,12% | 97,02% | **15,03** [13,22; 17,06] | 5,16 [4,07; 6,34] | +7,66 … +12,31 |
| P1 AHN3→AHN6 | 2 m | 100 (0) | 97,59% | 93,49% | 98,90% | **5,09** [3,85; 6,42] | 1,74 [1,28; 2,26] | +2,23 … +4,60 |
| P2 AHN6→AHN3 | 1 m | 100 (0) | 90,19% | 65,68% | 58,34% | **25,22** [22,82; 27,58] | 31,91 [28,80; 35,04] | −10,26 … −3,15 |
| P2 AHN6→AHN3 | 2 m | 100 (0) | 96,63% | 88,94% | 61,67% | **8,77** [7,19; 10,53] | 34,97 [31,62; 38,14] | −29,64 … −22,72 |
| P3 2013→2025 | 1 m | 131 (25) | 58,13% | 76,14% | 94,52% | 19,58 [17,07; 22,27] | 36,39 [34,34; 38,63] | −18,38 … −15,35 |
| P3 2013→2025 | 2 m | 133 (23) | 81,26% | 95,08% | 99,16% | 13,92 [12,28; 15,54] | 17,90 [16,37; 19,49] | −4,62 … −3,41 |
| P4 2025→2013 | 1 m | 131 (25) | 65,94% | 22,66% | 26,81% | 43,28 [40,72; 45,97] | 39,14 [36,63; 41,76] | +2,94 … +5,37 |
| P4 2025→2013 | 2 m | 133 (23) | 87,55% | 46,55% | 36,74% | 41,03 [37,97; 44,07] | 50,81 [48,55; 53,16] | −11,99 … −7,64 |

Wykluczone bloki w Janowskich to krawędź arkusza (siatka wyrównana do 100 m wychodzi poza zasięg nalotu).

## Werdykt według reguły zapisanej przed testem

**Model jest odrzucony.** Trzy z czterech kombinacji P1/P2 × siatka nie spełniają kryterium (wystarczy jedna):
- P1, 1 m: MAE 15,03 pp > 10 pp i nie mniejsze niż baza (5,16 pp);
- P1, 2 m: MAE 5,09 pp nie mniejsze niż baza (1,74 pp);
- P2, 1 m: MAE 25,22 pp > 10 pp.

Tylko P2 na siatce 2 m przechodzi (8,77 pp < 10 pp i mniej niż baza 34,97 pp). Rozstrzygnięcie nie zależy od szumu: w P1 przedziały różnicy model − baza leżą w całości powyżej zera, a w P2 1 m cały przedział MAE (22,82–27,58) leży powyżej 10 pp.

**P3/P4 (test transferu między epokami, poza regułą).** Przy przeniesieniu g z listopada 2013 na czerwiec 2025 model przeszacowuje pokrycie (76% wobec 58% na 1 m), a w drugą stronę mocno je zaniża (23% wobec 66%). Błąd P3/P4 na 1 m (19,6 i 43,3 pp) jest większy niż w P1/P2 (15,0 i 25,2 pp). To **łączny** koszt niezgodności epok (sezon, rozkład impulsów, korony, klasyfikacja, skaner), nie sam efekt pory roku. Ponieważ model nie przechodzi nawet testu w tym samym sezonie, tego kontrastu nie da się czysto przypisać transferowi.

## Analiza po teście (nie była zarejestrowana, tylko do interpretacji)

Główna przyczyna odrzucenia wydaje się strukturalna. g liczy tylko **pierwsze** odbicia, a obserwowane pokrycie liczy punkty gruntu z **dowolnego** odbicia. Na Veluwe na siatce 1 m tylko 53–54% komórek z impulsami ma pierwsze odbicie od gruntu, a 90–92% ma jakikolwiek punkt gruntu. Większość pokrycia pochodzi więc z dalszych odbić tego samego impulsu, których wzór 1 − exp(−ρ·g·A) nie uwzględnia. Nawet z g z **tej samej** epoki (czyli niedozwolone w teście dopasowanie w próbie) MAE na 1 m wynosi 16,7–21,7 pp na Veluwe. Liczby z jednorazowego przeliczenia w konsoli, nie ma ich w JSON. Wariant z ρ z okna 10 m (w JSON jako `mae_model_window_rho_pp`) nie zmienia obrazu: P1 12,48 / 4,60 pp, P2 22,30 / 7,51 pp.

Kandydat na następny, ponownie zarejestrowany model: g jako udział impulsów z co najmniej jednym odbiciem od gruntu (dowolny numer odbicia), a nie udział pierwszych odbić.

## Wykres

`observed_vs_predicted.png`: pokrycie obserwowane wobec przewidywanego dla każdego bloku 100 m, wiersze 1 m / 2 m, kolumny P1–P4. Kolor oznacza warstwę pokrycia koronami (udział pierwszych odbić > 2 m nad średnim gruntem okna 10 m, epoka docelowa), kształt oznacza gęstość impulsów względem mediany bloków, szare punkty to baza. MAE w warstwach są w JSON (`strata`).

## Ograniczenia

- Pokrycie koronami to przybliżenie: wysokość jest liczona względem średniego gruntu okna 10 m, bez modelu nachylenia. Pierwsze odbicia w oknach bez gruntu liczą się jako „nie korona”.
- W Janowskich klasa 12 (punkty z nakładek pasów) wchodzi do ρ jako impulsy, ale nie do gruntu (klasa 2). To podnosi ρ i obniża g, przy niezmienionym iloczynie ρ·g.
- Zasięg przedziałów bootstrapu zakłada niezależność bloków 100 m. Przy silnym skupieniu impulsów to założenie jest optymistyczne.
