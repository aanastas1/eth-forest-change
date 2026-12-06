# Prerejestracja: model pokrycia gruntu (kierunek 2)

Zapisano: 2026-12-06T17:11:05+01:00 (2026-12-06T16:11:05Z), **przed** wyliczeniem jakichkolwiek prognoz P1–P4.
Wykonano wcześniej tylko krok 0: sprawdzenie pól ReturnNumber i NumberOfReturns (bez rastrów, bez prognoz).
Źródło: `docs/PLAN_eth_research_directions_2026-12-06.md`, sekcja 2. Poniżej kryteria skopiowane z planu, potem doprecyzowania operacyjne.

## Kryteria skopiowane z planu

- ρ to gęstość **impulsów**, liczona jako punkty z ReturnNumber = 1.
- g to **empiryczny udział pierwszych odbić sklasyfikowanych jako grunt** wśród wszystkich pierwszych odbić, w oknie 10 m.
- Przewidywanie: pokrycie komórki = 1 − exp(−ρ·g·A), gdzie A to pole komórki.
- Epoka docelowa nigdy nie służy do wyliczenia g. Przewidujemy tylko jej pokrycie, z jej własnego ρ i z g z innej epoki.

  | prognoza | epoka docelowa | źródło g | uwaga |
  |---|---|---|---|
  | P1 | AHN6 (Veluwe, II 2025) | AHN3 (Veluwe, I 2018) | ten sam sezon, główny test |
  | P2 | AHN3 (Veluwe) | AHN6 (Veluwe) | ten sam sezon, test odwrotny |
  | P3 | Janowskie 2025 (VI) | Janowskie 2013 (XI) | test transferu między epokami (łączna niezgodność epok, nie sama pora roku) |
  | P4 | Janowskie 2013 | Janowskie 2025 | jak P3, odwrotnie |

- Baza: pokrycie epoki źródłowej przeskalowane proporcjonalnie do stosunku gęstości impulsów.
- Siatki: wspólna 1 m i 2 m dla obu terenów.
- Diagnostyka przed testem: indeks dyspersji liczby impulsów na komórkę (wariancja/średnia) na każdej siatce; zmienność g wewnątrz okien 10 m.
- **Kryterium obalenia:**
  - metryka: MAE pokrycia po blokach 100×100 m, osobno dla każdej prognozy i siatki; ta sama metryka i te same bloki dla modelu i bazy;
  - model jest **odrzucony**, jeśli **którakolwiek** z czterech kombinacji P1 i P2 × siatka 1 m i 2 m ma MAE > 10 pp **albo** MAE nie mniejsze niż MAE bazy. Bez uśredniania kierunków ani siatek;
  - bootstrap blokowy sparowany, 2000 powtórzeń, te same bloki dla modelu i bazy, raport rozkładu różnicy MAE model − baza;
  - blok wchodzi, gdy ma ≥ 50% komórek z ważnymi danymi w obu epokach; liczba wykluczonych bloków raportowana;
  - MAE nieważone, każdy blok ma ten sam wkład;
  - jeśli indeks dyspersji > 1,5, model opisuję tylko jako przybliżenie średniej, bez wniosków dla pojedynczych komórek.
- P3/P4 raportowane jako testy transferu między epokami; nie wchodzą do reguły obalenia.

## Doprecyzowania operacyjne (ustalone teraz, przed prognozami)

1. **Siatka.** Zasięg wspólny obu epok terenu (`common_grid` z `scripts/eth_change_dtm.py`) wyrównany do 100 m; z niego siatka 1 m, a 2 m, okna 10 m i bloki 100 m przez sumowanie komórek 1 m.
2. **Komórka ważna w epoce:** ≥ 1 impuls (ReturnNumber = 1). Komórka ważna w obu epokach: ważna w każdej z nich.
3. **Obserwowane pokrycie:** komórka ma ≥ 1 punkt klasy 2 (dowolny numer odbicia) w epoce docelowej. Pokrycie bloku = średnia po komórkach ważnych w obu epokach.
4. **ρ w prognozie głównej:** liczba impulsów w danej komórce epoki docelowej, czyli ρ·A = n_komórki. Wariant czułości (nie wchodzi do werdyktu): ρ = średnia gęstość impulsów epoki docelowej w oknie 10 m.
5. **g:** okno 10 m epoki źródłowej, g = (pierwsze odbicia klasy 2) / (wszystkie pierwsze odbicia).
6. **Prognoza bloku:** średnia z 1 − exp(−ρ·g·A) po komórkach ważnych w obu epokach.
7. **Baza:** w każdym oknie 10 m: min(1, C_źr · ρ_doc / ρ_źr), gdzie C_źr to obserwowane pokrycie epoki źródłowej w oknie (po komórkach ważnych w obu epokach), a ρ to średnia gęstość impulsów w oknie (te same komórki). Wartość okna przypisana jego komórkom, blok = średnia po komórkach ważnych w obu epokach. Obcięcie do 1, bo pokrycie jest ułamkiem.
8. **MAE** w punktach procentowych, nieważone po blokach. Bootstrap: 2000 losowań bloków ze zwracaniem, ziarno 20261206, przedziały percentylowe 95%. Werdykt na estymatach punktowych.
9. **Indeks dyspersji do reguły 1,5:** globalny wariancja/średnia liczby impulsów na komórkę, po komórkach leżących w oknach 10 m z ≥ 1 impulsem (zera wewnątrz zasięgu liczone), osobno dla każdej epoki i siatki. Dodatkowo (informacyjnie) lokalny indeks: wariancja wokół średniej okna 10 m / średnia.
10. **Zmienność g w oknach:** dla komórek siatki z ≥ 4 pierwszymi odbiciami: mediana odchylenia standardowego g komórek w oknie oraz zbiorczy wskaźnik χ²/df względem dwumianu ze stałym g okna (≈ 1 oznacza stałe g w oknie).
11. **Warstwy do wykresu:** gęstość impulsów bloku epoki docelowej (poniżej / powyżej mediany bloków terenu) × pokrycie koronami bloku epoki docelowej (udział pierwszych odbić > 2 m nad średnią wysokością gruntu okna 10 m: < 0,3 / 0,3–0,7 / > 0,7). Warstwy tylko do opisu, nie do werdyktu.
