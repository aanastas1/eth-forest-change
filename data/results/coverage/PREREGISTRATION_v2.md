# Pre-rejestracja v2: model pokrycia z udziałem impulsów z dowolnym odbiciem od gruntu

Zapisane 6.12.2026 przed jakimkolwiek obliczeniem v2. Autor: Claude (koordynator), na prośbę użytkowniczki.

## Skąd v2

Model v1 (`PREREGISTRATION.md`) został obalony w 3 z 4 kombinacji P1/P2 × siatka. Agent po fakcie zauważył przyczynę: g liczyło tylko pierwsze odbicia sklasyfikowane jako grunt, a pokrycie liczy punkty gruntu z dowolnego odbicia. Na Veluwe w siatce 1 m tylko 53–54% komórek z impulsami ma pierwsze odbicie od gruntu, a 90–92% ma jakikolwiek punkt gruntu. v2 to **nowa hipoteza po obaleniu v1**, a nie poprawianie v1. Obalenie v1 zostaje w wynikach.

## Hipoteza i definicje

- Impuls = unikalna para (GpsTime, PointSourceId).
- ρ = gęstość impulsów (liczba impulsów na komórkę, liczona jak w v1: własna epoka docelowa, wariant „na komórkę” jako główny).
- **g_any** = udział impulsów, które mają **co najmniej jedno** odbicie sklasyfikowane jako grunt (klasa 2), wśród wszystkich impulsów w oknie 10 m.
- Przewidywanie: pokrycie komórki = 1 − exp(−ρ·g_any·A), uśrednione do bloków 100×100 m.
- Baza, bloki, wykluczenia, bootstrap (sparowany, 2000 powtórzeń, ziarno 20261206) i metryka (MAE po blokach, nieważone): **bez zmian względem v1**.
- Schemat P1–P4 bez zmian: epoka docelowa nigdy nie służy do wyliczenia g_any.

## Kryterium obalenia (bez zmian względem v1)

Model v2 jest odrzucony, jeśli **którakolwiek** z czterech kombinacji P1/P2 × siatka 1 m / 2 m ma MAE > 10 pp **albo** MAE nie mniejsze niż MAE bazy. P3/P4 raportuję jako testy transferu między epokami, poza regułą. Jeśli indeks dyspersji > 1,5 (a w v1 był wszędzie), model opisuję tylko jako przybliżenie średniej.

## Przewidywanie autora przed testem

Spodziewam się, że v2 zbliży się do bazy, ale reguła „MAE < bazy” dla P1 może dalej nie przejść. Przy silnym skupieniu impulsów (dyspersja 3,5–20) Poisson zawyża pokrycie. To przewidywanie zapisuję, żeby nie dopasowywać interpretacji do wyniku.
