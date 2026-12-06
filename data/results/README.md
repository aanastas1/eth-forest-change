# Zmiany 2013→2025, Lasy Janowskie, arkusz M-34-57-B-b-1-4-2

Plan: `docs/PLAN_eth_change_janowskie_2026-12-06.md`.

## Krok 1: dane (6.12.2026)

| | 2013 | 2025 |
|---|---|---|
| plik | `data/raw/gugik-M-34-57-B-b-1-4-2-2013/5406_514269_M-34-57-B-b-1-4-2.laz` | `data/raw/gugik-M-34-57-B-b-1-4-2-2025/83501_1762551_M-34-57-B-b-1-4-2.laz` (dowiązanie do pliku MOSS) |
| rozmiar | 113 943 348 B | 488 835 532 B (wg starego planu) |
| SHA-256 | 97d7ac9bc9a3bca15a194b5cbc8ef52e94eacf3aec5652f5f549d42fcb2a77e0 | 6a212c0c…e9 (wg starego planu) |
| data nalotu | 08.11.2013, bez liści | 18.06.2025, z liśćmi |
| liczba punktów | 18 631 241 | 56 286 719 |
| zasięg XY | 741834–742992 × 313187–314396 | ten sam (różnica < 0,05 m) |
| CRS w pliku | brak (współrzędne jak PL-1992) | ETRF2000-PL / CS92, bez układu wysokości |
| Z | 198,6–243,7 m (KRON86) | 178,5–284,2 m (EVRF2007; zakres obejmuje korony) |

Gęstość na siatce 1 m (`density/`, `pdal_wrench density`):

| | 2013 | 2025 |
|---|---|---|
| wszystkie punkty, mediana na m² (komórki z punktami) | 13 | 38 |
| punkty gruntu (klasa 2), mediana na m² | 3 | 4 |
| komórki 1 m z ≥1 punktem gruntu | **60,2%** | **53,3%** |
| komórki bez żadnych danych (krawędź arkusza) | 8,8% | 8,5% |

**Pierwsza obserwacja:** nalot z 2025 roku ma prawie 3 razy więcej punktów, ale pokrywa grunt **słabiej** niż nalot z 2013 roku (53% wobec 60% komórek). Bezlistny listopad przebija liściasty czerwiec. Gęstość w nagłówku nie mówi więc nic o jakości modelu terenu pod koronami. Indeks GUGiK podawał 4 pkt/m² dla 2013, a faktycznie jest ok. 13.

**Konsekwencja dla kroku 2:** przy 3–4 punktach gruntu na m² i 40–47% pustych komórek 1 m model terenu (DTM) zrobię z krokiem **2 m**, a komórki bez punktów gruntu oznaczę jako niepewne.

## Krok 1b: drugi teren, Veluwe (NL), 6.12.2026

Pliki są w `data/raw/ahn-veluwe-177000_454000/`. Pobrane z basisdata.nl (licencje CC0 i CC BY 4.0, bez logowania).

| | AHN3 | AHN6 |
|---|---|---|
| plik | `AHN3_C_177000_454000.COPC.LAZ` (175 251 579 B) | `AHN6_2025_C_177000_454000.COPC.LAZ` (569 328 184 B) |
| SHA-256 | ac1a6e2b7f8ffab3fdd1bba3b4ee5791336830ac6153e2bffcaf342f6e086304 | a25d7a49cb60ec098cf911a447f4e3ebd47034bc9ecfb116a2b902cbdee59311 |
| data nalotu (czas GPS, wg sprawdzenia w researchu) | 21.01.2018, zima | 17.02.2025, zima |
| punkty | 25 597 531 | 44 444 333 |
| CRS | RD New + NAP (EPSG:7415) | ten sam |

Gęstość na siatce 1 m (`density-veluwe/`):

| | AHN3 | AHN6 |
|---|---|---|
| wszystkie punkty, mediana na m² | 23 | 39 |
| punkty gruntu, mediana na m² | 7 | 14 |
| komórki 1 m z ≥1 punktem gruntu | **90,0%** | **92,0%** |

**Porównanie terenów:** na Veluwe zimowe naloty pokrywają grunt w 90–92% komórek 1 m, a w Janowskich tylko w 53–60%. Wyższa liczba punktów na Veluwe pomogła tylko trochę: w AHN6 przybyło punktów gruntu (14 zamiast 7 na m²), ale pokrycie wzrosło zaledwie o 2 punkty procentowe. W Janowskich więcej punktów w 2025 roku nie pomogło wcale, bo nalot był latem, kiedy drzewa mają liście, a pokrycie gruntu spadło. Model terenu dla Veluwe można więc zrobić z krokiem 1 m, a dla Janowskich z krokiem 2 m.

## Kroki 2–3: modele terenu i wyrównanie wysokości (6.12.2026)

Skrypt: `scripts/eth_change_dtm.py` (środowisko `.venv`). Wyniki są w `veluwe-1m/` i `janowskie-2m/`, liczby w `alignment.json`.

**Metoda**
- **Model terenu:** średnia wysokość punktów klasy 2 (grunt) w komórce. Komórka bez punktów zostaje pusta (NaN), bez interpolacji TIN. Oba naloty leżą na jednej siatce, wyznaczonej przez część wspólną zasięgów.
- **Stabilny grunt:** nachylenie < 5° (z nowszego modelu) i ≥ 2 punkty gruntu w komórce w obu nalotach.
- **Przesunięcie:** mediana różnic (nowszy − starszy) na stabilnym gruncie. Do tego odporna płaszczyzna, która sprawdza nachylenie przesunięcia: 5 iteracji, z odrzucaniem reszt większych niż 3·NMAD.

**Wyniki**

| | Veluwe (AHN3→AHN6, 1 m) | Janowskie (2013→2025, 2 m) |
|---|---|---|
| komórki z gruntem w obu nalotach | 84,5% | 67,0% |
| komórki stabilnego gruntu | 612 906 | 134 069 |
| **przesunięcie (mediana)** | **−3,9 cm** | **+25,7 cm** |
| **rozrzut (NMAD) na stabilnym gruncie** | **4,1 cm** | **6,4 cm** |
| 5–95 percentyl | −13,1 … +2,8 cm | +12,5 … +36,5 cm |
| nachylenie płaszczyzny | 2,1 / 1,5 cm/km | 0,2 / 1,4 cm/km |

**Co z tego wynika**
- **Veluwe:** oba naloty zgadzają się co do kilku centymetrów. Przesunięcie −4 cm jest małe, ale niezerowe. Może wynikać z innej wersji przeliczenia RDNAPTRANS albo z kalibracji nalotu, **nie sprawdziłam tego**. Rozrzut 4 cm to dolna granica tego, jaką zmianę da się w ogóle wykryć.
- **Janowskie:** przesunięcie +26 cm. Część to różnica układów (KRON86 → EVRF2007). **Ile dokładnie wynosi ta różnica w tym miejscu, trzeba sprawdzić w oficjalnej transformacji GUGiK.** Nie zakładam liczby z pamięci. Reszta przesunięcia może wynikać z pory roku: w czerwcu część punktów „gruntu” leży na niskiej roślinności. Rozrzut 6,4 cm jest o ok. 55% większy niż na Veluwe.
- Nachylenie płaszczyzny na obu terenach jest pomijalne (najwyżej ok. 2 cm na kilometr). Wystarczy więc stała poprawka.
- **Na razie dla wniosków:** różnica w samym pomiarze (pora roku, układ, gęstość) już podnosi szum i zostawia nieznane przesunięcie. To daje odpowiedź na pytanie badawcze, zanim policzymy jakąkolwiek zmianę terenu.

**Następny krok (4):** mapa różnic po odjęciu przesunięcia, z progiem wykrywalności dla każdej komórki (NMAD stabilnego gruntu, liczba punktów, nachylenie).
