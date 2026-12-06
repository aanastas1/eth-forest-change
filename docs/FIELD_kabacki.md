# Karta terenowa: Las Kabacki, porównanie lidaru lotniczego z pomiarem w terenie

**Cel.** Sprawdzić, jak dokładnie lidar lotniczy (GUGiK, 27.04.2025, 12 pkt/m²) odtwarza szerokość i głębokość istniejących dróg i ścieżek pod okapem drzew.

**Czego ten pomiar NIE sprawdza.** Nie waliduje wykrywania *zmiany* między nalotami 2018 i 2025. Mierzymy stan dzisiejszy, a nie to, co się zmieniło. Wynik mówi, czy przekrój drogi z lidaru jest wiarygodny, czyli jaki jest błąd głębokości i szerokości pod okapem. To pośrednio pokazuje, jak płytką drogę da się w ogóle zobaczyć.

Źródła liczb:

- `data/results/kabacki/field_segments.csv` (wybrane odcinki);
- `data/results/kabacki/segments/segments.csv` (wszystkie 246 odcinków);
- profile poprzeczne: `data/results/kabacki/segments/profiles/<segment_id>.png`;
- opis danych: `data/results/kabacki/RESULTS.md`.

## Zasady w rezerwacie

Las Kabacki to rezerwat przyrody. Poruszamy się wyłącznie po szlakach i ścieżkach udostępnionych do ruchu.

- **K1–K6** leżą na znakowanych szlakach według OSM: Szlak Lasów Chojnowskich, Warszawa Dawidy – Ciszyca, Powsin – Warszawa Dawidy.
- **K7** to ścieżka w rezerwacie, której nie ma na żadnym szlaku. Mierz ją tylko wtedy, gdy na miejscu widać, że jest udostępniona (oznakowanie, tablica). W przeciwnym razie pomiń.
- **K8** to droga dojazdowa poza rezerwatem, na otwartym terenie. To kontrola bez okapu.
- Nie schodzimy z drogi i niczego nie wbijamy w grunt. Łatę stawiamy na powierzchni.

## Odcinki

Głębokość i szerokość pochodzą z lidaru 2025: przekrój uśredniony wzdłuż odcinka, z ziemią odniesienia na poboczu w odległości 3–8 m od osi.

- **Głębokość** to różnica między poboczem a najniższym punktem drogi. Ujemna oznacza, że droga jest wyżej niż pobocze (nasyp).
- **Szerokość** to szerokość na połowie głębokości.
- **Okap** to udział pierwszych odbić powyżej 2 m nad gruntem w pasie ±5 m.

| ID | Szlak / opis | Nawierzchnia (OSM) | Środek: Google Maps | Początek → koniec (lat, lon) | Głębokość 2025 | Szerokość 2025 | Głębokość 2018 | Okap | Pkt gruntu/m² 2025 / 2018 |
|---|---|---|---|---|---|---|---|---|---|
| K1 | Szlak Lasów Chojnowskich | ziemna | [52.111513, 21.060596](https://www.google.com/maps/search/?api=1&query=52.111513,21.060596) | 52.111418, 21.060441 → 52.111608, 21.060751 | 0.40 m | 6.5 m | 0.36 m | 0.99 | 4.6 / 13.6 |
| K2 | Szlak Lasów Chojnowskich | ziemna | [52.109753, 21.058323](https://www.google.com/maps/search/?api=1&query=52.109753,21.058323) | 52.109564, 21.058125 → 52.109942, 21.058522 | 0.28 m | 5.25 m | 0.27 m | 1.00 | 4.1 / 13.5 |
| K3 | Warszawa Dawidy – Ciszyca | utwardzona (grade2) | [52.114347, 21.057525](https://www.google.com/maps/search/?api=1&query=52.114347,21.057525) | 52.114360, 21.057889 → 52.114334, 21.057160 | 0.18 m | 3.75 m | 0.13 m | 0.97 | 4.7 / 8.6 |
| K4 | Powsin – Warszawa Dawidy | drobny żwir | [52.119661, 21.061188](https://www.google.com/maps/search/?api=1&query=52.119661,21.061188) | 52.119658, 21.060886 → 52.119664, 21.061490 | 0.10 m | 4.25 m | 0.11 m | 0.98 | 3.1 / 11.4 |
| K5 | Warszawa Dawidy – Ciszyca, mało punktów gruntu | ziemna | [52.114349, 21.054454](https://www.google.com/maps/search/?api=1&query=52.114349,21.054454) | 52.114325, 21.054817 → 52.114373, 21.054091 | 0.18 m | 4.25 m | 0.11 m | 0.98 | 0.8 / 2.8 |
| K6 | Warszawa Dawidy – Ciszyca, kontrola „brak zagłębienia” | utwardzona (grade2) | [52.114424, 21.059712](https://www.google.com/maps/search/?api=1&query=52.114424,21.059712) | 52.114437, 21.060076 → 52.114411, 21.059347 | −0.02 m | brak | 0.02 m | 0.98 | 4.2 / 10.4 |
| K7 | ścieżka bez szlaku, skraj lasu (tylko jeśli udostępniona) | ziemna | [52.108212, 21.068429](https://www.google.com/maps/search/?api=1&query=52.108212,21.068429) | 52.108054, 21.068688 → 52.108371, 21.068170 | 0.15 m | 4.75 m | 0.14 m | 0.81 | 9.8 / 14.6 |
| K8 | droga dojazdowa poza rezerwatem, teren otwarty | brak danych | [52.104515, 21.063184](https://www.google.com/maps/search/?api=1&query=52.104515,21.063184) | 52.104690, 21.063414 → 52.104341, 21.062955 | −0.03 m | brak | −0.02 m | 0.00 | 15.6 / 14.6 |

Dlaczego te odcinki:

- K1–K2 to głębokie wąwozy drogowe.
- K3–K5 to drogi średnie i płytkie. K5 ma bardzo mało punktów gruntu pod okapem, więc jest najtrudniejszy dla lidaru.
- K6 i K8 to kontrole bez zagłębienia: K6 pod okapem, K8 bez okapu.
- K7 to częściowy okap na skraju lasu.

**Braki w wyborze:**

- W zasięgu 5 pobranych arkuszy OSM nie ma rowów, a koleiny nie są zmapowane. Rowy i koleiny zanotuj, jeśli zobaczysz je przy odcinkach. Nie wolno jednak zbaczać ze szlaku.
- Okap ma wartość 0.97–1.00 na wszystkich drogach w lesie, bo nalot był po rozwinięciu liści. W terenie zapisz, czy nad drogą korony się zwierają.

## Protokół na każdym odcinku

1. Znajdź środek odcinka (link). Zapisz punkt GPS z telefonu i jego dokładność, którą podaje aplikacja.
2. Wykonaj **3 przekroje poprzeczne**: w środku oraz ok. 5 m przed i 5 m za środkiem, wzdłuż drogi.
3. Na każdym przekroju zmierz:
   - **szerokość** drogi od krawędzi do krawędzi, czyli w miejscu, gdzie zaczyna się pobocze lub ściółka (miarka);
   - **głębokość** względem pobocza: połóż łatę w poprzek drogi, opartą na obu poboczach, i zmierz odległość od dolnej krawędzi łaty do gruntu w **środku** oraz przy **obu brzegach** jezdni lub koleiny (miarka, w cm);
   - jeśli droga jest szersza niż łata, zapisz to i zmierz głębokość od łaty opartej na jednym poboczu i wypoziomowanej poziomicą w telefonie.
4. **Zdjęcia:**
   - jedno wzdłuż drogi z łatą w kadrze;
   - jedno w górę, pokazujące okap;
   - opcjonalnie jedno w poprzek.
5. **Opis:** nawierzchnia (ziemia, piasek, żwir, asfalt, liście), koleiny (tak/nie, głębokość), woda, okap nad drogą (zwarty, częściowy, otwarty).
6. **Opcjonalnie** zeskanuj 10 m drogi lidarem z iPhone'a (np. aplikacja 3D Scanner App) albo sprzętem MOSS. Zapisz nazwę pliku.

## Tabela do wypełnienia

| ID | Data, godz. | GPS (lat, lon, ±m) | Przekrój | Szerokość [m] | Głęb. środek [cm] | Głęb. brzeg L [cm] | Głęb. brzeg P [cm] | Nawierzchnia | Koleiny [cm] | Okap (zwarty / częściowy / otwarty) | Nr zdjęć | Skan (plik) | Uwagi |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| K1 | | | −5 m | | | | | | | | | | |
| K1 | | | 0 | | | | | | | | | | |
| K1 | | | +5 m | | | | | | | | | | |
| K2 | | | −5 m | | | | | | | | | | |
| K2 | | | 0 | | | | | | | | | | |
| K2 | | | +5 m | | | | | | | | | | |
| K3 | | | −5 m | | | | | | | | | | |
| K3 | | | 0 | | | | | | | | | | |
| K3 | | | +5 m | | | | | | | | | | |
| K4 | | | −5 m | | | | | | | | | | |
| K4 | | | 0 | | | | | | | | | | |
| K4 | | | +5 m | | | | | | | | | | |
| K5 | | | −5 m | | | | | | | | | | |
| K5 | | | 0 | | | | | | | | | | |
| K5 | | | +5 m | | | | | | | | | | |
| K6 | | | −5 m | | | | | | | | | | |
| K6 | | | 0 | | | | | | | | | | |
| K6 | | | +5 m | | | | | | | | | | |
| K7 | | | −5 m | | | | | | | | | | |
| K7 | | | 0 | | | | | | | | | | |
| K7 | | | +5 m | | | | | | | | | | |
| K8 | | | −5 m | | | | | | | | | | |
| K8 | | | 0 | | | | | | | | | | |
| K8 | | | +5 m | | | | | | | | | | |

## Sprzęt

- Miarka zwijana, 5 m lub więcej.
- Łata albo prosta deska lub listwa ok. 2 m.
- Telefon z GPS, aparatem i poziomicą (aplikacja „Miarka” w iPhonie ma poziomicę).
- Wydruk tej karty lub tabela w telefonie, długopis.
- Opcjonalnie iPhone z lidarem (Pro) albo sprzęt MOSS.

## Jak porównamy wyniki

- Dla każdego odcinka porównamy średnią z 3 przekrojów z głębokością i szerokością z lidaru 2025.
- Błąd lidaru zapiszemy w podziale na okap i gęstość punktów gruntu.
- **Uwaga:** lidar mierzy głębokość od poziomu pobocza w odległości 3–8 m od osi, a łata mierzy od krawędzi pobocza. Przy wąwozach (K1, K2) lidar może więc dać większą głębokość, bo pobocze dalej od drogi leży wyżej. Ta różnica wynika z definicji pomiaru, a nie z błędu lidaru. Opiszemy ją przy wynikach.
- Zmiana między 2018 a 2025 nie jest tu weryfikowana. Wartości z 2018 są w tabeli tylko dla kontekstu.
