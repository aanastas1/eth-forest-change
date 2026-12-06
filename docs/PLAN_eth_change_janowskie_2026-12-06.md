# Plan: co naprawdę zmieniło się w lesie? Naloty GUGiK 2013 i 2025, Lasy Janowskie

Spisany 6.12.2026 na potrzeby aplikacji do ETH SSRF (termin 16.12.2026, 13:00 CET). Projekt musi być gotowy **do 13.12**.

## Pytanie badawcze

Kiedy różnica między dwoma nalotami LiDAR nad lasem jest prawdziwą zmianą terenu (nowa droga, wyrąb, rów), a kiedy tylko wynikiem różnicy w pomiarze (sezon z liśćmi i bez, gęstość punktów, układ wysokości)?

## Dlaczego ten projekt

- Pasuje do grupy CVG (Pollefeys) i tematu chmur punktów w zmieniającej się scenie (np. *Nothing Stands Still*).
- Wynika z MOSS. Plan „co się zmieniło” był w `PLAN_change_detection_janowskie.md`.
- **Nie zależy od detektora kolein.** Według `data/results/gugik-check/2026-11-02` detektor nie rysuje dróg widocznych gołym okiem. Porównujemy więc samą geometrię.

## Decyzje użytkowniczki (6.12.2026)

- Arkusz `M-34-57-B-b-1-4-2` zostaje **otwarty**. Nie jest już zamkniętym terenem testowym. Niezależny test MOSS przechodzi na Puszczę Zielonkę (`6.182.14.21.3`), której jeszcze nikt nie oznaczał.
- Zgoda na pobranie nalotu z 2013 roku (ok. 100 MB, opendata.geoportal.gov.pl).
- Norwegia (hoydedata.no): osobna sesja sprawdza ją jako teren zapasowy. Główny teren to Janowskie.

## Drugi teren: Veluwe (NL), decyzja z 6.12.2026

Użytkowniczka wybrała dwa tereny.

- **Veluwe** to przypadek „czysty”: AHN3 (21.01.2018) i AHN6 (17.02.2025). Oba naloty zimowe, oba w NAP (EPSG:7415). Kafel `177000_454000` między Ede a Otterlo, 88% lasu według TOP10NL.
- **Janowskie** to przypadek „trudny”: inna pora roku, inna gęstość, inny układ wysokości.

Pytanie rozszerzone: **o ile różnice w samym pomiarze zawyżają pozorną zmianę terenu?** Kroki 2–6 wykonuję na obu terenach tym samym kodem. Na Veluwe w kroku 3 też liczę przesunięcie na stabilnym gruncie (np. asfalt), bo nie wiadomo, czy AHN3 i AHN6 przeliczono tą samą wersją RDNAPTRANS. Norwegię odrzuciłam (`~/Desktop/ETH-SSRF-norwegia-zapas.md`).

## Cele / poza zakresem / porażka

- **Cel:** mapa różnic terenu 2013→2025 z progiem wykrywalności oraz kilka sprawdzonych przykładów zmian prawdziwych i pozornych. Wszystko w repozytorium z README i liczbami.
- **Poza zakresem:** nowy model, trening, twierdzenia o przejezdności, praca w terenie.
- **Porażka, nawet jeśli kod działa:** pokazanie zmian, które są artefaktem pomiaru, jako „nowych dróg”. Przy każdej liczbie musi stać jej niepewność.

## Dane

| nalot | data | liście | układ wysokości | gęstość | plik |
|---|---|---|---|---|---|
| 2025 | 18.06.2025 | tak | PL-EVRF2007-NH, EPSG:2180 | ~44 pkt/m² wg nagłówka | `data/raw/gugik-M-34-57-B-b-1-4-2-2025/` (dowiązanie do pliku MOSS w `moss-corridors/data/raw/gugik-M-34-57-B-b-1-4-2-2025/83501_1762551_M-34-57-B-b-1-4-2.laz`) |
| 2013 | 08.11.2013 | nie | PL-KRON86-NH | do sprawdzenia | https://opendata.geoportal.gov.pl/NumDaneWys/DanePomiaroweLAZ/5406/5406_514269_M-34-57-B-b-1-4-2.laz |

Narzędzia: `pdal_wrench` wbudowany w QGIS (jak w gugik-check), Python z numpy i rasterio. Biblioteki laspy nie ma w systemowym Pythonie.

## Kroki

1. **Dane.** Pobrać nalot 2013, zapisać SHA-256 i rozmiar. Z obu nagłówków odczytać CRS, układ wysokości, klasy i gęstość. Ustalić, czy klasa 2 (grunt) istnieje w obu nalotach. *(ta sesja)*
2. **Modele terenu (DTM).** TIN z klasy 2 na wspólnej siatce, z dokładnie tym samym zasięgiem dla obu nalotów. Krok 0,5 m albo 1 m, zależnie od gęstości 2013. Do tego mapy gęstości punktów gruntu (1 m). Komórki bez punktów oznaczyć, zamiast je interpolować.
3. **Wyrównanie w pionie.** KRON86 i EVRF2007 różnią się o stałą rzędu kilkunastu centymetrów. Przesunięcie wyznaczyć z mediany różnic na stabilnym, płaskim gruncie, a nie ze wzoru. Podać resztę (MAD/NMAD) i sprawdzić ewentualne nachylenie płaszczyzny.
4. **Mapa różnic z progiem.** DoD = DTM2025 − DTM2013 − przesunięcie. Próg wykrywalności liczony per komórka z NMAD na stabilnym gruncie, gęstości punktów gruntu w obu nalotach i nachylenia stoku. Klasy: obniżenie / podniesienie / bez zmiany / niepewne (za mało punktów).
5. **Prawdziwe czy pozorne.** Zmiany przeciąć z drogami OSM/BDOT. Wybrać 10–15 miejsc (największe zmiany oraz losowe) i ocenić je na rzeźbie terenu z obu nalotów, w kategoriach: prawdziwa / artefakt pomiaru / niejasne. Ocena jednej osoby, opisana wprost jako taka.
6. **Rysunki i README.** Rzeźba terenu 2013 i 2025, mapa DoD, histogram różnic na stabilnym gruncie, 3–4 wycinki z przykładami. README: pytanie, dane, metoda, liczby, ograniczenia.
7. **Zdanie do listu motywacyjnego** z prawdziwą liczbą.

Wyniki zapisywać w `data/results/`. Surowe pliki trzymać w `data/raw/` i nie dodawać do gita.

## Równolegle (osobne sesje)

- **Norwegia jako zapas:** znaleźć teren leśny z dwoma otwartymi nalotami (licencja, gęstość, lata, specyfikacja FKB, czy pobranie wymaga logowania). Tylko research, bez pobierania.
- **List motywacyjny i CV Europass:** szkic po angielsku z miejscami na liczby z kroku 7.

## Co zostawiam wykonawcy

Krok siatki, dokładna formuła progu i wybór stabilnego gruntu (np. nachylenie < 5° i brak zmian w maskach koron) należą do wykonawcy. Każdą taką decyzję zapisać w README.
