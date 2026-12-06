# Kierunki badawcze poza porównaniem: projekt ETH (zmiany terenu pod lasem z LiDAR)

Stan 6.12.2026. Do zrobienia przed 13.12, list motywacyjny do 16.12 13:00. Zakres jest ograniczony do około 3 dni pracy po kroku 4.

## Co już jest

- **Dwa tereny.** Veluwe (NL): AHN3 ze stycznia 2018 i AHN6 z lutego 2025, oba zimą, ten sam układ NAP, siatka 1 m. Janowskie (PL): listopad 2013 i czerwiec 2025, różne układy wysokości, siatka 2 m.
- **Kroki 1–3.**
  - Pokrycie gruntu w komórkach 1 m: Veluwe 90% i 92%, Janowskie 60% i 53%.
  - Przesunięcie między nalotami: Veluwe −3,9 cm (NMAD 4,1 cm), Janowskie +25,7 cm (NMAD 6,4 cm).
  - Wyniki: `data/results/README.md`, kod: `scripts/eth_change_dtm.py`.
- **Krok 4 (Codex buduje):** mapa różnic terenu (DoD) z progiem wykrywalności LoD95, filtrem łat < 20 m² i „współczynnikiem zawyżenia” względem naiwnego progu 10 cm.

**Problem.** Metoda DoD z LoD to standard: Wheaton i in. 2010, M3C2 (Lague i in. 2013). Samo porównanie dwóch terenów nie wnosi niczego nowego. Potrzebny jest sposób uprawiania nauki, który da wynik nie do uzyskania prostym porównaniem.

## Proponowane sposoby uprawiania nauki

### 1. Test „wstrzyknij i odzyskaj” (injection–recovery), znany z astronomii

- **Pomysł.** Biorę prawdziwą parę nalotów AHN3→AHN6. W późniejszy nalot (AHN6) wstawiam sztuczną, znaną zmianę terenu w kształcie drogi leśnej: obniżenie o głębokości 5–40 cm, szerokości 2–6 m i długości 50 m. Robię to przez przesunięcie Z punktów klasy 2 w poligonie. Potem przepuszczam parę przez pełny pipeline (kroki 2–4: siatka, przesunięcie, LoD, filtr łat) i mierzę, jaki odsetek sztucznych zmian zostaje wykryty. Sygnał jest syntetyczny, ale szum między nalotami jest prawdziwy: inny lot, inna klasyfikacja, 7 lat różnicy.
- **Zakres wniosku (R1).** To test **czułości geometrycznej** przy prawdziwym szumie między nalotami. Nie modeluje tego, co dzieje się przy prawdziwej drodze: wycięcia roślinności (więcej punktów gruntu), utraty punktów, błędnej klasyfikacji ani cieni skanowania. Te efekty opisuję wprost jako **poza zakresem**. Jako kontrolę dodaję wariant „przesunięcie zerowe”, który mierzy odsetek fałszywych wykryć w tych samych poligonach.
- **Losowanie (R2).** Poligony losuję tak, żeby były rozłączne i oddalone o co najmniej 50 m. Warstwuję je według pokrycia koronami (w lesie / poza lasem, z mapy wysokości koron) i nachylenia. Niepewność liczę **bootstrapem blokowym** po blokach 100×100 m. Przedział Wilsona nie wchodzi w grę, bo próby nie są niezależne. Raportuję liczbę niezależnych bloków.
- **Dlaczego to nowe.** Daje prawdziwą wiedzę o tym, co jest zmianą, bez pracy w terenie. Wynikiem jest **krzywa wykrywalności**: prawdopodobieństwo wykrycia w zależności od głębokości, szerokości, pokrycia koronami i gęstości punktów gruntu.
- **Rozszerzenie: test wrażliwości na gęstość (R4).** Przerzedzam AHN6 do gęstości z Janowskich (3–4 pkt gruntu/m²) i powtarzam test. Robię to w dwóch wariantach: (a) losowo po punktach, (b) po całych impulsach i pasach skanowania, z użyciem GpsTime i PointSourceId, żeby zachować przestrzenne skupienie punktów. To **nie** oddziela przyczyn różnic między krajami. Inne parametry skanera, klasyfikacja, geometria lotu i teren pozostają niekontrolowane, co opisuję wprost.
- **Wynik.** Np. „droga 20 cm × 3 m pod lasem jest wykrywana w X% przy 14 pkt/m² i w Y% przy 3 pkt/m²”.

### 2. Model teoretyczny i jego test: prawo Beera–Lamberta dla prześwitu koron

- **Pomysł.** Prawdopodobieństwo, że impuls dotrze do gruntu, to P = exp(−k·LAI), czyli zależy od frakcji prześwitu (gap fraction). Z gęstości impulsów i P przewiduję oczekiwany odsetek komórek z co najmniej 1 punktem gruntu: 1 − exp(−ρ·P·A). Ten sam model przewiduje też, jak zmieni się minimalna wykrywalna zmiana.
- **Definicje (R3).**
  - ρ to gęstość **impulsów**, liczona jako punkty z ReturnNumber = 1. Najpierw sprawdzam, czy pola ReturnNumber i NumberOfReturns są w plikach wypełnione sensownie.
  - g to **empiryczny udział pierwszych odbić sklasyfikowanych jako grunt** wśród wszystkich pierwszych odbić, w oknie 10 m. Nie nazywam go „prawdopodobieństwem prześwitu”, bo zależy też od klasyfikacji i kąta skanu.
  - Przewidywanie: pokrycie komórki = 1 − exp(−ρ·g·A), gdzie A to pole komórki. Nie mnożę gęstości punktów gruntu przez g, żeby nie liczyć prześwitu dwa razy.
- **Test przewidywania (R6): schemat zapisany z góry.** Epoka docelowa nigdy nie służy do wyliczenia g. Przewidujemy tylko jej pokrycie, z jej własnego ρ i z g z innej epoki.

  | prognoza | epoka docelowa (ρ i obserwowane pokrycie) | źródło g | uwaga |
  |---|---|---|---|
  | P1 | AHN6 (Veluwe, II 2025) | AHN3 (Veluwe, I 2018) | ten sam sezon, główny test |
  | P2 | AHN3 (Veluwe) | AHN6 (Veluwe) | ten sam sezon, test odwrotny |
  | P3 | Janowskie 2025 (VI) | Janowskie 2013 (XI) | **test transferu między epokami:** g przenoszę między sezonami, więc oczekuję, że model się pomyli. Błąd to **łączny** efekt niezgodności epok: sezon, rozkład impulsów, korony, klasyfikacja i skaner. Nie przypisuję go samej porze roku |
  | P4 | Janowskie 2013 | Janowskie 2025 | jak P3, odwrotnie |

  Baza: pokrycie epoki źródłowej przeskalowane proporcjonalnie do stosunku gęstości impulsów.
- **Skala (R5).** Pokrycie dla obu terenów liczę na wspólnej siatce 1 m i 2 m. Przy każdej liczbie podaję oczko siatki i mianownik.
- **Dlaczego to nowe.** Zamienia anegdotę „lato jest gorsze” w przewidywanie liczbowe, które da się obalić. Kontrast P1/P2 (ten sam sezon) z P3/P4 (transfer między epokami) pokazuje, ile kosztuje niezgodność epok. Samego efektu pory roku ten projekt nie izoluje, potrzebne byłyby naloty z różnych sezonów przy tym samym skanerze.
- **Ryzyko i diagnostyka (R7).** Model Poissona zakłada jednostajne, niezależne impulsy i stałe g w komórce. Przed testem sprawdzam:
  - indeks dyspersji liczby impulsów na komórkę (wariancja/średnia) na każdej siatce. Wartość ≈ 1 oznacza Poissona, a > 1 skupienie;
  - zmienność g wewnątrz okien 10 m.

  Wyniki raportuję w warstwach (gęstość impulsów × pokrycie koronami) jako wykres pokrycia obserwowanego wobec przewidywanego.
- **Kryterium obalenia** (zapisane przed testem):
  - metryka: średni błąd bezwzględny (MAE) pokrycia liczony po blokach 100×100 m, osobno dla każdej prognozy i każdej siatki (1 m, 2 m). Ta sama metryka i te same bloki dla modelu i dla bazy;
  - model jest odrzucony, jeśli **którakolwiek** z czterech kombinacji P1 i P2 × siatka 1 m i 2 m ma MAE > 10 pp **albo** MAE nie mniejsze niż MAE bazy. Nie uśredniam kierunków ani siatek. Raportuję wszystkie cztery wyniki, a niepewność MAE liczę bootstrapem blokowym (R10). Szczegóły:
    - bootstrap jest **sparowany**: w każdym losowaniu (2000 powtórzeń) te same bloki służą modelowi i bazie, a raportuję też rozkład różnicy MAE model − baza;
    - blok wchodzi do analizy tylko wtedy, gdy ma ≥ 50% komórek z ważnymi danymi w obu epokach. Pozostałe bloki wykluczam i podaję ich liczbę;
    - MAE jest nieważone, każdy blok ma ten sam wkład;
  - jeśli indeks dyspersji > 1,5, model opisuję tylko jako przybliżenie średniej, bez wniosków dla pojedynczych komórek.

### 3. Analiza „multiverse” (meta-nauka)

- **Pomysł.** Liczę ten sam wynik, czyli procent powierzchni ze zmianą, dla wszystkich rozsądnych decyzji analityka:
  - oczko siatki: 1 / 2 / 5 m;
  - próg nachylenia stabilnego gruntu: 3 / 5 / 10°;
  - minimalna liczba punktów: 1 / 2 / 4;
  - poziom ufności LoD: 68 / 95%;
  - filtr łat: 0 / 20 / 50 m².
- **Wynik.** Rozkład wyników zamiast jednej liczby oraz informacja, która decyzja ma największy wpływ.
- **Dlaczego to nowe.** Pokazuje, jak bardzo „wykryta zmiana” zależy od decyzji badacza, a nie od lasu. W geomorfologii LiDAR rzadko się to raportuje (**do sprawdzenia w literaturze**).

### 4. Triangulacja z niezależnym źródłem (dowód naturalny)

- **Pomysł.** Wykryte łaty zmian porównuję z niezależnymi świadkami:
  - historią edycji OSM między 2018 a 2025 (nowe drogi i ścieżki);
  - wyrębami widocznymi w zdjęciach satelitarnych Sentinel-2 lub w ortofotomapach PDOK z różnych lat.
- **Wynik.** Precyzja „wykrytych zmian”, choćby przybliżona.
- **Ryzyko.** Czas, dostęp do historii OSM i ręczna ocena. Najmniej pewny kierunek do 13.12.

### 5. Eksploracja: katalog zmian i nieoczekiwane typy

- **Pomysł.** Przeglądam 20 największych łat zmian na Veluwe i nazywam typy, np. droga, rów, wyrwa po wywróconym drzewie, ślad maszyny, piasek wydmowy (Veluwe ma wydmy śródlądowe).
- **Dlaczego to wartościowe.** Obserwacja i klasyfikacja to klasyczna metoda nauk przyrodniczych. Odkryty typ zmiany może być ciekawszy niż sama liczba.
- **Uwaga.** Hipotezy typu „wiatrołomy po konkretnej burzy” traktuję jako **niesprawdzone**, dopóki nie znajdę źródła.

## Rekomendacja na 3 dni

- **Rdzeń: 1 + 2.** Eksperyment wstrzyknij–odzyskaj daje krzywą wykrywalności. Model Beera–Lamberta tłumaczy ją teorią i przewiduje wynik dla Janowskich.
- **Dodatek: 3 w małej skali.** 3–4 kluczowe decyzje zamiast pełnej siatki wariantów.
- **Kierunki 4 i 5** opisać w liście jako plan na lato w ETH.

## Kryteria akceptacji

- Krzywa wykrywalności dla co najmniej 3 głębokości × 2 szerokości × 2 gęstości (pełna AHN6 i przerzedzona do 3–4 pkt gruntu/m²) × 2 warstwy (las / poza lasem). Przynajmniej 30 rozłącznych poligonów na komórkę planu, niepewność z bootstrapu blokowego, liczba bloków raportowana. Do tego wariant zerowy (odsetek fałszywych wykryć).
- Model pokrycia (Poisson z empirycznym g) przewiduje pokrycie na epokach, na których nie był dopasowany. Hipotezę i próg obalenia zapisuję **przed** testem (np. błąd > 10 punktów procentowych obala model). Porównanie z bazą proporcjonalną. Przy każdej liczbie podaję oczko siatki.
- Multiverse: tabela 3–4 decyzji z rozrzutem procentu powierzchni ze zmianą.
- Każda liczba w liście motywacyjnym pochodzi z pliku wyników.

## Weryfikacja

- Testy jednostkowe na syntetycznych danych: znana wstawiona zmiana jest odzyskiwana. Przerzedzanie zachowuje proporcje klas. Model Poissona daje znaną wartość na sztucznych danych.
- Kontrola sanity: zerowe wstrzyknięcie daje odsetek wykryć bliski odsetkowi fałszywych alarmów z mapy DoD.
- Ręczna, wizualna kontrola kilku wstrzyknięć na rzeźbie terenu.

## Pytania do recenzenta

1. Czy test wstrzyknij–odzyskaj na poziomie chmury punktów jest metodologicznie poprawny? Wstawiam obniżenie przez przesunięcie Z punktów gruntu w poligonie. Czy trzeba też symulować zmianę klasyfikacji lub cienie skanowania?
2. Czy model pokrycia z ρ (impulsy) i g (empiryczny udział odbić gruntu) ma sens w 1 dzień, czy zbyt naiwny?
3. Który kierunek ma największą wartość dla recenzenta ETH z grupy 3D vision (CVG), a który jest stratą czasu?
4. Czego brakuje: inny sposób uprawiania nauki, który pasuje tu lepiej?

## Status recenzji

Pięć rund recenzji Codexa (limit). Uwagi R1–R9 przyjęłam i wprowadziłam. R6 częściowo odrzuciłam: w przykładzie g już pochodziło z innej epoki, więc tylko doprecyzowałam schemat. Ostatnią uwagę R10 (szczegóły bootstrapu) wprowadziłam po piątej rundzie i **nie przeszła już ponownej recenzji**. Plan nie ma formalnego werdyktu APPROVED. Użytkowniczka zaakceptowała go 6.12.2026 i zleciła budowę przez Codexa.
