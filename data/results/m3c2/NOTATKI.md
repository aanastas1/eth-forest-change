# M3C2 a rastrowy DoD: interpretacja

Liczby pochodzą z `m3c2_summary.json`.

## Co się zgadza

- Na tych samych punktach rdzeniowych (co 2 m) M3C2 i DoD silnie się zgadzają co do wartości zmiany: Spearman ρ = 0,82 (Veluwe) i 0,92 (Janowskie).
- M3C2 daje wartość tam, gdzie raster nie ma danych: dodatkowo 14,0% punktów (Veluwe) i 27,5% (Janowskie).
- Mediana LoD95 z M3C2 wynosi 6,1 cm (Veluwe) i 9,4 cm (Janowskie).

## Gdzie się różnią

- M3C2 oznacza jako istotną zmianę 12,9% punktów (Veluwe) i 7,6% (Janowskie), a DoD po filtrze plam 1,9% i 2,2%.
- M3C2 nie ma filtra plam, a w jego LoD rejestracja (NMAD stabilnego terenu) jest dodawana liniowo. Różnica w obszarze to więc w dużej części inna reguła, a nie tylko inna geometria.
- Prawdy terenowej nie znamy, więc nie wiadomo, która metoda myli się częściej na danych rzeczywistych.

## Wstrzyknięte drogi (tylko Veluwe, eksploracyjnie)

- M3C2 wykrywa drogi płytsze niż raster. Las, droga 3 m, 10 cm: 80% w M3C2 wobec 40% w rastrze. Przy 6 m: 100% wobec 51%.
- Przy głębokości 0 cm nie było fałszywych alarmów (0 z 10 i 0 z 8).
- Zastrzeżenia:
  - jeden układ dróg (seed 0) i ok. 10 dróg na komórkę, a raster miał 4 układy i co najmniej 35 dróg;
  - przedziały ufności są bardzo szerokie;
  - wynik raster porównuje inne wielokąty.
- Wniosek: wskazówka, że M3C2 jest czulsze na płytkie drogi, ale nie wynik do listu bez powtórzenia na 4 układach.
- Dla Janowskich generator nie umieścił żadnej drogi (`polygons_total` = 0), więc tam nie ma porównania. Przyczyna nie została zbadana.
