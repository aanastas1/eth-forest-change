# Nowe drogi z różnicy dwóch nalotów: interpretacja

Liczby pochodzą z `new_roads_summary.json` i `RESULTS.md`.

- **Czułość detektora.** Detektor odzyskuje wstrzyknięte drogi prawie tak często jak sama mapa różnic. Las, droga 3 m: 42,5% przy 10 cm, 70% przy 20 cm i 90% przy 40 cm. Ograniczeniem jest więc wykrywalność obniżenia, a nie kształt drogi.
- **Precyzja.** Wynosi 0,61 i jest liczona tylko względem wstrzykniętych dróg. Za „fałszywe” uznawane są także prawdziwe obniżenia terenu na arkuszu, dlatego 30 fałszywych kandydatów na km² to górna granica błędu, a nie jego zmierzona wartość.
- **Długość minimalna.** Ten parametr steruje kompromisem. Przy 40 m zostaje ok. 2 kandydatów na km², ale czułość przy 20 cm spada do 42,5%.
- **Arkusze rzeczywiste.** Kandydaci na nich (47 i 62 na km² w Veluwe, 11 i 20 w Janowskich) są niezweryfikowani. Bez dokumentacji leśnej ani pomiaru w terenie nie wolno ich nazywać nowymi drogami.
- **Wcześniejszy błąd.** Pierwsza wersja dawała czułość ok. 0, bo przesunięcie okna rastra było liczone dwa razy, a wielokąty z różnych układów się mieszały. Po poprawce test regresyjny porównuje komórki wielokąta z maską z `eth_inject_recover`.
