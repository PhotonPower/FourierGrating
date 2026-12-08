# Auftrag an den Server-Agenten: Tests zu M20 (RK-Gradienten, Ringschichten)

Stand: 2026-12-08, Branch `m20-rk-gradients` (Commit a021807, PR #53). Der lokale Rechner (8 GB) kann diese Tests nicht
laufen lassen. Regeln aus `AGENTS.md` gelten; die Spezifikation steht in `docs/implementation_plan/`.

## Ziel

1. Prüfen, ob die neuen RK-Gradienten für Strahlen in Ringschichten korrekt sind (`V21i.RkRingLayers`).
2. Die beiden Abnahmetests nachholen, die nur mit `FG_SERVER_TESTS=1` laufen (`V21d.ContactHoleAgainstCartesianPml`,
   `V22c.PillarsAgainstCartesianPml`).
3. Ergebnis ins Repository zurückschreiben (siehe „Ergebnis“). **Nicht mergen.**

## Vorbereitung

```bash
git fetch && git checkout m20-rk-gradients && git pull
cmake --preset cpu-release && cmake --build --preset cpu-release -j
```

## Stufe 1: der neue Test (Pflicht, blockiert den Merge von PR #53)

```bash
./build/cpu-release/tests/test_validation_v21 --gtest_filter='V21i.RkRingLayers'
```

Der Test enthält zwei Teile:

* `checkCylGradient` mit `solver=rk`: Gradient gegen Differenzenquotient der RK-Lösung für Dicken, Radien, `core/n/1`,
  `shell/eps`, `film/n`.
* RK gegen RCWA: Gradient von R und T (Ordnung 0) nach `/layers/1/radii_um/1`, `/materials/shell/eps`,
  `/layers/1/thickness_um`; Toleranz 2e-6 · max(1, |Gradient RCWA|).

Wenn er rot ist: Meldung und die ausgegebenen Zeilen `V21i rk vs rcwa …` festhalten und die Ursache in
`src/solvers/cyl_gradient.cpp` suchen (Rückwärtsregel der RK-Schritte). Eine Toleranz nicht lockern, bevor die
Ursache geklärt ist; ein Fehler im Plan folgt der Regel in `AGENTS.md` §1.3.

## Stufe 2: Regressionen der Gradienten (Pflicht)

Die Änderung berührt `cyl_gradient.cpp`, also alle Gradiententests der Zylinderlöser:

```bash
./build/cpu-release/tests/test_validation_v21 --gtest_filter='V21i.*'
./build/cpu-release/tests/test_validation_v22 --gtest_filter='V22g.*'
```

Anschließend die gesamte Suite:

```bash
ctest --preset cpu-release --output-on-failure
```

Erwartung: alles grün. Schon vor der Änderung rote Tests mit `git stash`/`main` gegenprüfen und getrennt melden.

## Stufe 3: Zielsystem-Abnahme (`FG_SERVER_TESTS=1`)

```bash
export FG_SERVER_TESTS=1
./build/cpu-release/tests/test_validation_v21 --gtest_filter='V21d.ContactHoleAgainstCartesianPml'
./build/cpu-release/tests/test_validation_v22 --gtest_filter='V22c.PillarsAgainstCartesianPml'
```

Dies sind Konvergenzstudien (kartesisch N = 14/18/22, Zelle 2,4 µm mit N = 26). Referenz lokal bei N = 12:
0,5640 gegen M20 0,5544, fallend. Zu klären: konvergiert der kartesische Wert mit N gegen den M20-Wert, und wie groß
ist die Restabweichung? Die ausgegebenen Zahlen vollständig übernehmen, nicht nur „grün/rot“. Bei `V22c` genauso
(Quadrat und Säule, `docs/roadmap.md` M21).

Laufzeiten und Speicherbedarf notieren (die Tests sind schwer).

## Optional

* `ctest --preset cuda-release`, falls die RTX 6000 Ada frei ist (nur Kontrolle, kein Merge-Kriterium).

## Ergebnis

Neue Datei `docs/server_auftraege/2026-12-08_m20_rk_gradienten_ergebnis.md` mit: Rechner, Commit-Hash, Befehle,
Pass/Fail je Test, Zahlenwerte aus Stufe 3, Laufzeiten, Auffälligkeiten. Dann:

* Stufe 1 und 2 grün: in `docs/roadmap.md` die Zeile „Umgesetzt (ohne Testlauf): Gradienten mit RK für Strahlen“ in
  „Erledigt“ umschreiben (Testnamen bleiben) und `CHANGELOG.md` anpassen („Test auf einem Server nachholen“ streichen).
* Stufe 3: bei Erfolg die Zeilen „Offen für die Abnahme“ in der Roadmap (M20 und M21) durch die Messwerte ersetzen;
  bei Abweichungen **nicht** abhaken, sondern die Zahlen berichten.
* Commit auf `m20-rk-gradients` pushen (Commit-Text auf Deutsch, Stil wie bisher). PR #53 nicht selbst mergen.

## Nicht Teil dieses Auftrags

RK-Gradienten für ebene Wellen (affine Quellenkette) – das ist der nächste Schritt nach dem Merge.
