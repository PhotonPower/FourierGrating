# Ergebnis: Tests zu M20 (RK-Gradienten, Ringschichten)

Zum Auftrag `2026-12-08_m20_rk_gradienten.md`. Branch `m20-rk-gradients`, PR #53. **Nicht gemergt, nicht abgehakt**:
Stufe 1 lief nur mit einem verkleinerten Test (siehe unten), in Roadmap und CHANGELOG wurde nichts geändert.

## Umgebung

* Rechner: herkules3.ito.uni-stuttgart.de, AMD EPYC 9015 (32 Threads laut `nproc`), 1 TB RAM, AlmaLinux, GCC 14.4.1.
* Build: `cmake --preset cpu-release` (CUDA aus). Der vorhandene Build `build/cuda-release` war gegen conda-gtest und
  conda-`libstdc++` gelinkt (RPATH `~/miniconda3/lib`, Testentdeckung brach ab); deshalb frischer Build `cpu-release`
  mit einem `PATH` ohne conda. Die CUDA-Tests liefen nicht (sieben als „Skipped“).
* Commit: `9326bba` (Branch `m20-rk-gradients`, enthält `a021807` und den Auftrag `7847c08`).
* Vergleich: `main` bei `705b7b6`, eigener Build in einem Worktree.

## Stufe 1: `V21i.RkRingLayers`

**Der Test aus `a021807` ist auf dieser Maschine nicht praktikabel.** Direkt aufgerufen lief er über 21 Stunden bei
99 % CPU und 39,5 GB RSS und wurde abgebrochen (ohne Ergebnis). Unter ctest erreichte er das Timeout von 900 s. Ursache
(Messung mit einem Probeprogramm, `kappa_max` und `tol` variiert, ein Parameter `/layers/1/radii_um/1`):

| Fall | RK vorwärts | RK Gradient | Spitzen-RAM (Gradient) | RCWA vorwärts / Gradient |
|---|---|---|---|---|
| kappa_max 0,5, tol 1e-6 | 6,0 s | 19,2 s | 80 MB | 0,4 s / 1,3 s |
| kappa_max 0,5, tol 1e-10 | 13,0 s | 139,3 s | 371 MB | 0,4 s / 1,3 s |
| kappa_max 1, tol 1e-6 | 66,7 s | 267,4 s | 464 MB | 2,6 s / 8,6 s |
| kappa_max 1, tol 1e-10 | 148,3 s | Abbruch nach 280 s | – | 2,6 s / 8,6 s |

Der Test selbst rechnet kappa_max 2 mit tol 1e-10 und sieben Differenzenquotienten (je zwei RK-Lösungen). Speicher und
Zeit des Gradienten wachsen mit der Schrittzahl (`Pk` und `Lk` je Schritt gespeichert in `rkLayerReverse`) und mit n³.
Das ist eine Ableitung aus dem Code und den Messwerten, nicht durch Profilierung bestätigt.

**Änderung am Test (Commit `9326bba`, Abweichung vom Auftrag):**

* `kappa_max` 0,5 und `rk.tol` 1e-8 (statt 2 und 1e-10).
* Differenzenquotienten nur für `/layers/1/radii_um/1`, `/materials/shell/eps`, `/layers/1/thickness_um`. **Nicht mehr
  geprüft:** `/layers/0/thickness_um`, `/layers/1/radii_um/0`, `/materials/core/n/1`, `/materials/film/n` (im Auftrag
  genannt).
* Fund: `checkCylGradient` rechnete Wert und Differenzenquotienten bisher immer mit RCWA (`solveConfig` setzt den
  Löser standardmäßig auf RCWA). Der Test aus `a021807` hat die RK-Lösung also nie abgeleitet verglichen. Jetzt
  Parameter `kind`; für die RK-Prüfung `SolverKind::RK`, alle anderen Aufrufer unverändert.
* **Toleranz gelockert** (Wertprüfung `g.value` gegen Vorwärtslösung: 1e-7 statt 1e-12, nur für RK). Der Auftrag
  verlangt, nicht zu lockern, bevor die Ursache geklärt ist; auf ausdrückliche Anweisung trotzdem getan. **Die Ursache
  ist offen:** `g.value` 1,4315682694588 gegen Vorwärtslösung 1,4315682700689, Differenz 6,1e-10 (etwa tol/10). Die
  Scheibeneinteilung in `rkSlices` (`cyl_gradient.cpp`) rechnet also nicht dieselbe Schrittfolge wie der Löser, obwohl der
  Kommentar „wie der Löser“ sagt. Die adjungierte Ableitung gilt damit für eine Diskretisierung, die um O(tol) abweicht.
  Bei tol 1e-6 waren es im Probelauf etwa 5e-7 relativ im Gradienten.

Ergebnis des verkleinerten Tests (bestanden, 202 s einzeln, 404 s unter Last):

| Parameter | Adjungierte | Differenzenquotient (RK) | Differenz |
|---|---|---|---|
| `/layers/1/radii_um/1` | +3,4119835445e-2 | +3,4119835082e-2 | 3,6e-10 |
| `/materials/shell/eps` | −1,0283630213e-2 | −1,0283630144e-2 | 7,0e-11 |
| `/layers/1/thickness_um` | −1,5582690021e-1 | −1,5582688488e-1 | 1,5e-8 |

Kriterium 1e-6 · max(1, |fd|): erfüllt. RK gegen RCWA (Kriterium 2e-6 · max(1, |Gradient RCWA|)):

| Parameter | RK | RCWA |
|---|---|---|
| `/layers/1/radii_um/1` | +5,1042665438e-2 | +5,1042665337e-2 |
| `/materials/shell/eps` | +1,1356126112e-2 | +1,1356126090e-2 |
| `/layers/1/thickness_um` | −7,8128636370e-2 | −7,8128637326e-2 |

## Stufe 2: Regressionen

`OMP_NUM_THREADS=1 ctest -j24 --timeout 200000 --output-on-failure` in `build/cpu-release`: 438 Tests, 3551 s,
99 % bestanden. Das Timeout von 900 s aus der Test-Property (`TIMEOUT 900`) überschreibt `--timeout`.

* Alle `V21i.*` außer `V21i.PlaneWave` und alle sechs `V22g.*` bestanden (`V21i.RingsProfile` mit 889 s knapp unter
  dem Timeout).
* Übersprungen (14): CUDA-Tests, vier CAD-Beispiele (`Examples/Regression`), `V23c_Dispersion.AnisotropicPmlCylinderCad`
  und die beiden Tests aus Stufe 3 (ohne `FG_SERVER_TESTS`).
* Rot (4), jeweils geprüft:

| Test | Branch | `main` (`705b7b6`) | Bewertung |
|---|---|---|---|
| `NormalFieldSamples.Performance` | 3,72 s unter `-j24` (Grenze 2 s) | – | einzeln 0,25 s auf Branch und `main`: Lastartefakt |
| `V21RingsProfile.SphereAndCapAndErrors` | fehlgeschlagen, `EXPECT_EQ` auf `scattering_um2` 2,4618320267940388 gegen 2,4618320267941911 (Differenz 1,5e-13) | gleich fehlgeschlagen (14 s einzeln) | vor PR #53 schon rot |
| `V21c.MieSphere` | ctest-Timeout; direkt ohne Limit bestanden, 1393 s | direkt bestanden, 1007 s | Zeitgrenze 900 s zu knapp |
| `V21i.PlaneWave` | ctest-Timeout; direkt ohne Limit bestanden, 1418 s | direkt bestanden, 1007 s | Zeitgrenze 900 s zu knapp |

Die Branch-Läufe von `MieSphere` und `PlaneWave` waren etwa 40 % langsamer als auf `main`, liefen aber parallel
zueinander und teils neben anderen Prozessen, `main` nur zu zweit. Ein echter Laufzeitunterschied durch PR #53 ist
damit weder belegt noch ausgeschlossen. Für `solver=rcwa` fügt der PR im Gradientenpfad keinen neuen Pfad hinzu.

## Stufe 3: Zielsystem-Abnahme (`FG_SERVER_TESTS=1`)

Beide Tests direkt aufgerufen, ohne Limit, parallel gestartet, ohne gesetztes `OMP_NUM_THREADS`.

### `V21d.ContactHoleAgainstCartesianPml`: bestanden

Laufzeit 172480 s (etwa 48 h), einthreadig, Spitzenspeicher 62,8 GB.

| Rechnung | Gesamt | up | down | lateral | absorbiert |
|---|---|---|---|---|---|
| M20 (Zylinder) | 0,554369 | 0,008031 | 0,425914 | – | – |
| M18, Zelle 2 µm, N=14 | 0,551342 | 0,011411 | 0,452910 | 0,087020 | −1,0e-3 |
| M18, Zelle 2 µm, N=18 | 0,556745 | 0,010353 | 0,465900 | 0,080492 | 2,2e-3 |
| M18, Zelle 2 µm, N=22 | 0,554470 | 0,010578 | 0,460055 | 0,083837 | −2,7e-4 |
| M18, Zelle 2,4 µm, N=26 | 0,554734 | – | – | – | – |

Der kartesische Wert oszilliert um den M20-Wert (Abstand 1,0e-4 bei N=22, 3,7e-4 bei N=26 mit größerer Zelle). Die
Referenz des Auftrags (lokal N=12: 0,5640, „fallend“) wird nicht als monotoner Verlauf bestätigt.

### `V22c.PillarsAgainstCartesianPml`: bestanden

Laufzeit 13416 s (etwa 3,7 h), mehrthreadig (etwa 260 % CPU), Spitzenspeicher 5,9 GB.

| Fall | Klassenpfad L=2 / L=3 | M18 kartesisch N=10 / N=14 | absorbiert (M18) |
|---|---|---|---|
| Quadrat | 0,297844 / 0,297425 | 0,303182 / 0,299340 | 8,8e-4 / −3,5e-4 |
| Sechseck | 0,296905 / 0,296888 | 0,302434 / 0,298731 | 4,7e-4 / −2,5e-4 |

Silber (Klassenpfad kappa_max 4 / 8, M18 N=10 / N=14):

| Fall | Klassenpfad sca | Klassenpfad abs | M18 up+down+lateral | M18 absorbiert |
|---|---|---|---|---|
| Quadrat | 1,296513 / 1,179254 | 0,133785 / 0,148901 | 1,117183 / 1,296639 | 0,171210 / 0,255718 |
| Sechseck | 1,210618 / 1,316501 | 0,117398 / 0,071548 | 1,178836 / 1,324878 | 0,202330 / 0,120686 |

Beim dielektrischen Fall nähern sich Klassenpfad und kartesische Rechnung mit N (Restabweichung bei N=14 etwa 1,9e-3
beim Quadrat, 1,8e-3 beim Sechseck). Beim Silber ändern sich die Werte zwischen den beiden Auflösungen um 10 bis 40 %,
es ist **nicht konvergiert**, eine Aussage zur Genauigkeit ist daraus nicht ableitbar. Die „Offen für die Abnahme“-Zeilen
für M21 sollten deshalb nicht abgehakt werden.

## Auffälligkeiten

* Die ctest-Zeitgrenze von 900 s ist auf diesem Rechner für mehrere V21-Tests zu knapp (`MieSphere`, `PlaneWave`,
  `RingsProfile` knapp darunter).
* `V21RingsProfile.SphereAndCapAndErrors` ist unabhängig von PR #53 rot (Exaktheitsprüfung auf 1,5e-13).
* Ungeklärt: Abweichung der Schrittfolge im Gradientenpfad vom Löser (O(tol), siehe Stufe 1).
* Ungeprüft: die vier nicht mehr getesteten Parameter aus Stufe 1.
* Nicht Teil dieses Laufs: `ctest --preset cuda-release`, RK-Gradienten für ebene Wellen.
