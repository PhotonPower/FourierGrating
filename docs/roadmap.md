# Roadmap

Abnahme = alle genannten Tests grün (`ctest`), Details im Plan, Abschnitt „Meilensteine“.

- [x] **M0** Build-System, Abhängigkeiten, CI (CPU), Grundgerüst, Doku
  - Abnahme: `cmake --build` + `ctest` grün (CI grün; AlmaLinux 10 noch zu bestätigen)
- [x] **M1** Kernbausteine
  - [x] IndexMap, Fourierkoeffizienten, Toeplitz, Butcher + RK-Propagator, S-Matrix, isotrope Moden, `M`, Einfall
  - [x] Abtastung stetiger Funktionen (direkte DFT; FFT-Beschleunigung später, M11)
  - [x] Effizienzen aus Poynting-Fluss (Plan eq:eff), s/p-Zerlegung
  - [x] Q-Matrizen: Laurent, LiLamellar, FFF_iso
- [x] **M2** 1D isotrop: homogene Schichten, Lamellen (RCWA und RK), Gesamtlösung, JSON-Konfiguration, CSV-Ausgabe
  - Abnahme: V1, V2, V3 (TE/TM **und konisch**) – `tests/validation/test_v1_v3.cpp`
  - Hinweis: Es wird durchgehend das volle 4n_f-System verwendet (Plan, Abschnitt Spezialfälle)
- [x] **M3** 1D-Profile: Schnittpunkte, Normalenfeld, FFF-Varianten (iso/sym/rig); RK mit M(y); RCWA-Treppe mit FFF
  - Abnahme: V4, V5, V6, V13 grün; V14 (Gold-Dreieck) nur physikalische Grenzen – **offen**
  - Befund: Buchformel (IV.32) versagt bei schwach absorbierenden Metallen, siehe Plan „Varianten der isotropen FFF“
- [x] **M4** 1D konisch (4n_f-System)
  - [x] Lamellen und homogene Schichten konisch (mit M2 erledigt, V1–V3 konisch grün)
  - [x] Profilschichten konisch: RK = RCWA auf 1e-4, Energie auf 5e-4
  - [ ] s/p-Ausgabe gegen Buch Abb. IV.4 prüfen (optional)
- [x] **M5** 1D anisotrop: FFF_A, FFF_B, anisotrope Substrate/Schichten (4×4-Moden), Hauptachsen + Euler-Winkel
  - Abnahme: V7 (Kobalt), V8 (isotroper Tensor: Lamellen exakt, Profil 1e-3), einachsiges Substrat analytisch,
    biaxiale Schicht (Energie, Pfadgleichheit) – `tests/validation/test_v7_v8.cpp`
  - Offen: Literaturvergleich für Variante B
- [x] **M6** Nahfeld 1D (horizontale Linie, vertikale x–y-Karte), direkt/FFF-Rekonstruktion, Plot-Skript
  - Abnahme: V12 (1D) – `tests/validation/test_v12_nearfield.cpp`; Beispiel `examples/nearfield_lamellar_1d.json`
- [x] **M7** 2D isotrop: Polygon-Schichten, Normalenfeld (Algorithmus NF), RCWA; RK für Profile2D
  - Abnahme: V9 (exakt, 1e-12 / 1e-10), V10 qualitativ (Peak oberhalb des SPP-Pols, Polarisationsunabhängigkeit)
    – `tests/validation/test_v9_v10.cpp`, `tests/unit/test_normal_field2d.cpp`
  - Befund: Algorithmus NF als Tensorglättung (Plan v1.5); Profile2D zeilenweise exakt statt Marching Squares
  - V10 quantitativ (Buch 7,5 % bei 1,388 µm): Peak bis N = 8 unruhig, ab N = 9 bei 1,388 µm
    (N = 9: 4,2 %, N = 10: 6,2 %, N = 11: ≈ 9,2 %); Tensor- und Vektorvariante gleichwertig (N = 7, 8)
  - **Offen:** N = 11–15 auf dem Zielsystem (Konvergenz der Peakhöhe gegen ≈ 7,5 %?), Einfluss von σ
- [x] **M8** 2D anisotrop
  - Abnahme: V8 (2D) – `tests/validation/test_v8_2d.cpp`; Konvergenzstudie in `docs/validation.md`
  - `Polygon2D`: Laurent (exakt) und `FFF_B` (Rang-1-Feld aus Algorithmus NF, Faltung mit exakten
    Polygonkoeffizienten); `Profile2D`: `FFF_A` (Standard), `FFF_B`, Laurent
- [x] **M9** Nahfeld 2D (horizontal x–z, vertikal x–y)
  - Abnahme: V12 (2D) – `tests/validation/test_v12_2d.cpp`; Beispiel `examples/nearfield_pillars_2d.json`
  - FFF-konsistente Rekonstruktion in 2D: isotrope Polygone mit dem Tensorfeld (E = e_t + d_n/ε gilt für
    jedes P), Variante B/anisotrop mit dem Rang-1-Feld; Felder aus dem NF-Raster (bilinear)
  - Abnahme: V12 (2D)
- [x] **M10** CUDA-Backend (cuBLAS, cuSOLVER Xgetrf/Xgeev, cuFFT), Batching, Benchmarks
  - Abnahme: GPU = CPU auf 1e-10, Benchmark-Bericht in `docs/benchmarks.md`
  - Stand v0.9: `CudaBackend` (Host-API Zgemm, Xgetrf/Xgetrs, Xgeev), Dispatch der O(n³)-Stellen
    (`SolverOptions::backend`, Schwelle), paralleler Scan `solveScan` (OpenMP, ein Stream je Thread),
    `fgbench`; gegen CUDA 12.8 gebaut und gelinkt, ohne GPU laufen die CPU-Pfade (Tests
    `Backend.*`, GPU-Tests übersprungen)
  - Windows/MinGW + CUDA 13.4, RTX 3090: Build-Pfad `win-cuda` (experimentell), Backend-Tests laufen dort auf der GPU
  - Umgebungsvariablen `FG_BACKEND`, `FG_BACKEND_THRESHOLD` (ganze Testsuite auf der GPU)
  - Stand v0.18 (RTX 6000 Ada, CUDA 12.9): Backend-Tests und Scan GPU = CPU auf 1e-15, `fgbench`-Tabelle, Kreuzungspunkte
    und Scan-Skalierung in `docs/benchmarks.md`; Schwelle `backend_threshold` = 160; Xgeev-Race behoben; ganze Suite auf der
    GPU grün bis auf `Backend.DispatchSettings` (kollidiert mit den Umgebungsvariablen, ohne sie grün)
- [x] **M11** Parameter-Scans, Performance, Anwenderdoku
  - Scans: kartesisches Produkt λ × φ × ψ × δ (Zahl/Liste/Bereich), parallel (`solveScan`);
    Sweeps über beliebige Zahlenwerte per JSON-Pointer (`"sweep"`), CSV-Spalten `sweep_parameter`, `sweep_value`
    – `tests/unit/test_scan.cpp`, Beispiel `examples/sweep_lamellar_depth.json` (Smoke-Test)
  - `scripts/plot_efficiencies.py` (Spektren, Sweeps), Anwenderhandbuch `docs/user_guide.md` mit Laufzeittabelle
  - Performance: CPU-Referenzwerte in `docs/benchmarks.md`; GPU-Werte und Schwelle auf dem Zielsystem (M10)

### Optimierungen ohne Meilenstein (Plan v2.2, Optionen standardmäßig aus)

- [x] `"split_polarizations"`: 1D, γ = 0, nur isotrope Medien – `solve()` rechnet TE (Plan eq:TE) und TM (eq:TM)
  getrennt mit 2 n_f, Einbettung blockdiagonal, nicht angeregte Polarisation übersprungen; Nahfelder: volles System
  - Tests `PolarizationSplit.*` (Aufteilung = 4 n_f: RCWA 1e-10, RK 1e-8; konisch unverändert); Laufzeiten in
    `docs/benchmarks.md` (RCWA Faktor 1,9–5)
- [x] `"fft_sampling"`: FFT beliebiger Länge (Radix 2 / Bluestein) in `sampledCoefficients1D/2D`, `gridCoefficients2D`
  - Tests `Sampling.FFTEqualsDirectDFT`, `Sampling.FFTSwitchMatchesDFT`, `Sampling.SampledCoefficientsExactForTrigPolynomials`
- Standardoptionen: alle `examples/` bitgleich zu v0.10 geprüft (vor Anlage der Golden Files, Version 2)

## Version 2 (Plan v2.0, Abschnitte „Erweiterungen“ M12–M19)

Reihenfolge verbindlich (Abhängigkeiten im Plan, Abschnitt „Erweiterungen ab Version 2.0: Überblick“).
Vor dem ersten Eingriff: Golden Files aller `examples/` nach `tests/regression/golden/` (Stand v0.10), Test
`Regression.*` – mit Standardoptionen bleiben alle bisherigen Ergebnisse bitgleich.
Entscheidungen des Projektinhabers (5. 11. 2026, Plan „Querschnittsthemen“): iso = isolierte Strukturen (Steg, Graben,
Kontaktloch); Server AlmaLinux 10 + RTX 6000 Ada, Anwender Windows 11 + RTX 3090; CAD-Daten erzeugt ein Sprachmodell
mit Nurbforge; auf der RTX 3090 ist FP32 Standard.

- [x] Golden Files: `tests/regression/golden/` (alle Beispiele aus `tests/regression/examples.txt`, 17 Stellen),
  Test `Regression.*` (Label `regression`; Standard 1e-11 absolut auf den Effizienzen (Plan v2.4), `FG_REGRESSION_EXACT=1` bitgleich,
  `FG_REGRESSION_UPDATE=1` schreibt neu); erzeugt mit Standardoptionen auf dem Stand 5c037da (= v0.10, bitgleich geprüft)
- [x] **M12** Python-Anbindung (pybind11, scikit-build-core, Wheel manylinux_2_28, `fg.Simulation`)
  - [x] MSVC-Port: Presets `win-msvc`, `win-msvc-cuda` (`scripts\msvc.cmd`), Flags `/W4 /permissive- /utf-8`, ohne
    Warnungen; unit, validation, regression grün; `win-msvc-cuda` auf der RTX 3090: `Backend.*` (GPU = CPU) grün
  - [x] `fg::Simulation` (C++): Schichtmodelle über Rechnungen behalten, `setParameter` mit Teil-Neuaufbau
    (bitgleich zum Neuaufbau, `tests/unit/test_simulation.cpp`)
  - [x] Paket `fouriergrating` (`python/`, `pyproject.toml`, scikit-build-core): `solve`, `solve_scan`, `near_field`,
    `Simulation`, `set_backend`, `cuda_available`, `core_variant`; GIL frei; `FourierGratingError`; `py.typed`, `_core.pyi`
  - [x] Distribution `fouriergrating-cuda12` (`python/cuda12/`), Kernwahl beim Import; lokal (MSVC, CUDA 13.4,
    RTX 3090): `core_variant() == "cuda12"`, GPU = CPU auf 3e-15 (V10), pytest grün
  - [x] pytest `tests/python` (27 Tests, CPU- und CUDA-Kern grün): Beispiele = Golden Files (1e-11), Nahfeld =
    `fgsolve` (1e-12), `set_parameter` bitgleich, zwei Threads = sequentiell, GIL-Freigabe; `docs/python.md`,
    `examples/python/scan_lamellar.py`
  - [x] CI grün: `build-test`, `regression` (Linux-GCC 13 gegen Golden Files), `windows-msvc` (`/WX`), `python`;
    `wheels.yml`: manylinux_2_28 und Windows (CPython 3.10–3.13, Tests in frischer venv), `fouriergrating-cuda12`
    (CUDA 12.6.3)
  - [x] Anwenderrechner (Windows 11, RTX 3090): CI-Wheels in frischer venv mit `nvidia-*-cu12` (ohne `CUDA_PATH`):
    `core_variant() == "cuda12"`, V10 GPU = CPU auf 9e-15, pytest 27/27 – Protokoll in `docs/benchmarks.md`
  - Nicht geprüft: Installation des Linux-Wheels auf AlmaLinux 8–10 (nur im manylinux-Container getestet)
  - MSVC-Port (Wheels unter Windows nur mit MSVC; OpenMP `/openmp:llvm`), Windows-Wheels `fouriergrating` (CPU) und
    `fouriergrating-cuda12` (CUDA-Kern, nvidia-*-cu12 als Abhängigkeiten); Server: Build aus den Quellen
  - Abnahme: Python = `fgsolve` auf 1e-12 für alle Beispiele; GIL-Test; `set_parameter` = Neuaufbau; Wheels (Linux,
    Windows) aus CI installierbar; MSVC-CI grün; auf dem Windows-Rechner `fg.cuda_available()` und GPU = CPU;
    `docs/python.md`
- [x] **M13** Gekrümmte Querschnitte: Konturkoeffizienten (Plan eq:contour), `Contour2D`, Algorithmus NF mit
  Randstichproben und 3D-Normalen, `LayerModel` mit y-abhängigem Normalenfeld, `SectionedLayer` + `SectionProvider`
  - Abnahme: Unit-Tests (Polygon 1e-14, Kreis/Bessel 1e-13, NF bitgleich), V15 (Kreissäulen), V16a (Kegelstumpf
    gegen Profile2D 1e-6), Golden Files bitgleich
  - Erledigt: `geometry::BezierSegment/Contour2D/Region` (Kreis, Ellipse exakt, NURBS nach A5.6),
    `fourier::regionCoefficients` (adaptive Gauß-Quadratur, Matrixprodukte) – `tests/unit/test_contour.cpp`;
    Algorithmus NF aus Randstichproben (BVH statt Bucket-Gitter, 3D-Normalen, 3×3-Projektor; auf Polygonen bitgleich,
    512²/10⁴ in 0,47 s GCC / 0,68 s MSVC) – `test_normal_field_samples.cpp`; Schichttyp `contour2d` (JSON,
    `CrossSectionModel` gemeinsam mit `polygon2d`), Beispiel `examples/v15_circular_pillars.json` (Golden File);
    `LayerModel::normalAt/projectorAt/NN` mit y; `SectionedLayer` + `SectionProvider` (`fg/geometry/section.hpp`,
    Cache je Höhe)
  - V15: O(L⁻²) (Verhältnis 4,00), zweistufige Richardson ≤ 1,2e-10; RK = RCWA 1e-8 – `test_v15_contour.cpp`
  - V16a (Laurent, Plan v2.5): Kegelstumpf 5e-16, Kugelkappe 1e-15 gegen Profile2D, Energie 1e-10; FFF_sym mit
    3D-Normalen; Nahfeld folgt dem Querschnitt – `test_v16a_sectioned.cpp`. Golden Files bitgleich
- [x] **M14** CAD-Slicer mit Nurbforge
  - Vorleistung in Nurbforge v0.6.0 (eigener PR): `nf::section(Shell, Plane)`, `nf::critical_heights`,
    `nf::is_extrusion_band`, STEP-Namen lesen/schreiben, `StepLengthUnit::Micrometre`, Thread-Sicherheit
  - Geometrieprüfung mit Fehlercodes für die Prüfschleife des Sprachmodells (`fg.cad.check`, `llm_tool_spec`, `preview`)
  - FG: `FG_ENABLE_NURBFORGE`, Modul `fg::cad`, Achsen/Einheiten, Bandzerlegung, Materialzuordnung, Schichttyp `cad`,
    `--cad-report`, optionale Tschebyschow-Interpolation in y
  - Abnahme: V16b (Prisma/Chiralität), V17 (Zylinder), V18 (Kugelkappe, Kegelstumpf), zwei Materialien, Hohlraum;
    absichtlich fehlerhafte Dateien liefern den erwarteten Fehlercode; `docs/cad.md`, Beispiel `examples/cad_pillar_array.json`
  - Nurbforge-Pin v0.12.1 (Plan v2.26): exakte Randkurven, koplanare Boolesche Differenzen; Fehler in
    `critical_heights` in Nurbforge behoben (Issue #83, PR #84)
  - Erledigt: Nurbforge v0.6.0 (PR #43, gemergt und getaggt; STEP-Leser war schon vorhanden): `section`, `critical_heights`,
    `is_extrusion_band`, `read_step_named`/`shell_names`, `Micrometre`, TSAN-Job. FG: `fg::cad` (`include/fg/cad`,
    `src/cad`), Schichttyp `cad` (expandiert beim Laden), `fgsolve --cad-report`, `fg.cad.check/preview/llm_tool_spec`,
    Tschebyschow-Interpolation der Q-Blöcke (`SectionedLayer::chebyshevNodes`), Presets `cpu-cad`/`win-cad`, CI-Job `cad`,
    Wheels mit Slicer, `scripts/make_cad_examples.py`, `tests/data/cad/`
  - Abnahme in `tests/cad/test_cad.cpp`: V16b (Koeffizienten 1e-13, RK/RCWA 1e-12, Spiegelung abgelehnt), V17 (Bessel
    1e-12), V18 (gegen Profile2D 1e-6, gegen M13-Provider 1e-9, Treppe konvergiert, Energie 1e-10, Tschebyschow 1e-9),
    zwei Materialien + Hohlraum (Bandfolge, Energie, RK ≈ RCWA), fehlerhafte Dateien → Codes; Golden File des Beispiels
  - Nicht umgesetzt: Reziprozitätstest (zwei Materialien), PML-Zone: mit M18 über `checkPmlZones` (CAD-Schnitte in den Zonen ⇒ Fehler)
- [x] **M15** Profiling und Parallelisierung
  - `fg::prof` und Profil vor M15 (Ryzen 9 5900X statt Zielsystem); Threadmodell (scan/slices/blas); parallele Scheiben-S;
    Sternprodukt als Baum fester Form; parallele Koeffizienten/NF/CAD-Schnitte; GPU-residente Ketten (`DeviceMatrix`)
  - Abnahme: Ergebnisse bitgleich für 1/2/4 Threads (alle Beispiele, sequentiell und Baum); Baum = sequentiell 1e-12;
    GPU-residente Kette = CPU 1e-10 (RTX 3090); TSAN-Job; Leistungsbericht (`docs/benchmarks.md`): Transferanteil 1,3 %
  - Offen: parallele Effizienz 36 % auf 12 Kernen (Ziel 60 % auf 16 Kernen; Eigenwertlöser bandbreitenbegrenzt) – auf dem
    Zielsystem nachmessen; RK-Stufen innerhalb einer Scheibe nicht parallel
- [x] **M16** Genauigkeit `fp64` | `mixed` | `fp32` am Backend (kein TF32), angepasstes Scheibenkriterium,
  Schutzmechanismus mit FP64-Rückfall, `CMAKE_CUDA_ARCHITECTURES` 86;89; Standard `auto`: FP32 auf der RTX 3090,
  FP64 auf dem Server und der CPU (`src/cuda/device_policy.cpp`, `FG_PRECISION`)
  - Abnahme: Backend-Unit-Tests (`test_precision`, CPU und RTX 3090), Genauigkeitsstudie (alle Beispiele + V9, V13;
    mixed/fp32 ≤ 2e-5 für V1–V9, Ziel festgeschrieben ≤ 1e-4), Laufzeiten RTX 3090 (N = 10/15/20), `AGENTS.md` angepasst
  - Offen: Laufzeiten RTX 6000 Ada (Zielsystem); V16–V18 in der Studie (CUDA-Build mit Slicer); Schichtmodell-Aufbau
    begrenzt die GPU-Laufzeit
- [x] **M17** Koordinatentransformationen (A = [[1/f']] α, G = [[1/g']] γ), ASR nach Granet für Metalle
  - Abnahme: η = 0 bitgleich; Matrixpfad mit f' = 1 = Diagonalpfad (1e-12); V1, V2 mit η = 0,5 auf 1e-8, V3, V9
    gemeinsamer Grenzwert und z-invariantes 2D = 1D (1e-10, Plan v2.9); V19 (Gold-Lamellen TM, Konvergenztabelle in
    `docs/validation.md`: 1e-3 ohne ASR ab N ≈ 60, mit η = 0,95 ab N ≤ 10)
- [x] **M18** PML (komplexe Streckung), isolierte Strukturen (Steg, Graben, Kontaktloch), strukturierte Ein-/Ausgangsmedien,
  Streufeldformulierung für schrägen Einfall (Plan eq:scat_source, eq:scat_ode)
  - Abnahme: V20a (Fresnel mit PML, 1e-10), V20b (Steg: Zellbreite, w, β < 1e-3), V20c (Wellenleiter: Durchgang 3e-6,
    abruptes Ende auf 1e-4 konvergiert), V20d (Streufeld = Totalfeld 1e-12, RK 1e-10), V20e (Normaleinfall 1e-10),
    V20f (Steg/Graben schräg: Gesamtstreuung 1e-4, Reziprozität 5e-2 bei L = 8 µm), V20g (Kontaktloch 2D: Symmetrie, CAD = Contour2D, 2D = 1D 1e-10);
    Plan v2.10, Messwerte in `docs/validation.md`
  - Offen: Literaturvergleiche (Silberstein 2001 für V20c, Hugonin/Lalanne 2005 für die PML),
    Konvergenzstudie V20g auf dem Zielsystem; Absorption verlustfreier Strukturen 2e-4 statt 1e-6
- [x] **M19** Differenzierbarkeit: diskrete Adjungierte (Plan „Konvention“, Rückwärtsregeln), Formableitungen
  (eq:shape2d, eq:shape3d), C++-API `gradient`/`vjp`, Python `value_and_grad`, PyTorch-/JAX-Adapter
  - Abnahme: Rückwärtsfunktionen gegen Differenzenquotienten 1e-6; Ende-zu-Ende V3, V9, V13, V15, V18 ≤ 7e-7
    (Laurent/Li ≤ 1e-7, Profil-Normalenfeld mitdifferenziert, Rasterfeld NF in v2.12 über eine Rasterzelle); Entartung 1e-9; RK = RCWA
    2e-9; Aufwand 1,3–2,3× Vorwärtsrechnung; Beispiele `optimize_littrow.py`, `optimize_nurbs_pillar.py`; Plan v2.11
  - Phase 2 umgesetzt: Wellenlänge, Winkel φ, ψ, δ, Brechzahl/Permittivität von Superstrat und Substrat (≤ 2e-7, RK 2e-6);
    `checkpoint_every` (bitgleich); anisotrope Materialien (Tensor, Hauptwerte, Euler-Winkel) mit Laurent/FFF_A/FFF_B in
    Lamellen und Profilen, Laurent in 2D-Querschnitten (≤ 3e-7); Koordinatentransformationen (ASR) mit Material-,
    Dicken- und Geometrieparametern (≤ 4e-7, RK 8e-6; Fixpunkte explizit für Geometrieparameter); anisotrope
    2D-Querschnitte mit FFF_B; Rasterfeld NF bei Formparametern mitbewegt (eingefroren war die Verschiebung eines
    Kreises um 50–150 % falsch, nur der Radius war geprüft); λ, Winkel, Superstrat/Substrat auch mit ASR (≤ 2,5e-7);
    `profile2d` isotrop und anisotrop (Materialien, Tiefe, Verschiebungen x0/z0; ≤ 3e-7)
    Aperiodisch (Plan v2.13, Stufe A): Streuflüsse oben/unten bei Normaleinfall, alle Parameterarten außer φ (≤ 3e-7);
    modaler Einfall, Leistungen der geführten Moden (≤ 1e-8); Streufeldformulierung (Stufe B, RCWA und RK): schräger
    Einfall, alle Parameterarten (≤ 1,4e-7)
  - Behoben (Plan v2.53): entartete Scheibenmoden, die die Störung koppelt (quadratische Säule unter Normaleinfall,
    Eckpunkt: 15 % falsch), und die Klassifikation ausbreitungsfähiger Moden im reduzierten Problem (Rauschen in Im κ) –
    `M19_Gradient.DegenerateModesCoupledByTheShape`, `Adjoint.SliceSMatrixDegenerateCoupled`
  - Umgesetzt (Plan v2.54): Profilschichten mit PML auch in der Streufeldformulierung (Schnitt bei der Profilhöhe,
    RCWA und RK, ≤ 2,2e-8); RK schneidet an waagrechten Stücken von Polygonprofilen (vorher Sprung in Q überintegriert)
    – `M19_Gradient.AperiodicProfileLayer`, `V25b.InteriorStepOfPointsEqualsDegree1InRK`
  - Umgesetzt (Plan v2.55, Stufe C1): seitlicher Fluss und Absorption in der Totalfeldformulierung (Normaleinfall,
    RCWA; Felder an den Seitenknoten über Schnitte der Kette, Präfixe und Suffixe; ≤ 5,2e-7) –
    `M19_Gradient.AperiodicLateralAndAbsorbed`, `…2D`
  - Umgesetzt (Plan v2.56, Stufe C2): seitlicher Fluss und Absorption in der Streufeldformulierung (schräg, auch
    `scattered_field` bei Normaleinfall; ≤ 2e-7) – `M19_Gradient.AperiodicLateralAndAbsorbedScattered`, `…2D`;
    behoben: Seitenquadratur bei Profilschichten mit PML (Knoten oberhalb um die Profilhöhe verschoben)
  - Umgesetzt (Plan v2.57, Stufe C3): seitlicher Fluss und Absorption mit RK (Halt der Integration an den Seitenknoten
    wie im Löser, Q auf der Knotenhöhe; ≤ 1,6e-7) – `M19_Gradient.AperiodicLateralAndAbsorbedRK`
  - Offen (Phase 2): GPU-Rückwärtsfunktionen

## Zylinderkoordinaten (Plan v2.14, Teil 7: M20–M21)

Reihenfolge nach M19. Spezifikation: Plan Abschnitte „Erweiterungen ab Version 2.14“, „M20“, „M21“; Prototyp
`scripts/proto_cylindrical.py` (Fasermoden, exzentrischer Kern).

- [ ] **M20** Rotationssymmetrische Strukturen: Fourier–Bessel-Spektrum (zirkulare Komponenten E±, gemeinsames
  k-Gitter), Galerkin-Matrizen mit analytischem Hintergrund, Laurent und Li in r (stetige Hilfsgrößen G±),
  komplexer Integrationsweg bei gebundenen Moden, Gauß-Strahlen und ebene Wellen (Streufeld, Jacobi–Anger),
  Flüsse, Fernfeld, Nahfeld, Schichttypen `rings`/`rings_profile`, CAD-Rotationskörper, Gradienten nach Radien
  - Abnahme: V21a–i (Plan), Golden Files bitgleich
  - Erledigt (Bausteine, Plan v2.15): Modul `fg::cyl` (`include/fg/cyl`, `src/cyl`): Bessel J_n komplexen Arguments
    (Miller, 1e-13 gegen scipy/mpmath), `spectralGrid` (Panels, Wurzelsubstitution an Verzweigungspunkten, komplexer
    Weg), Galerkin-Matrizen (Lommel 5e-14 gegen Quadratur, gemischte Ordnungen per Quadratur, Hintergrund analytisch),
    Laurent und Li in r (`cylQ`), `propagationMatrix` (eq:cyl_M), `homogeneousModes` (eq:cyl_Psi), `flux` (eq:cyl_flux)
    – `tests/unit/test_cyl.cpp`; V21b (Fasermoden) – `tests/validation/test_v21_cyl.cpp`
  - Erledigt (Löser, Plan v2.15): Schnittstelle `detail::ModalBasis` (`CartesianBasis` bitgleich, Golden Files exakt),
    `CylBasis`; Schichttyp `rings`, Block `"cylindrical"`, Einfall `gaussian_beam` (x, z, zirkular, radial, azimutal),
    CSV `C_R`/`C_T`/`C_A`; V21a (Schichtstapel = Dünnschicht je Knoten ≤ 1e-12, R + T = 1; Säule: m ↔ −m 1e-12, Laurent
    energieerhaltend, Li 1,7e-5 bei κ = 4, RK = RCWA) – `tests/validation/test_v21_cyl.cpp`; Beispiel
    `examples/cyl_pillar_beam.json`
  - Erledigt (ebene Wellen, Plan v2.16): Einfall `plane_wave` (Streufeld, Hintergrund wie M18, Jacobi–Anger,
    konsistente Quelle bei Li in r), Streuquerschnitte oben/unten je Harmonischer (CSV `C_Sup`/`C_Sdown`/`C_Ssca`);
    V21c (Mie −5,7e-4), Drehsymmetrie und RK = RCWA mit Quelle – `tests/validation/test_v21_cyl.cpp`
  - Erledigt (Nahfeld, Plan v2.25): Nahfeld in Zylinderkoordinaten (Schnitte x–z und x–y, `nearfield.extent_um`,
    FFF-Rekonstruktion über G± bei Li in r, Hintergrund der ebenen Welle im Ortsraum), Volumenintegrale über die
    Ringe: σ_abs, σ_ext und optisches Theorem (Volumenform) für ebene Wellen (CSV `C_Sabs`, `C_Sext`, `C_Sext_ot`),
    `absorbed_rings` für Strahlen; Zustandsvektoren an beliebigen Höhen basisunabhängig (kartesisch bitgleich) –
    `tests/unit/test_cyl.cpp` (`CylField`), `tests/validation/test_v21_cyl.cpp` (`V21NearField`, V21c
    optisches Theorem und Goldkugel)
  - Erledigt (Strahl als Streufeld, Plan v2.27): `"scattered_field": true` für Strahlen, Hintergrund auf dem Gitter,
    Quelle σ = (M − M_bg) F_bg, dividierte Differenz bei Fast-Resonanz; V21e (Streufeld + Hintergrund = Totalfeld,
    RCWA 1e-13, Nahfeld 1e-12, RK 5e-9) – `tests/validation/test_v21_cyl.cpp`
  - Erledigt (`rings_profile`, Plan v2.28): Radien als Funktionen der Höhe (konstant, Kegel, Kugel, Tabelle), Treppe
    aus `rings`-Schichten (`src/geometry/rings.cpp`, `detail::expandRingsProfiles`) – `V21RingsProfile.*`; RK
    integriert dieselbe Treppe (stetiges M(y) offen)
  - Erledigt (CAD-Rotationskörper, Plan v2.29): `cad` mit `"axisymmetric": true`, Ringe aus den Schnitten
    (`NOT_AXISYMMETRIC`), Bänder `rings`/`rings_profile` – `tests/cad/test_cad.cpp` (`CAD_M20.*`)
  - Erledigt (Winkelspektrum und Fernfeld, Plan v2.30): s/p je Harmonischer, dP/dΩ auf (θ-Knoten) × φ,
    `angular_spectrum.csv`, `far_field.csv` – `V21FarField.*` (Mie S1/S2 auf 4,7e-3)
  - Erledigt (V21f, Plan v2.31): Symmetrie und Integrationsweg; Planfehler: δ-Unabhängigkeit nur innerhalb des
    Diskretisierungsfehlers – `V21f.SymmetryAndIntegrationPath`
  - Erledigt (V21h, Plan v2.32): Konvergenzstudie `scripts/v21h_convergence.py` → `docs/validation_data/`; Befund:
    leckendes Plasmon zwischen den Verzweigungspunkten konvergiert langsam in `dk_factor`
  - Erledigt (Plan v2.33): gestufte Panels um Plasmonen des Hintergrunds zwischen den Verzweigungspunkten –
    `CylSpectrum.GradedPanelsAroundAResonance`, `V21h.LeakyPlasmonBetweenTheBranchPoints`
  - Erledigt (V21i Stufe 1, Plan v2.34): Gradienten für Gauß-Strahlen (Totalfeld, RCWA) nach Radien, Materialien,
    Dicken – `CylAdjoint.*`, `V21i.*`
  - Erledigt (V21i Stufe 2, Plan v2.35): ebene Welle, Radien, Materialien, Dicken – `V21i.PlaneWave`
  - Erledigt (V21g, Plan v2.36): Vergleich mit Popov/Bonod, Abb. 4, 6, 7 – `V21g.*`; Planfehler: Fast-Resonanz des
    Knotens k ≈ 0 bei ebenen Wellen (RK-Rückfall → dividierte Differenz); Befund: κ_max bei kleinen Löchern in Metall
    in Einheiten von 1/R
  - Erledigt (V21d, Plan v2.38): Säule gegen M18 mit PML 6,2e-4 (`V21d.PillarAgainstCartesianPml`); Planfehler: Moden
    eines verlustfreien Hintergrundfilms nahe der Abschneidung liegen dicht am deformierten Weg (Kontaktloch wanderte
    mit `dk_factor` um 10 %) → gestufte Panels um die Moden (`cyl::planarBoundModes`), jetzt dk-unabhängig auf 1e-7
    (`V21d.ContactHoleSpectrumIndependentOfDensity`); `S_lat` in `efficiencies.csv`
  - **Offen für die Abnahme:** `V21d.ContactHoleAgainstCartesianPml` auf dem Zielsystem (`FG_SERVER_TESTS=1`,
    kartesisch N = 14/18/22 und Zelle 2,4 µm mit N = 26; lokal N = 12: 0,5640 gegen M20 0,5544, fallend)
  - Erledigt (Plan v2.48): Gradienten nach den Halbraummaterialien (Superstrat Realteil, Substrat; ebene Welle nur
    Substrat) bei festem Spektralgitter (`cyl::homogeneousModesBar`, C++-API `CylindricalSpec::fixedK`) –
    `V21i.HalfSpaceMaterials`, `V22g.HalfSpaceMaterialsOfTheClassPath`
  - Erledigt (Plan v2.49): Gradienten für den Strahl als Streufeld (dieselbe Lösung wie das Totalfeld, über die
    Totalfeldkette) – `V21i.ScatteredBeam`, `V22g.ScatteredBeamThroughTheClassPath`
  - Erledigt (Plan v2.50): Gradienten nach `rings_profile`-Parametern (Dicke, Kegel, Kugel, Tabelle; über die Treppe)
    – `V21i.RingsProfile`, `V22g.RingsProfileInTheClassPath`
  - Erledigt (Plan v2.51): Superstrat bei ebenen Wellen (k∥ der Quellspektren, Hintergrund, Normierung auf µm²) –
    `V21i.HalfSpaceMaterials`, `V22g.HalfSpaceMaterialsOfTheClassPath`
  - Umgesetzt (ohne Testlauf): Gradienten mit RK für Strahlen (Ringschichten, feste Schrittfolge) – `V21i.RkRingLayers`,
    lokal nicht gelaufen, auf dem Zielsystem nachholen
  - Offen bei den Gradienten: RK für ebene Wellen (affine Quellenkette)
- [ ] **M21** P-zählige Drehsymmetrie: gekoppelte Harmonische m0 + lP, Winkelkoeffizienten aus `polygon2d`/
  `contour2d`/`cad`, Symmetrieklassen, Laurent (FFF als Stufe 2)
  - Abnahme: V22a–g (Plan)
  - Erledigt (Plan v2.39): Winkelkoeffizienten χ_q(r) aus Regionen (`fg::cyl::arcsInside`, `angularCoefficients`,
    Kreis-Rand-Schnitte als Bernstein-Nullstellen, innen/außen aus der Randtangente), kritische Radien,
    Symmetrieprüfung und -ordnung (`hasRotationSymmetry`, `rotationOrder`) – `tests/unit/test_cyl_angular.cpp`;
    Bernstein-Hilfen nach `fg/geometry/bernstein.hpp` (M24 bitgleich); gekoppelte Laurent-Blöcke (`coupledQ`,
    `HarmonicMap`, `AngularSection`, Plan eq:cylP_Q); **V22b** (exzentrischer Kern, 1,6e-10 bei L = 7) –
    `tests/validation/test_v22_cylp.cpp`
  - Erledigt (Plan v2.40): Löser je Klasse – `CylBasis` mit `HarmonicMap` (M20 bitgleich), Schichttypen
    `polygon2d`/`contour2d` im Zylinderstapel mit `"symmetry": {"rotation": P, "L": n}`, ebene Welle
    (`coupledSource`) und Strahl je Klasse; **V22a** (3e-13), **V22d**, **V22e**, `V22Config` –
    `tests/validation/test_v22_cylp.cpp`
  - Erledigt (Plan v2.41): V22c als Test – lokal grob (`V22c.SquarePillarCoarse`, 2,5e-3), Abnahme auf dem
    Zielsystem
  - Erledigt (Plan v2.42): Volumenintegrale (σ_abs, optisches Theorem, Ringabsorption des Strahls) und Nahfeld im
    Klassenpfad (`cyl::sectionVolume`); `V22Volume` (Energiesatz 1e-13), `V22NearField`
  - Erledigt (Plan v2.43): **V22f** – `cad` mit Drehsymmetrie (Bänder `contour2d`/`contour2d_staircase`,
    `E_ROT_SYMMETRY`, `rotation_order`; Sechseck aus STEP = `polygon2d` auf 1,3e-14) – `tests/cad/test_cad.cpp`
  - Erledigt (Plan v2.44): **V22g** – Gradienten im Klassenpfad (Gauß-Strahl; Formparameter von `polygon2d`/`contour2d`
    über die Bogenenden, `cyl::coupledQBar`; ≤ 6,5e-8 gegen Differenzenquotienten) – `tests/validation/test_v22_cylp.cpp`
  - **Offen für die Abnahme:** `V22c.PillarsAgainstCartesianPml` auf dem Zielsystem (`FG_SERVER_TESTS=1`; Quadrat und
    Sechseck κ_max = 8, L = 2/3 gegen M18 N = 10/14, Silber als Konvergenzstudie)
  - Erledigt (Plan v2.45): Beschleunigung – Halbräume und homogene Schichten gruppenweise, Quellen über das
    Schur-Komplement (Säule P = 3, L = 2: 29 s → 16 s) – `CylGrouped.EqualTheDenseOperations`
  - Erledigt (Plan v2.46): Strahl als Streufeld im Klassenpfad (Hintergrund je Klasse auf dem Gitter, strukturierte
    Schichten → Außenmaterial) – `V22Scattered.BeamScatteredFieldEqualsTotalField`
  - Erledigt (Plan v2.47): Gradienten für ebene Wellen im Klassenpfad (Quellenkette von V21i Stufe 2 je Klasse,
    `cyl::coupledSourceBar`; ≤ 4,6e-10 gegen Differenzenquotienten) – `V22g.PlaneWaveThroughTheClassPath`,
    `CylCoupled.SourceReverseRuleAgainstDifferences`
  - Plan v2.48: Ringschichten einer Klasse je Harmonischer zerlegt (Planfehler: entartete Paare m, −m mischten die
    Blöcke, Gradient nach dem Außenmaterial um 2 % falsch); Formparameter von Randstücken auf Kreisen um die Achse
    abgelehnt (Randterm offen)
  - Erledigt (Plan v2.52): Randterm für Kreisbögen um die Achse (Kreis, Kreisring, Kreis → Ellipse wieder als
    Formparameter) – `CylCoupled.ArcsAboutTheAxisAgainstDifferences`, `V22g.EllipseAboveRingsWithTwofoldSymmetry`
  - Als Nächstes: Abnahme `V22c.PillarsAgainstCartesianPml` auf dem Zielsystem, dann M21 abschließen

## Dispersive Materialien (Plan v2.18–v2.19, Teil 8: M22)

Unabhängig von M20/M21, darf vorgezogen werden (Plan Abschnitt „Erweiterung ab Version 2.18“). Spezifikation: Plan
Abschnitt „Dispersive Materialien (M22)“.

- [x] **M22** Dispersive Materialien: Materialwert = Zahl, `[Re, Im]` oder Modell (`table` aus `file`/`data` mit
  `linear`/`cubic`, `sellmeier`, `cauchy`, `drude_lorentz`) in `n`, `eps` und `eps_principal`; Auswertung je
  Scanpunkt über `Stack::at` / `detail::resolveStack` an jedem Einstieg; frühe Prüfung (Bereich, Pol, verlustfreies
  Superstrat) mit JSON-Pointer; Zwischenspeicher in `Simulation`; `diagnostics["materials"]`, `materials.csv`,
  `fg.material_eps`; Gradienten nach λ (Kettenregel) und Modellwerten; Import `fouriergrating.materials.from_refractiveindex`
  - Abnahme: V23a–h (Plan), Golden Files bitgleich
  - Erledigt (Plan v2.19): `fg::Dispersion` (`src/geometry/dispersion.cpp`), `Material::at`/`Stack::at`,
    `detail::resolveStack` an jedem Einstieg; Unit-Tests `test_dispersion` (V23b: Malitson 1e-14 und n_d = 1,4585,
    Drude–Lorentz Im ε > 0, Tabelle exakt an Stützstellen, `cubic` = kubisches Polynom 1e-13, dε/dλ und
    Modellableitungen gegen Differenzen 1e-8, nm/eV/Datei = µm; V23g: Fehler mit Pointer vor der Rechnung);
    `test_validation_v23` (V23a bitgleich 1D/2D/anisotrop; V23c `solveScan`, RK, `Simulation` mit Rücksprüngen, Sweep
    über λ und Modellwert, Nahfeld, `orderSMatrix`, Hauptachsen, PML, Zylinder bitgleich zu festen Werten; V23d
    Drude–Lorentz-Halbraum = Fresnel 1e-12, Sellmeier-Gitter R + T = 1 auf 1e-10, Rayleigh-Anomalie im dispersiven
    Substrat ±1e-10 µm; V23e Gradienten gegen Differenzen ≤ 4e-6 relativ, RCWA/RK, Tabellen linear/kubisch,
    Hauptachsen, `Simulation` = `gradient` bitgleich; V23f `model_builds`); Python `test_materials.py` (V23h,
    `material_eps`, Scan = feste Werte, Gradient); Beispiel `examples/dispersive_metal_grating.json` mit Golden File
  - V23c mit CAD-Schicht läuft im CI-Job `cad` (`-R "CAD|cad_pillar|V23c"`; lokal ohne Nurbforge übersprungen)
  - Drude–Lorentz-Werte (Ag, Al nach Rakić) und Literaturangaben [D1]–[D4] geprüft (Plan v2.20): `fg.material_eps`
    gibt die Rakić-Tabellen von refractiveindex.info auf die 5 Stellen der Tabelle wieder

## CAD-Import für 1D-Gitter (Plan v2.22, Teil 9: M23)

Setzt M14, M17 und M19 voraus. Spezifikation: Plan Abschnitt „Erweiterung ab Version 2.22: CAD-Import für 1D-Gitter
(M23)“. Anlass: Meldung zum z-invarianten Liniengitter aus Nurbforge (v2.21).

- [x] **M23** CAD-Import für 1D-Gitter: Prüfung der z-Invarianz (`NOT_Z_INVARIANT`), ein Profilschnitt bei `z_cut_um`,
  Linienschnitt → Intervalle mit Normalen (Paritätsregel, Naht verschmolzen, Überlappungen als Intervall-Operationen),
  Normalenfeld mit linear interpoliertem Winkel (Plan eq:cad1d_N), `Sectioned1DLayer` (RK, RCWA, Tschebyschow, ASR,
  Nahfeld, Gradienten), Bänder `homogeneous`/`lamellar1d`/`sectioned1d`, Bericht und Vorschau in 1D
  - Abnahme: V24a–i (Plan)
  - Erledigt (Plan v2.23): `src/geometry/line_section.cpp` (Linienschnitt, Intervalle, Normalenfeld),
    `Sectioned1DLayer`/`Sectioned1DModel`, `ChebyshevQ` (gemeinsam mit `SectionedModel`), 1D-Zweig des Slicers
    (`NOT_Z_INVARIANT`, `z_cut_um`, Bänder `homogeneous`/`lamellar1d`/`sectioned1d`, Vorschau des Profils),
    Formgradienten über `AdjointSlice::gridsOfSection`; Tests `test_line_section`, `test_sectioned1d`, `CAD_V24`
    (V24a–h), Python `test_line_grating_1d` (V24i); Beispiel `examples/cad_line_grating_1d.json` mit neuem Golden File
  - Nicht enthalten: PML mit `sectioned1d` (klare Fehlermeldung)

## NURBS-Profil in 1D-Gittern (Plan v2.37, Teil 10: M24)

Setzt M23 voraus (ohne Nurbforge). Spezifikation: Plan Abschnitt „Erweiterung ab Version 2.37: NURBS-Profil in
1D-Gittern (M24)“. Anlass: Wunsch aus der Anwendung (Issue #30).

- [x] **M24** `profile1d` mit `"shape": "nurbs"`: eine offene periodische NURBS-Linie (Überhänge erlaubt), Material
  aus der Laufrichtung (Plan eq:nurbs1d_rule), kritische Höhen aus den Extrema der rationalen Bézierstücke (Plan
  eq:nurbs1d_crit) als interne Bruchstellen einer einzigen Schicht (`Sectioned1DLayer::yBreaks_um`), Prüfungen mit
  Kennungen `NURBS_*`
  - Abnahme: V25a–h (Plan)
  - Erledigt (Plan v2.37): `src/geometry/nurbs_profile.cpp` (`NurbsProfile`, `NurbsProfileLineProvider`),
    Bandgrenzen in RK (Löser und Gradient, einseitige Auswertung) und Tschebyschow je Band, Konfiguration mit
    Prüfungen; Tests `NurbsProfile.*`, `V25b`–`V25g`, `CAD_V25`, Python `test_profile1d_nurbs.py`; Beispiel
    `examples/profile1d_nurbs.json` mit Golden File; behoben: `lineCrossings` an Nullstellen am Stückende (M23)
  - Nicht enthalten: Formgradienten (`depth_um`, Kontrollpunkte), GUI-Formular, 2D-Stapel
