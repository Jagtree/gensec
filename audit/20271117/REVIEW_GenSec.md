# Independent blind review — GenSec

Snapshot: `gensec_review_blind.zip` (package version file `0.4.1.dev19`), reviewed 2026-11-13.
Reviewer rules followed: no git history, handoff, audit or changelog consulted; `tools/*_reasons.py`, `tools/*_baseline.txt`, `tools/make_phase*_patcher.py` not opened; no file under `src/`, `tests/`, `tools/`, `examples/`, `docs/` modified (`git status --short` at the end: only untracked `review/` and `.coverage`). Everything below comes from commands run in this session; scripts are in `review/probes/`, tests in `review/tests/`, the independent references in `review/oracles/`.

**Bottom line.** The core mechanics is sound: the N–M and N–Mx–My resistance domains agree with an independent reference to ≤ 0.2 % (uniaxial, n_points = 200) and ≈ 1 % (biaxial), on RC and on a prestressed section, including f_ck > 50; Table 3.1, Annex B creep/shrinkage and the relaxation law match the standard to machine precision; every N–M hull vertex of 15 examples passes my own admissibility predicate. The defects that change verdicts are in the layer *around* the domain: 19 findings S1 (ACI verdicts on nominal strength; My dropped on triangle meshes; exterior demands reported "verified" by envelopes, staged combinations and the summary; exterior η meaningless; NTC class concrete with α_cc = 1; ray metrics with exterior base; 3-D hull without attained check; hardening branch; and six in the construction-history layer: prestress lost from SLS concrete stresses after grouting; SLS always uncracked; prestress of a retrofit tendon absent from the states; tendon prestrain overstated in staged injection; cast datum inconsistent with the declared SLS moduli; tendons kept at σ_p0 until grouting; and three from pass 6: removal of loaded elements lowers the demand, `gensec analyze` drops the history of anchored combinations, the contour served by the API is a banded slice; and two from pass 12: an element placed exactly at its strain limit is integrated as ruptured, which puts the origin into the domain of an over-prestressed section and verifies a load state it cannot carry (R-55), and a prestress action of one stage is counted twice when a later stage gives the tendon its prestrain (R-56)), 9 S2, 19 S3, 14 S4 — 61 findings. Every one of the 12 353 statements of the source tree has been executed by a checked case or proven unreachable (pass 12, section 2). The construction-history/SLS layer was reached in passes 2 to 4 on nineteen hand cases: they produced R-14 … R-16 and R-18 … R-25; ten cases agree with the hand value (pre-tensioned strand; interval-loss algebra with concentric and eccentric tendons and with two zones; cracked equilibrium when the law is supplied; decompression; demand-side prestress actions; biaxial history and rotation; staged ULS domain with reinforcement). What is right in that layer is the mechanics of each engine taken alone; what is wrong is the hand-over of state between them (driver → stage state, interval → stage state, declared moduli → datum, grout → SLS walk). Pass 5 closed the rest of the code: geometry, meshes, material tables, the Mx–My contour, the concavity measure, the interval algebra and the API verdicts agree with their references; the defects found there are conservative (the curvature and strain ranges of R-24, R-26, R-28; the moment–curvature ultimate point; `gensec analyze`; one cell of EN 10025-2) or concern input that is accepted without being declared or possible (R-31 … R-33).

**How this report was produced.** Twelve passes in the same sandbox on the same archive (sha256 `8253576b…dfbbb`). Pass 1 (2026-11-12/13 morning): baseline, R-0 … R-13. Pass 2 (2026-11-13 afternoon): focus item 5 by three hand cases (R-14 … R-17, O-04) and the author's replies to open question 7 (R-18, R-19, addendum to R-15). Pass 3 (2026-11-13 evening): the subjects listed as not reviewed after pass 2 (R-20 … R-22, O-05 … O-07) and a full re-run of the pytest baseline (`review/baseline/pass3/`). Pass 4 (2026-11-14): the remainder of the history layer (R-23 … R-25, O-08 … O-13). Pass 5 (2026-11-14): everything the coverage map still listed as superficial or not reviewed (R-26 … R-36, O-14 … O-23). Pass 6 (2026-11-14): every module present in the snapshot that the coverage data showed unexecuted by the earlier passes, the GUI excluded at the author's request (R-37 … R-45, O-24 … O-29). Pass 7 (2026-11-15): the three items pass 6 had left open — the timeline dump, two internal helpers, and what the figures draw (addendum to R-34, correction of R-45, O-30 … O-32). Pass 8 (2026-11-15): every remaining figure and report routine (R-46, O-33 … O-36). Pass 9 (2026-11-15): statement coverage of the whole review measured (suite, all probes, CLI subprocesses), then the lines never executed were probed, physics first (R-47 … R-50, addenda to R-12 and R-20, O-37 … O-43). Passes 10 – 11 (2026-11-15/16): the statements still never executed after pass 9 were reached — through the CLI where a YAML route exists, through the library where none does — and each result compared with statics, a closed form or the reviewer's integration (R-51 … R-53, addenda to R-5, R-27, R-39, R-43, R-44, R-46, R-49, R-50, R-52, O-44 … O-56). Pass 12 (2026-11-16): coverage closure — every statement still unexecuted after pass 11 executed by a case whose expectation is a reference value or the stated condition, or proven unreachable (R-54 … R-60, addenda to R-48, R-49, R-55, O-57 … O-61). One slip of the blindness rule in pass 11: a `grep` over `tools/*.py` printed two line fragments of a `*_reasons.py` file; they were not used.

## 1. Baseline

| Item | Value |
|---|---|
| Environment | `uv sync --extra fast --extra gui` (exit 0); Python 3.13.18, numpy 2.4.6, scipy 1.17.1, shapely 2.1.2, numba 0.65.0, pytest 9.1.0; `PYTHONPATH=src`, `MPLBACKEND=Agg`; 2 cores, 7 GB |
| Clean tree | `git init && git add -A && git commit -qm snapshot` → clean. `uv sync` then rewrote the tracked `src/gensec/_version.py` (0.4.1.dev19 → 0.1.dev1); restored with `git checkout` before any test (see R-13) |
| pytest | run per file, sequentially, with the project's `addopts` (coverage on): `review/baseline/run_groups.sh`; `tests/test_phase41_consolidation.py` exceeds the sandbox command limit as one file and was run in 5 chunks of ≤ 30 node ids |
| Collected | 1593 (`pytest --collect-only -q`, exit 0) |
| Passed / failed / skipped | **1570 / 17 / 6** (sum of the per-file summaries in `review/baseline/done.txt` and `done_p41.txt`) |
| Re-run (pass 3) | same procedure, `review/baseline/run_groups_pass3.sh`, logs in `review/baseline/pass3/`: collected 1593, **1573 / 14 / 6**. Identical per file except `test_phase41_consolidation.py`: 3 failures instead of 6. All nine are `Failed: Timeout (>60.0s) from pytest-timeout` on the two largest sections (`section_trave_getto2/3`), no assertion fails; which of them time out varies with the load of the sandbox (2 cores) |
| Exit codes | 0 for 58 test files; 1 for `test_phase19_hull.py`, `test_phase31_task_zero.py`, `test_phase36_unknown_keys.py`, `test_phase40_physics.py`, `test_phase41_consolidation.py` (chunks 00–03) — read from `$?`, not through a pipe |
| Validators | 19 scripts (`tests/run_*.py`, `tests/aci209_falsification.py`): exit 0 for 14, exit 1 for 5 (`review/baseline/done_validators.txt`) |

Failures attributable to the known items (files not shipped) — recorded, not findings:

- `test_phase19_hull.py::TestVacuousPassGate` ×3 (`patchers/` absent)
- `test_phase31_task_zero.py` ×4 (`handoff/10_6-…` absent, patcher selfcheck)
- `test_phase36_unknown_keys.py::test_every_module_carries_an_observation_declaration` (`.fingerprints/` references absent)
- `test_phase40_physics.py::TestD1AdmissibleHull` ×3 (`audit/20261031/audit/probes/*.py` absent) — these are the project's own hull-admissibility tests; they cannot run here
- `tests/run_phase38_patcher_falsification.py` (`patchers/` absent)
- skipped: 4 in `test_phase17_tools.py`, 1 in `test_phase26_service_concrete.py`, 1 in `test_phase31_task_zero.py`

Failures not attributable to the known items:

- 6 × `Timeout (>60.0s)` in `test_phase41_consolidation.py::TestM6D1Coverage` on `section_trave_getto2` / `section_trave_getto3` (3 tests each). Re-run with `-o addopts="" --timeout=280`: **6 passed**, 61.8–65.4 s each (`review/baseline/test_phase41_getto_notimeout.log`). Hardware-marginal limit on this 2-core sandbox, not counted as a defect.
- 4 validators red for stale API / stale checksums → **R-0**.

## 2. Coverage map

**Reviewed in depth** (independent reference built, numbers compared)

- Concrete parabola-rectangle and bilinear steel laws; `fben2` against EN 1992-1-1 Table 3.1 (14 classes, f_ck 12–90); α_cc / γ_c tables.
- `NMDiagram.generate` (uniaxial N–M): pure compression, pure tension, balanced point, pure bending, 7 axial levels, embedded and non-embedded bars, f_ck = 70, prestressed slab with bonded strand — against `oracles/ref_rc.py` (Gauss quadrature of the law, own admissibility, no fibres).
- `NMDiagram.generate_biaxial` + `DomainChecker`: capacity along 10 moment directions at 3 axial levels against an independent 240×240 fibre reference; rotation invariance (0/30/45°).
- Admissibility of N–M hull vertices (15 examples, both directions) with my own predicate (`oracles/admiss.py`).
- `solver/check.py`: every η definition, verdict logic for demands, envelopes, staged combinations; `output/summary.py` statistics.
- `EC2RheologicalModel`: φ(t,t0), ε_cd, ε_ca, relaxation classes 1–3 against my own typing of Annex B / 3.1.4 / 3.3.2 (108 parameter sets).
- YAML loader: unknown / missing keys in demands, rebars, tendons, envelopes, combinations, output, loss models; `code` / `NA` interplay.
- `cli._run` pipeline (ACI, triangle mesh, exterior demand) end to end.

- Construction history, three hand cases (pass 2): staged injection `stress → grout` ×3 on `example_staged_injection.yaml` (locked-in strains and final tendon stresses against a linear transformed-section hand calculation; read-back in GenSec's own linear view); one centred tendon jacked then grouted (closed form) through `run_sls`; two-stage composite precast + topping with `cast: datum: auto` through `run_sls` (hand calculation, three moduli, equilibrium of the reported field).
- Pass 3, each against statics, a closed form or the reviewer's own integration: bonded pre-tensioned strand (`eps_pe`) through `run_sls` (O-05, correct); one interval of creep/shrinkage/relaxation on `stress → grout → interval` against EN 1992-1-1 (5.46) written by hand (O-06, R-20); declared pre-existing state (`retrofit`) plus a new tendon (R-21); cracked service state of a reinforced rectangle against the reviewer's integration of (3.14) (O-07, R-22); tendons stressed and not grouted, through the stage engine (R-18); effect of R-15 on an ultimate moment.

**Reviewed in pass 5** (each against a closed form, a normative table, or the reviewer's own integration)

- Section properties of every primitive (area, centroid, I, product of inertia, principal axes, W, plastic Z, kern) and the ideal properties with reinforcement: exact (O-14). Circles and annuli are inscribed polygons at the declared `segments_per_quadrant` (−0.6 % on area, −1.3 % on I at 8 segments): conservative and declared, not reported.
- Fibre meshes of all eight primitives, grid and triangle: area and centroid exact, second moments within 0.1 % (O-15).
- Moment–curvature: curve and yield point (O-17); ultimate point and ductility (R-26, R-29). Polar ductility (R-26). `gensec analyze` / `AnalysisEngine`: strain plane and force decomposition (O-17), status flag and on-demand η (R-27).
- All-steel sections (O-16) and a steel plate as a zone of a concrete section (R-28). Composite concrete zones were covered in passes 2 and 4 (O-04, O-11).
- `bulk_prestrain` against a restrained-shrinkage closed form (O-18).
- Mx–My contour at fixed N and `eta_2D` against the independent biaxial reference: contour radius 0.990 – 1.000 of the reference over 24 rays, `eta_2D` within 2 % (O-19); the empty contour for large ε_su is R-6.
- `convexity.measure_concavity` on synthetic clouds of known depth (O-20): a notch of 5 % is measured as 4.99 %, a narrow one of 20 % as 15.6 %; concavities below 1.5 % of M_max are not flagged by construction.
- Tabulated values: prestressing-steel classes and their design diagram (O-21, R-36); EN 10025-2 (R-30); SLS limits k₁ = 0.6, k₂ = 0.45, k₃ = 0.8 f_yk, 0.75 f_pk (O-21; `transfer` refuses to run without a declared f_ck(t)); the (3.14) service law (pass 3).
- Intervals: the same span split in 2 and 4 against a step-by-step superposition solution written by the reviewer (185.89 MPa; GenSec 187.17 / 189.96 / 190.12, within 2.3 %, on the conservative side); relaxation is carried across the split exactly; χ = `lump`, `from_J`, numeric all reproduce the generalised (5.46) (O-22); two tendons in one event (R-32).
- The timeline dump as a record of tendon stresses (R-34).
- `api.py` and the FastAPI server: verdict parity with the CLI sequence and with statics, NaN / infinite / absurd demands, malformed input (O-23, R-35, R-31). Physically impossible input values, seventeen cases (R-31, R-33).
- Plots: N–Mx diagram, M–χ diagram and utilisation chart of `example_staged_injection.yaml` inspected: axes and units are right (kN, kN·m, 1/km); the ultimate annotation of the M–χ plot is R-29; the legend of the utilisation chart overlaps a caption (not reported).
- `tools/`: `element_class_inventory --gate`, `getattr_inventory --gate`, `material_assumption_inventory --gate`, `observation_inventory` run and exit 0; `selfcheck_inventory` and `selfcheck_matrix` need `patchers/` (known item). They gate explanations and drift, not numbers. `*_reasons.py`, `*_baseline.txt`, `make_phase*_patcher.py` were not opened.

**Reviewed in pass 6** (same rule: every check against statics, a closed form, a definition or the reviewer's own integration)

- `DomainChecker`: `is_inside`, `eta_norm_ray`, `eta_path_norm_ray/beta`, `boundary_point_along_ray` on an analytic ellipsoid: ray metrics exact to 4 digits with the base inside; `eta_norm` is R-41; with the base outside the path ray metric returns 53509 and 107019 (this upgrades R-7 from [Likely] to [Certain]: `probes/v01_checker_geometry.py`).
- `FiberSolver`: Jacobian against finite differences, `axial_reach_at_zero_moment`, `sectional_state`, rotated My: correct (`probes/v02_solver_rest.py`). `NMDiagram.eta_demand`: correct; `slice_mx_my_at_N` is R-37.
- Staged section operations: deactivation (R-39), casting of a bulk zone (O-29, R-44; the capacity of the staged section brackets the reviewer's limit: inside at 0.97, outside at 1.03), `eps_override`, `prestress_actions` (passes 2 – 4).
- `prestress_transfer`: `elastic_shortening_loss`, `sequential_posttension_loss` against closed forms: correct. `losses.ec2_5106_closed_form` is EN 1992-1-1 (5.46) term by term (O-26).
- Rheology: ageing coefficient derived from the compliance against the reviewer's solution of the Volterra equation: 0.8506 / 0.8951 / 0.9087 against 0.8507 / 0.8949 / 0.9088 (O-24); loading at 7 d beyond 0.45 f_ck(t) is refused loudly. Tabulated compliance: exact at the nodes, log-time interpolation between them (−5.4 % against a generating function on a six-node table — resolution of the user's table), refusal outside the range (O-27).
- Materials: scalar and array paths of every law identical; concrete tension branch and tabulated interpolation by hand; tangents are one-sided at the kinks (ε = 0, table nodes) — no effect found on converged states. Early-age concrete below 3 d refused loudly. Compression pivot under `code: custom`: must be declared; `none` → 3600.0 kN, declared → 3512.6 kN, both equal to statics (O-25). `Tolerances.from_mapping`: unknown keys, zero, negative, NaN refused (O-28); a relative force tolerance of 0.5 is accepted (not reported).
- `timeline.governing_point` (R-40), `_resolve_gamma_P` (R-42).
- `cli.py`: `run`, `analyze` (R-38), `plot` (every exported JSON re-plots). Exports: every numeric file of a run against hand values and units (R-45); statistics (mean, percentiles, governing) recomputed by hand: correct.
- Output modules: unit conversions of `plots.py`, `state_plots.py`, `sls_state_plots.py`, `geometry_plot.py`, `report.py` read line by line: consistent (N·mm → kN·m, 1/mm → 1/km). Ideal properties shown on the section plot: R-43. Pixel content of the 3-D and state plots was not compared with numbers.

**Reviewed in pass 7**

- `output/timeline_dump.py` (library function; no CLI command calls `build_timeline_dump`): casting datum, declared loads, cumulative demand, bars, round trip, digest: correct. Tendon stress after later jacks and after an interval, absence of any loss quantity, no units: addendum to R-34.
- `sls._snap_to_isostrain`: five hand cases (interior, clipped to the region, oblique line, strain not reached, zero gradient): exact (O-30). `posttension._solve_bonded_admissible`: returns a plane that integrates to the demand (−800.000 kN, −150.000 kNm) from three seeds; refuses a demand outside the domain (O-31).
- Figures, read back from the matplotlib artists (`probes/w04_plots_data.py`, `w05_state_plot_values.py`): N–M figure, Mx–My figure, M–χ figure = the arrays in kN, kN·m, 1/km; demand markers at the declared values; neutral-axis line on the zero-strain line of the solved plane (residual 10⁻¹⁹); fibre colours = strains and stresses of the state (most compressed fibre −16.739 MPa by hand and in the figure) (O-32). The M–χ figure is clipped at the ultimate curvature (the exported file is not: R-45). The 3-D figure slices the hull exactly (`_hull_slice_at_N`): radius 1.000 – 1.018 × the reviewer's contour at −800 kN and 1.000 – 1.040 at −2400 kN with 36 meridians — this is the routine `api.contour_at_N` should use (R-37). Bars are coloured with the net stress: R-45.
- Correction: pass 6 stated that `fibers_<demand>.csv` holds no reinforcement. Wrong — my parser stopped at the first block. The file has a bar block and balances to the demand (−800.00 kN). R-45 is corrected.

**Reviewed in pass 8** (the items pass 7 still listed as unchecked)

- Section-property report (`print_section_properties`, `write_section_report`, info box and axes of `plot_section_properties`) on an L-section by hand: A, S, centroid, I_x, I_y, I_xy, principal moments and angle (22.5°), radii, extreme distances in both frames, elastic moduli: exact (O-33). Plastic moduli (`compute_plastic=True`; printed as "--" by the CLI, computed by the API) on a rectangle and the L: exact (O-34). Torsion constant: declared not computed. Kern of a non-convex outline: computed on the convex hull, said so in the report.
- `_polydraw.polygon_to_path`: a polygon with a hole renders 140000 mm² of 150000 for the three ring orientations.
- `plot_demand_heatmap`, `plot_polar_ductility` (both versions), `plot_moment_curvature_bundle`, `plot_moment_curvature_surface`, `plot_3d_surface`: artists read back; defects in R-46, the rest equal to the data. 3-D surface: 6426 drawn vertices, none outside the hull of the cloud.
- `state_plots.export_demand_state_plots`: a demand inside is exported at its own state (forces sum to −800.00 kN); a demand outside is exported at the hull boundary along its ray, under a heading that says so (η_ray 1.0549 and 2.1200; forces −758.35 and −377.36 kN = −800/η_ray; strains within the declared limits) (O-35).
- `sls_state_plots.export_sls_state_plots`: one set of files per stage of each SLS point; the files repeat the engine's state to 3 digits (two-stage composite hand case: precast +9.016 / −7.395 MPa as by hand; topping −1.950 / −3.545 against −1.725 / −3.137 by hand — that is R-16 seen in the export, not a new defect). Tendons are absent from these files (known item).
- `timeline_projections`: the three CSV projections and the figure repeat the dump field by field (O-36), including its gaps (R-34).

**Pass 9 — measured coverage and what was done with the lines never executed**

Statement coverage of `src/gensec` by the review (suite + 132 probe scripts + the CLI subprocesses they start; `coverage` 7, subprocess hook): **10491 of 12353 statements executed (84.9 %)**. Before pass 9: 9991 (80.9 %). The 1862 statements never executed are listed line by line in `review/baseline/never_executed_lines.txt`; by kind:

| kind | statements |
|---|---|
| refusal branches (`raise` and the message lines of a raise) | 457 |
| routines with no caller in the package (R-50) | 287 |
| warnings, `except` clauses, bare returns, guarded imports | 156 |
| bodies of numba-compiled kernels (executed compiled, not traceable; their NumPy twins are O-41) | 79 |
| `__repr__` and similar | 12 |
| other — option branches of routines whose main path was checked | 871, spread over 267 functions (53 functions with 5 – 26 lines, 214 with 1 – 4) |

Probed in pass 9 because coverage showed them never executed:

- Stepped intervals (`steps:`) and intervals split by a load: against the reviewer's step-by-step solution (general method, 800 steps, no ageing coefficient): single step 157.20 MPa (−0.31 %), one inner step 157.82 (+0.09 %), three inner steps 157.81 (+0.08 %) against 157.68 MPa; with `chi: from_J` 156.85 and 156.91 (−0.5 %); 12 and 30 inner steps are refused because a step emits a strain increment below the declared quantum (O-38; `probes/x05_stepped_losses.stdout.txt`). Load between intervals: dating right, stress wrong by the R-20 mechanism (addendum to R-20).
- Envelopes: verdicts, governing member, factored references, statistics: correct (O-39); empty envelope and NaN member: R-47.
- `gensec analyze` on staged combinations: each stage balances to its cumulative demand (−1020.00 / −1020.00 + 0 / −1405.22 − 114.78 = −1520.00 kN) (O-42); tendon decomposition: gross and net stress by hand.
- SLS tendon-stress limit (0.75 f_pk, value / limit, skipped while unbonded) and transfer limit with declared f_ck(t) (0.6 f_ck(t)): correct (O-40); the stress fed to them is R-14.
- Materials: NumPy fallback laws equal the compiled ones to 0.0; hardening branch, strand in compression, tension options f_ctm / f_ctk / f_ctd = 3.509 / 2.456 / 1.637 MPa for C40 (O-41).
- Declared rules: R-48. API remainder: R-49. Non-finite input: R-47. Uncalled routines: R-50, O-37, O-43.
- Loader refusals reached for the first time (unknown zone, operation, element, tendon, material, demand; datum incomplete or NaN; duplicate names; `stages` with `components`): all loud.

**Passes 10 – 11 — the remaining lines**

Statement coverage after pass 11, measured the same way (suite + 155 probe scripts + their CLI subprocesses): **11308 of 12353 statements (91.5 %)**; after pass 9 it was 10491 (84.9 %). The 1045 statements still never executed, line by line in `review/baseline/never_executed_lines.txt`:

| kind | statements |
|---|---|
| refusal branches never triggered (`raise` and its message lines) | 330 |
| routines with no caller in the package and not called by the review (R-50) | 143 |
| warnings, `except` clauses, bare returns, guarded imports | 131 |
| `__repr__` and similar | 5 |
| option branches of routines whose main path was checked | 436, over 203 functions (18 with 5 – 11 lines, 185 with 1 – 4) |

Reached and checked in passes 10 – 11:

- All five optional utilisation metrics (`eta_norm_ray`, `eta_2D`, `eta_path_norm_ray`, `eta_path_norm_beta`, `eta_path_2D`) on demands, plain and staged combinations and envelopes, against exit fractions on the reviewer's contours: within 2 – 3 % (the resolution of the cloud); `eta_path_2D` is skipped with a warning when N changes along the path (O-44).
- The "domain not convex" verdict: in 3-D the hull of the slab is within 0.05 % of the reviewer's capacity, so no false acceptance; in 2-D it fires only with coarse clouds and only conservatively (R-52 addendum). The one-dimensional solver balances to 1 N (O-49). Triangle-meshed and one-column sections drop My (R-5 addendum).
- Capacity edges: empty contour with a warning outside the domain (O-50); `eta_demand` and the polar curvature return numbers outside the domain (R-52).
- Staged SLS operations `eps_override`, `bulk_eps` by linear statics, both signs (O-45; sign convention: R-44 addendum); SLS modulus keys in every slot form and the member-level stress of an unbonded tendon, through the library (O-54).
- Timeline: explicit casting datum equal to the automatic one, load between two open jacks refused, rheology switch (O-48); ACI reference modulus 4700√f'_c in the casting datum (O-52); the uncalled `coupled` driver option is not inert (R-50 addendum).
- Loader: prestress actions in all four forms and the double-count refusal (O-46); bulk pre-strain consumed by the integrator (O-55); a mutation sweep of 1120 corrupted documents and their follow-up through `gensec run` (R-51); explicit contour levels (R-53).
- Server and CLI: every HTTP end point and status code, `analyze --eta`, the short form `gensec file.yaml` (exit 2; recorded in pass 11, reported in pass 12 as R-57), `plot` on a missing file (R-49, R-27 addenda); 303 demands reported completely, ranked, counted (O-47); the timeline dump with declared rules and emission records (O-51).
- Library-only routines: compiled kernels equal their Python source (0.0); the batch strain-plane template equals `integrate` to 3·10⁻¹³ (O-53); `elastic_shortening_loss` 50.80 MPa against 50.45 by a gross-section hand formula (the routine uses the net concrete area; not a finding); every slot of every code object (R-50 addendum); deactivation of a tendon (R-39 addendum); neutral axis of a one-column section (O-56); figure branches (R-46 addendum).

**Pass 12 — coverage closure (100 %)**

Final measurement (suite + 180 probe scripts + their CLI subprocesses, coverage 7, contexts on): **12 336 of 12 353 statements executed (99.86 %); the other 17 (0.14 %) are proven unreachable; 0 unaccounted.** Per-module table, the 17 proofs and the per-probe case counts: `review/baseline/closure/CLOSURE.md`. Pass 12 added 731 recorded cases in 20 closure probes (`review/probes/c01 … c24`, records in `review/baseline/closure/*.json`; executed and missing lines per module in `closure/coverage_lines.json`; each case also switched the coverage context to `probe:case`, so the full data (683 MB, not shipped) maps every line to the cases that executed it); every case meets its expectation; 64 use fault injection (monkeypatched `linprog`, `ConvexHull`, Newton steps, ledger cells, `uvicorn.run`, …) to reach `except` blocks and internal guards that no input reaches. Cases that document a defect carry the finding number in their label and assert the defective behaviour as observed.

How each statement was closed:

| route | what the case checks |
|---|---|
| physics branch reached with a real input | a reference independent of the code: strip integration (scalar `_scan_chi` vs ref_M to < 0.5 %; cracking curvature; ultimate curvature within one scan step), hand sums (three-zone squash load = Σ A_z f_cd,z exactly; released force = −(σ_s − σ_c)A_s; total effective prestress action = Σ σ_p A_p), statics (Newton fall-backs integrate back to the demand within 1 kN / 1 kNm), dense-grid evaluation (extreme-fibre stresses on disjoint and holed regions with a Sargin law), symmetry (|M(+χ_y)| = |M(−χ_y)|) |
| refusal (`raise`) | one mutation of a working document or one call, the refusal message naming the key |
| option / fall-back branch | equality with the main path where one is defined (pre-strained section without `mat_indices` arrays, interval ages declared on the interval, explicit E_p equal to the material's) or the stated behaviour |
| `except`, defensive guards | fault injection; the label starts with `[fault]` |
| unreachable | written proof (CLOSURE.md); for two of them a case shows the earlier guard that stops the input (`materialize_view` refusals) |

Bulk pre-strain checked against physics (`probes/c06_bulk_prestrain_domain.py`, v16 section, reviewer's strip integration on mechanical strains): with ε_b = −5·10⁻⁴ the squash load is −3086.9 kN against −3159.3 (GenSec conservative, the known under-sampling near N_min) and the moments at N = −1000 / −1500 / −2000 kN are 287.52 / 314.71 / 272.90 kNm against 287.22 / 314.61 / 272.70 (≤ 0.1 % above the reference); at N = −2800 kN 153.66 against 155.50 (conservative).

New defects met while closing: R-54 (thin zones lose or gain area by whole fibres, silently), R-55 (limit-rounding: spurious points at the origin; S1), R-56 (cross-stage double count of a prestress action; S1), R-57 (documented CLI invocation fails), R-58 (library paths returning zero or a computed default), R-59 (malformed input → Python errors; `inspect` fails on the shipped example), R-60 (labels and branches that cannot say what they are written to say).

**Not reviewed** — no claim is made about these

- The browser front end (not in the snapshot; the author will rewrite it).
- Visual rendering only (layout, fonts, colour maps, legends, viewing angles): what each figure draws was read back from its artists, how it looks was not judged.
- Combinations of branches: statement coverage is complete, path coverage is not (two branches each checked do not prove their combination).
- Performance and memory (known items).
- What the code does not contain is listed in section 6 as future evolutions, not as a gap of the review.

### Known items, quantified (not findings)

- **`generate` under-samples cracked states.** On an unreinforced no-tension section 300×800 the N–M hull gives ±65 kNm at N = −500 kN where statics gives 174.8 kNm (ratio 0.37); `attained_moment` gives 159.5 (R-24). With reinforcement the hull is within 0.3 % of the reviewer's domain. The under-sampling is therefore not a few per cent on plain concrete: the hull is the uncracked kern.

### Discretisation error and its sign

| Source | Measured | Sign |
|---|---|---|
| Fibres (n_fibers_y 50 → 200), 300×500 section | M_Rd(N=0) 102.412 → 102.440 kNm vs oracle 102.440 (−0.03 % → 0.00 %) | refinement raises capacity: conservative |
| Hull points, `--n-points 50` (CLI default) | ECP Ex. 6.1 at N_Ed = 5000 kN: 2488.0 vs oracle 2586.0 kNm (**−3.8 %**); at n_points = 200: −0.15 % | conservative |
| Hull chord near the balanced point, n_points = 200 | 225.19 vs 226.50 kNm (−0.6 %) | conservative |
| Angular sampling (36 directions, hard-coded in `cli._run`) | section rotated 45°: capacity ratio min 0.973, max 1.006; rotated 30°: 0.998–1.002; unchanged at mesh size 7.5 mm | mostly conservative (−2.7 %) |
| Hull above the reference | ≤ +0.1 % on RC sections; +0.5 % on the prestressed slab at N = +400 kN (R-12) | unconservative, small |

`attained_moment` reproduces the oracle to ≤ 0.02 % on RC sections at n_fibers_y = 200.

## 3. Findings (sorted by severity)

| ID | Sev. | Finding | Confidence |
|---|---|---|---|
| R-3 | S1 | `code: aci318-19` runs to "ALL VERIFIED" on nominal strength: φ and the axial cap are never applied | [Certain — reproducer] |
| R-5 | S1 | `mesh_method: triangle`: the My component of every demand is dropped and the demand is verified on N–Mx only | [Certain — reproducer] |
| R-1 | S1 | A demand outside the domain is reported "verified" by envelopes, staged combinations and the summary block | [Certain — reproducer] |
| R-2 | S1 | `eta_norm` and `eta_norm_beta` of an exterior demand do not measure the exceedance (≈ 1.00 at 2 × capacity) | [Certain — reproducer] |
| R-4 | S1 | `code: ntc18` with a class concrete integrates with α_cc = 1.0 (f_cd +17.6 %) | [Certain — reproducer] |
| R-14 | S1 | SLS walk: after a `grout` event the prestress disappears from the concrete stresses and the reported state is not in equilibrium | [Certain — reproducer] |
| R-22 | S1 | SLS from YAML is always a linear uncracked analysis with unlimited concrete tension; a section past its cracking moment is reported "verified" with no flag | [Certain — reproducer] |
| R-21 | S1 | Retrofit: the prestress of a tendon declared pre-existing (`sigma_pe`) is absent from every state the checks read | [Certain — reproducer] |
| R-15 | S1 | Staged injection: the locked-in strain of every tendon grouted after another one is too large (earlier tendons counted twice) | [Certain — reproducer] |
| R-16 | S1 | Staged casting: the automatic datum of a new zone is computed with the code modulus, the SLS walk with the declared one; the new concrete is born stressed and the state does not balance | [Certain — reproducer] |
| R-18 | S1 | Between jacking and grouting the walk carries every tendon at σ_p0; the elastic shortening caused by later jacks is not applied to the stage demand | [Certain — reproducer] |
| R-7 | S1 | `eta_2D` / ray metrics assume the ray base is inside the domain: outside demand → η < 1, inside demand → η > 1 | [Certain — reproducer] |
| R-12 | S1 | The "attained moment" guard against hull-filled concavities never runs on the domains `gensec run` builds for grid-meshed sections | [Certain — reproducer] |
| R-11 | S1 | Steel with hardening reaches k·f_yd at the declared ultimate strain: +1.4 % over EN 1992-1-1 Fig. 3.8 for class C | [Certain — reproducer] |
| R-39 | S1 | `deactivate` of a loaded passive element lowers the external demand by the force the element carried | [Certain — command above] |
| R-38 | S1 | `gensec analyze` ignores the construction history: anchored combinations are decomposed without the history loads and without prestress | [Certain — command above] |
| R-37 | S1 | `api.contour_at_N` / `NMDiagram.slice_mx_my_at_N`: the Mx–My contour at an axial force is the hull of a ±5 % band of the cloud, up to +49 % outside the real contour | [Certain — command above] |
| R-55 | S1 | An element placed exactly at its strain limit is accepted as admissible and integrated as ruptured (σ = 0); on an eccentrically prestressed section this puts spurious points — the origin among them — into the resistance domain, and a load state the section cannot carry is verified | [Certain — command above] |
| R-56 | S1 | Staged combinations: a prestress action declared at one stage stays in the cumulative demand after a later stage gives the same bonded tendon its prestrain; the force is counted twice, the guard checks only the declaring stage, and the cancelling action by `ref` is refused | [Certain — command above] |
| R-19 | S2 | Staged injection: the sequence driver (ledger) gives an earlier-grouted tendon a larger elastic-shortening loss than if it had stayed unbonded | [Certain — reproducer] |
| R-20 | S2 | Interval losses: the creep-inducing concrete stress is E_cm·ε with ε taken from the nonlinear service law | [Certain — reproducer] |
| R-23 | S2 | The section state stored after an interval does not reproduce the loss the interval computed | [Certain — reproducer] |
| R-24 | S2 | `attained_moment` stops short of the ultimate state on an unreinforced no-tension section | [Certain — reproducer] |
| R-26 | S2 | Curvature sweeps are bounded by (ε_su − ε_cu)/depth: the ultimate point and the ductility are missing at N = 0, and the polar ductility reports the bound | [Certain — reproducer] |
| R-27 | S2 | `gensec analyze`: every cracked state is flagged as violating the strain limits, and the on-demand η of an interior demand is of the order of 10⁸ | [Certain — reproducer] |
| R-28 | S2 | A steel material used as a zone of a concrete section carries no tension in the resistance domain | [Certain — reproducer] |
| R-29 | S2 | The "ultimate" moment of the moment–curvature output is read one sample past the strain limit | [Certain — reproducer] |
| R-30 | S2 | EN 10025-2: S235 between 16 and 40 mm is given 215 MPa instead of 225 MPa; tensile strength at exactly 3 mm is taken from the thinner range | [Certain — reproducer] |
| R-17 | S3 | A failed anchored (timeline) combination is absent from every exported verdict; `all_verified` stays true and the exit code is 0 | [Certain — reproducer] |
| R-31 | S3 | Impossible geometry is accepted: a bar outside the concrete outline, a negative width; a YAML document that is not a mapping ends in a traceback | [Certain — reproducer] |
| R-32 | S3 | Tendons named in one `stress` event are jacked one after another in list order; simultaneity cannot be declared and the order is not reported | [Certain — reproducer] |
| R-33 | S3 | `mesh_size` and `mesh_method` are injected when omitted (10 mm, grid) | [Certain — reproducer] |
| R-6 | S3 | Mx–My contour at fixed N is empty for ordinary compression when ε_su is the class-C value; `eta_2D` silently becomes `None` | [Certain — reproducer] |
| R-8 | S3 | Rebar and tendon entries accept unknown keys; `eps_pe`, `bonded`, `embedded`, demand `N_kN` are defaulted in silence | [Certain — reproducer] |
| R-9 | S3 | Time-dependent losses run on undeclared EN 1992 defaults: RH = 70 %, cement N, relaxation class 2, χ = 0.8, relaxation reduction 0.8 | [Certain — reproducer] |
| R-10 | S3 | `type: tabulated` cannot be loaded from YAML (AttributeError) | [Certain — reproducer] |
| R-0 | S3 | Baseline is red beyond the known items (four stale validators) | [Certain — reproducer] |
| R-40 | S3 | `governing_point`: an anchor point with no result is skipped and the combination is declared verified | [Certain — command above] |
| R-46 | S3 | Three figures do not draw the computed numbers: polar ultimate curvature (filtered), M–χ surface (peak cut), utilisation chart (unsolved = zero bar) | [Certain — command above] |
| R-47 | S3 | Non-finite actions and empty checks are accepted: a staged combination with a NaN stage is verified; an empty envelope is verified | [Certain — commands above] |
| R-48 | S3 | `declared:` rules of a losses model: unknown quantity names are accepted, and declared `phi` and `E_c` have no effect | [Certain — command above] |
| R-49 | S3 | API: the polar plot always fails, the 3-D plot is refused on biaxial sections, anchored combinations have no row, the domain resolution is defaulted | [Certain — command above] |
| R-51 | S3 | Loader mutation sweep: unknown keys in timeline events are ignored, a history factor on a name that is no load is accepted, quoted booleans are truthy, NaN coordinates and a negative jacking stress load | [Certain — commands above] |
| R-52 | S3 | Numbers returned where no state exists: `eta_demand` gives η = 0 for a pure axial load beyond the capacity; the polar curvature is computed at axial forces outside the domain | [Certain — commands above] |
| R-54 | S3 | Material zones are assigned by fibre centroid: a thin zone is over- or under-represented by up to a whole row of fibres, and disappears without a message when it is thinner than half a row | [Certain — measurement above] |
| R-58 | S3 | Library paths that return zero or a computed default instead of refusing (pass 12) | [Certain — probes above] |
| R-59 | S3 | Malformed or degenerate input ends in an uncaught Python error instead of a message (pass 12) | [Certain — probes above] |
| R-13 | S4 | Documentation states values the code contradicts | [Certain — reproducer] |
| R-25 | S4 | Drying geometry of the bulk zone is the outline of the whole section, later-cast zones included | [Certain — reproducer] |
| R-34 | S4 | The timeline dump carries the jacking stress forward as the tendon's stress at every later step | [Certain — reproducer] |
| R-35 | S4 | The API rows carry no utilisation ratio: `eta_3D` and `eta_2D` are always null | [Certain — reproducer] |
| R-36 | S4 | Tabulated f_p0.1k of the strand classes is 2 – 3.5 % below the values producers quote for prEN 10138-3 | [Likely] |
| R-41 | S4 | `eta_norm` is not a utilisation ratio: 0.50 at zero load, 0 at the centre of the domain, non-monotonic along a load path | [Certain — command above] |
| R-42 | S4 | γ_P of EN 1992-1-1 hard-coded for every code | [Certain — command above] |
| R-43 | S4 | Ideal (transformed) section properties omit every tendon and every `embedded: false` element | [Certain — command above] |
| R-44 | S4 | `activate_bulk` "datum" is the *negated* substrate plane; the user reference does not say so | [Certain — commands above] |
| R-45 | S4 | Exports: N–My file labelled `Mx_kNm`, figures show net bar stress as σ, M–χ samples beyond failure unflagged | [Certain — commands above] |
| R-50 | S4 | Code no command reaches: physics helpers and normative defaults that are never exercised by the package | [Certain — commands above] |
| R-53 | S4 | Explicit axial levels for the contours (`n_levels_values`) are documented and read by the CLI, and refused by the loader | [Certain — command above] |
| R-57 | S4 | The documented invocation `gensec <file>.yaml --output-dir …` fails; the fallback written for it is unreachable | [Certain — command above] |
| R-60 | S4 | Labels and branches that cannot say what they are written to say (pass 12) | [Certain — probes above] |

### R-3 — `code: aci318-19` runs to "ALL VERIFIED" on nominal strength: φ and the axial cap are never applied
- **Severity:** S1
- **Location:** `materials/codes.py` — `ACI318Code.capacity_factor`, `ACI318Code.axial_cap` (never called); `cli.py` — `_run`; `solver/check.py` — `VerificationEngine`
- **Claim:** The two ACI hooks that "decline rather than return 1.0" have no caller anywhere in `src/` (`grep -rn "capacity_factor\|axial_cap\|capacity_envelope" src/gensec` → only `codes.py` and a doctest comment), so an ACI model is verified against the unfactored interaction domain with no message.
- **Evidence:** ACI 318-19 §21.2.2 (φ = 0.90 tension-controlled, 0.65 tied compression-controlled), §22.4.2.1 (P_n,max = 0.80 P_o). Hand calculation in `review/tests/test_R03_aci_nominal_strength.py`: beam 305×610, d = 559, As = 1530 mm², f'c = 28, fy = 420 → Mn = 330.8 kNm, φMn = 297.7 kNm; demand Mu = 315 kNm → Mu/φMn = 1.058, expected *not adequate*; obtained `verified: True`. Column Po = 6044.5 kN, φPn,max = 3143 kN; demand Pu = 4500 kN (1.43 × φPn,max) → obtained `verified: True`. The shipped `examples/example_aci318.yaml` prints `--> ALL VERIFIED` with no mention of φ (`PYTHONPATH=src .venv/bin/python -m gensec run examples/example_aci318.yaml --output-dir /tmp/out_aci`; `grep -i "phi\|nominal\|factor"` on stdout: no match).
- **Confidence:** [Certain — reproducer] `review/tests/test_R03_aci_nominal_strength.py` (2 tests fail)
- **Falsification:** show a run under `code: aci318-19` that either applies φ(ε_t) and the 0.80 P_o cap or refuses to issue a verdict.
- **Affected outputs:** every η, `verified` flag and N–M / Mx–My diagram of a model declared under ACI 318-19 (nominal exceeds design by 11 % in tension-controlled flexure (1/0.90) and by up to 92 % on the capped compression branch (1/(0.65·0.80))).

### R-5 — `mesh_method: triangle`: the My component of every demand is dropped and the demand is verified on N–Mx only
- **Severity:** S1
- **Location:** `cli.py` — `_run` (`is_biaxial = section.n_fibers_x > 1 and section.n_fibers_y > 1`); `geometry/geometry.py` — triangle mesher sets `n_fibers_x = n_fibers_y = -1`; `solver/check.py` — `DomainChecker._make_point`
- **Claim:** A triangulated section is classified uniaxial, only the N–Mx domain is built, and `_make_point` discards `My` of the demand without a message.
- **Evidence:** Statics bound for the 400×600 column with 8φ20 (written in the test docstring): |My| ≤ 519 kNm at any N. Demand N = −1000 kN, Mx = 0, My = 2000 kNm → expected not verified. Obtained (`PYTHONPATH=src .venv/bin/python -m gensec run review/probes/R_my_triangle.yaml --output-dir /tmp/out_r5`, stdout in `review/probes/R_my_triangle.stdout.txt`): `My_only  -1000.0  0.00  2000.00  0.3208  0.3716  OK`, `--> ALL VERIFIED`. The same section with the grid mesh gives `inside: False`.
- **Addendum (pass 10):** re-measured against the reviewer's biaxial contour (`probes/y04_triangle_mesh_biaxial.py`): demand (−800 kN, 0, My = +250 kNm), at 1.80 × the capacity, is verified with η 0.4241; (−800, −250, +100), at 1.30 ×, is verified with η 0.8224. The same holds for any section whose domain is 2-D: a one-column section built through the library returns `converged: True` from `solve_equilibrium` for a demand with My = 40 kNm and verifies it with the η of My = 0 (`probes/y07_true_uniaxial.py`).
- **Confidence:** [Certain — reproducer] `review/tests/test_R05_triangle_mesh_drops_my.py`
- **Falsification:** show that a triangulated section produces a 3-D domain, or that a demand with My ≠ 0 on a 2-D domain is refused.
- **Affected outputs:** all verdicts and η of biaxial demands on sections meshed with `triangle` (README: "constrained Delaunay triangulation"); N–My diagram and 3-D surface are not produced.

### R-1 — A demand outside the domain is reported "verified" by envelopes, staged combinations and the summary block
- **Severity:** S1
- **Location:** `solver/check.py` — `VerificationEngine.check_envelope`, `VerificationEngine._check_staged` (which also discards non-finite η through `np.isfinite`), `VerificationEngine._compute_etas`; `output/summary.py` — `compute_summary_stats`
- **Claim:** Envelope and staged verdicts, and the "ALL VERIFIED / Failed: N" block, are decided by `eta <= 1.0` on values already rounded to 4 decimals, and the exterior η (see R-2) is frequently 1.0000; an exterior demand is then counted as verified.
- **Evidence:** Reference: M_Rd(N = −1500 kN) = 180.73 kNm for the 300×500 section with 3φ16+3φ16 (independent oracle `review/oracles/ref_rc.py`, self-checked against the closed form `As·fyd·(d − 99/238·x)`, ratio 1.000000). Demand M = 216.88 kNm = 1.20·M_Rd. Expected: not verified, η ≈ 1.2. Obtained (`PYTHONPATH=src .venv/bin/python -m gensec run review/probes/R1_exterior.yaml --output-dir /tmp/out_r1`, stdout saved in `review/probes/R1_exterior.stdout.txt`): `Items: 1  Verified: 1  Failed: 0 … --> ALL VERIFIED`, envelope `ENV  1.0000  OUT  OK`, `verification_statistics.json`: `"all_verified": true`. Only the per-demand row says `FAIL`. On 24 exterior demands (1.05–2.0 × M_Rd, `review/probes/p04_eta_exterior.py`) 6 have a governing reported η of exactly 1.0000.
- **Confidence:** [Certain — reproducer] `review/tests/test_R01_exterior_eta.py` (4 tests fail: demand η, envelope, summary statistics, staged combination — the staged one returns `verified: True, inside: False, eta_governing: 1.0`)
- **Falsification:** show that `check_envelope` returns `verified: False` and `compute_summary_stats` returns `n_fail == 1` for `review/probes/R1_exterior.yaml`.
- **Affected outputs:** console summary blocks, `verification_statistics.json` (`all_verified`, `n_fail`), `verification_summary.json`, envelope and staged-combination `verified`, `eta_max`, `eta_governing`.

### R-2 — `eta_norm` and `eta_norm_beta` of an exterior demand do not measure the exceedance (≈ 1.00 at 2 × capacity)
- **Severity:** S1 (value understated; root cause of R-1)
- **Location:** `solver/check.py` — `DomainChecker.eta_norm`, `DomainChecker.eta_norm_beta`
- **Claim:** For a point outside the hull, `d_min = min_i |a_i·p + b_i|` is the distance to the nearest facet *plane* among all facets, not the distance to the hull; with hundreds of facets some plane always passes near the point, so the exterior η collapses to 1.000–1.02 whatever the exceedance.
- **Evidence:** The distance from an exterior point to a convex polytope is governed by the violated half-spaces (`max_i (a_i·p + b_i)` is a lower bound, exact when the projection falls on a facet). Expected for demands at 1.05 / 1.2 / 1.5 / 2.0 × M_Rd(N): η increasing, > 1.05. Obtained (`PYTHONPATH=src .venv/bin/python review/probes/p04_eta_exterior.py`, n_points=50): `eta_norm` in [1.0000, 1.0228], `eta_norm_beta` in [1.0000, 1.0115]; e.g. N = −2000 kN, M = 2.0·M_Rd → `eta_norm = 1.0079`; N = −1500 kN, M = 1.2·M_Rd → 1.0000. The documented reading ("η > 1: excess proportional to the penetration depth") does not hold.
- **Confidence:** [Certain — reproducer] `review/tests/test_R01_exterior_eta.py::test_exterior_demand_reports_eta_above_one`; `review/tests/test_R02_exterior_eta_monotone.py`
- **Falsification:** show that along a ray leaving the domain the reported η is non-decreasing and exceeds 1 by a quantity proportional to the distance to the hull.
- **Affected outputs:** every reported `eta_norm` / `eta_norm_beta` > 1 (demand tables, CSV/JSON, `eta_max`, ranking of failing demands, utilisation plot).

### R-4 — `code: ntc18` with a class concrete integrates with α_cc = 1.0 (f_cd +17.6 %)
- **Severity:** S1
- **Location:** `materials/ec2_properties.py` — `_ANNEXES`, `fben2.__init__`; `io_yaml.py` — `_construct_material` (`concrete_ec2_gen1`); `materials/codes.py` — `NTC18Code`
- **Claim:** `type: concrete_ec2_gen1` requires `NA`, whose only admissible values are `EC2` and `French` (both α_cc = 1.0); the loader accepts either under `code: ntc18` without cross-check, so the NTC 2018 design strength cannot be obtained on this route and the one produced is not NTC's.
- **Evidence:** NTC 2018 §4.1.2.1.1.1: f_cd = α_cc f_ck/γ_c with α_cc = 0.85, γ_c = 1.5 → C25/30: 14.17 MPa (clause quoted from the standard, not consulted online in this session). Obtained: `code=ntc18 NA=EC2: accepted, fcd=16.667 MPa, klt=1.0` and same for `NA=French` (`PYTHONPATH=src .venv/bin/python review/probes/p02_materials.py`). `NA: NTC` / `NA: Italian` are refused, so there is no declaration that yields 14.17.
- **Confidence:** [Certain — reproducer] `review/tests/test_R04_ntc_class_concrete.py` (2 tests fail)
- **Falsification:** show a `code: ntc18` + `concrete_ec2_gen1` + `class` input that the loader accepts and that yields f_cd = 0.85 f_ck/1.5, or show that the loader refuses the pair (`ntc18`, `NA ∈ {EC2, French}`).
- **Affected outputs:** f_cd and every capacity of NTC-declared models using class concretes (compression-governed capacities up to +17.6 %). Models using `concrete_ec2_gen1_custom` with `long_term_reduction_factor: 0.85` are not affected.

### R-14 — SLS walk: after a `grout` event the prestress disappears from the concrete stresses and the reported state is not in equilibrium
- **Severity:** S1
- **Location:** `solver/timeline.py` — `ConstructionTimeline._grout_stage` (emits the negated jacking action as the stage increment); `solver/sls.py` — `verify_sls_staged` (increment walk); `solver/timeline_run.py` — `run_sls`
- **Claim:** At a `grout` stage the SLS walk removes the equivalent prestress action from the section and activates the tendon with its locked-in strain, but nothing puts the tendon force back on the concrete: from that stage on the concrete carries the external demand only, and the stress field the checks read no longer balances the tendon force.
- **Evidence:** Closed form (statics): grouting changes no stress. Square 300×300, E = 30000 MPa, one centred tendon 1000 mm² jacked to 1000 MPa, external N = −1 kN → concrete −1001·10³/90000 = −11.12 MPa and tendon 1000 MPa before and after grouting. Obtained (`PYTHONPATH=src .venv/bin/python review/probes/p28_concentric_tendon.py`): point `jacked` concrete −11.122 MPa; point `grouted` concrete **−0.651 MPa**, tendon 989.9 MPa. On the shipped `examples/example_staged_injection.yaml` with an `sls` block at `transfer` (`review/probes/p27_sls_readback.py`): reported concrete range −7.02 … +4.61 MPa (the G1-only pattern, tension at the bottom), `concrete_compression` value 7.02 MPa, η = 0.29, passed; summation of the reported field gives internal N = +5446 kN against external −420 kN; the engine's own strain plane gives E·ε = −31.1 MPa at the bottom fibre, and the hand value is −29.4 MPa (P ≈ 5627 kN at e ≈ 400 mm plus G1) — above k₁·f_ck = 0.6·40 = 24 MPa, so the verdict is reversed. Tendons reported 1297 / 1349 / 1386 MPa against 1197.5 / 1254.5 / 1300.0 by hand (the last-jacked tendon cannot exceed its jacking stress).
- **Confidence:** [Certain — reproducer] `review/tests/test_R14_sls_after_grout.py` (2 tests fail; the pre-grout closed form passes)
- **Falsification:** show concrete −11.12 MPa and tendon 1000 MPa at the point `grouted` of the probe input.
- **Affected outputs:** every SLS concrete stress, decompression/tension check, rebar and tendon stress at any timeline point located after a `grout` event (post-tensioned bonded members). No shipped example combines `grout` with an `sls` block, which is why the suite cannot see it.

### R-22 — SLS from YAML is always a linear uncracked analysis with unlimited concrete tension; a section past its cracking moment is reported "verified" with no flag
- **Severity:** S1
- **Location:** `io_yaml.py` — `_parse_sls_moduli` (numbers only); `solver/sls.py` — `_as_material` (a number becomes `LinearElastic`); `materials/verification_limits.py` (no tensile limit, the uncracked-basis flag is gone)
- **Claim:** The engine solves a cracked equilibrium correctly when it is handed a cracking law, but the input file can only hand it a modulus; the resulting state carries concrete tension far above f_ctm, understates the reinforcement stress several times, and nothing reports it.
- **Evidence:** b = 300, h = 500, 4 ϕ 20 at d = 450, C30, N = 0, M = 100 kNm; M_cr = f_ctm·bh²/6 = 36 kNm. Reference: reviewer's integration of EN 1992-1-1 (3.14) with a brittle tension branch (`review/probes/q09_cracked_sls.py`): σ_c = −12.57 MPa, σ_s = 193.6 MPa, x = 131.5 mm (classical linear cracked section: 12.8 / 195.4 MPa). Obtained through `run_sls` with `moduli: {base: 32837}` (`review/probes/q10_cracked_sls_run.py`): concrete −7.66 … **+7.17 MPa**, rebars **34.7 MPa**, `steel_tension` η = 0.087, `verified = True`. Same result with a construction history and a declared rheology (`q11_cracked_sls_rheology.py`). With `ServiceConcrete` injected through the Python API the engine returns −12.574 MPa and 193.61 MPa (`q12_cracked_engine.py`, kept as oracle O-07).
- **Confidence:** [Certain — reproducer] `review/tests/test_R22_sls_cracking.py`
- **Falsification:** show an input file for which `gensec run` reports about 194 MPa in the bars of this section, or refuses/flags the uncracked state.
- **Affected outputs:** every SLS reinforcement stress, tendon stress increment and concrete compression of a section whose service moment exceeds the cracking moment — i.e. ordinary reinforced concrete at SLS.

- **Addendum (remediation):** the tension law each SLS check should declare (`none` / `brittle` with f_ct,eff, its source and its modulus, crack memory across stages, refusal when absent), the acceptance values (σ_s = 193.6 MPa with `brittle`, ≈ 195.4 MPa with `none`) and the reason tension stiffening (7.4.3) is not a fibre law: §7.4.1.

### R-21 — Retrofit: the prestress of a tendon declared pre-existing (`sigma_pe`) is absent from every state the checks read
- **Severity:** S1
- **Location:** `solver/timeline.py` — `ConstructionTimeline.resolve` / `compile_combination` (the `retrofit` event emits no stage and no `eps_override` for the pre-existing tendon); `solver/timeline_run.py` — `run_sls`, `run_timeline`
- **Claim:** The `retrofit` event feeds the declared `sigma_pe` and concrete plane to the sequence driver only (losses and `eps_init` of the new tendons); the stage states are built from the tendon's `eps_pe` on the section entry, so with `eps_pe: 0.0` the existing cable is a passive strand at 0 MPa, and the two declarations of the same quantity are not cross-checked.
- **Evidence:** Hand calculation in `review/probes/q06_retrofit.py` (300×300, E_c = 35220 MPa, existing centred tendon 1000 mm² at 1000 MPa, concrete plane consistent by statics; new identical tendon jacked to 1000 MPa against the section with P1 bonded): existing state concrete −11.24 MPa, P1 1000 MPa; after the jack concrete −21.8 MPa, P1 941.4 MPa. Obtained (`PYTHONPATH=src .venv/bin/python review/probes/q06_retrofit.py`): existing state concrete **0.000 MPa**, P1 **0.0 MPa**; after the jack concrete **−11.375 MPa**, P1 **0.0 MPa**. Declaring the concrete plane as 0 instead of −3.19·10⁻⁴ changes nothing in the output. ULS side (`review/probes/q07_retrofit_uls.py`): the driver does use P1 (941.38 MPa after the jack, `grout_eps_init['P1']` = 5.4472 ‰), but the internal force of the stage section at zero strain plane is 0.00 kN at `existing` and `jacked`, and 1122.12 kN (P2 alone) at `grouted`. With `eps_pe: 0.0054472` also written on P1's section entry the walk returns 999.3 / −11.36 MPa and 940.1 / −22.06 MPa (`review/probes/q08_retrofit_epspe.py`).
- **Confidence:** [Certain — reproducer] `review/tests/test_R21_retrofit_prestress.py` (3 tests fail)
- **Falsification:** show P1 at 1000 MPa in the SLS state at the point `existing` of the probe input.
- **Affected outputs:** all SLS stresses and all per-point ULS domains of a retrofit model whose existing tendons carry `eps_pe: 0.0` on the section entry (the value the shipped examples use for timeline-driven tendons): concrete compression understated by half in the probe, tendon stress check passed at 0 MPa.

### R-15 — Staged injection: the locked-in strain of every tendon grouted after another one is too large (earlier tendons counted twice)
- **Severity:** S1
- **Location:** `solver/timeline.py` — `ConstructionTimeline._reconcile_grout` (`eff_only`, `demand_after`); `solver/posttension.py` — `grout_selfconsistent`, `_bonded_state`
- **Claim:** When tendon k is grouted, the plane on which it is locked is solved on a section that already contains the earlier grouted tendons with their prestrain (`base_state`) under a demand to which the effective actions of those same tendons are added again (`demand_after`); the concrete strain at tendon k is overstated and so is its `eps_init`.
- **Evidence:** Linear staged hand calculation on the transformed section of `examples/example_staged_injection.yaml` (E_cm = 22000·4.8^0.3 = 35220 MPa, EN 1992-1-1 Table 3.1; `review/probes/p26_grout_hypotheses.py`): ε_init = σ_p0/E_p − ε_c(y_k) at its own grout = 6.860 / 7.113 / 7.306 ‰; final stresses 1197.5 / 1254.5 / 1300.0 MPa. Obtained (`review/probes/p21_timeline_resolution.py`): `grout_eps_init` = 6.862 / **7.385** / **7.778** ‰. The same hand model with the earlier tendons applied twice returns 6.860 / 7.3846 / 7.7783 ‰ (5 digits). `demand_after` passed at the three grouts (`review/probes/p25_grout_trace.py`): (−420, −640), (−2285.1, +199.3), (−4081.8, +914.0) kN, kNm — the true external demand is (−420, −640) at all three. Read-back in GenSec's own linear view of the fully bonded section under G1 (`review/probes/p29_eps_init_readback.py`): σ_p = 1190.6 / 1300.8 / **1385.8** MPa; P3, jacked last at 1300 MPa, enters every later domain and state with +6.6 %, P2 with +3.7 %.
- **Confidence:** [Certain — reproducer] `review/tests/test_R15_grout_eps_init.py` (P2, P3 fail; P1 passes). Effect on ULS capacity, measured on this example (`review/probes/q13_R15_uls.py`, sagging M_Rd at N = −420 kN with the top fibre at ε_cu2): 4512.2 kNm as shipped, 4509.2 kNm with the fix (+0.07 %; the tendons are on the hardening branch). The effect is on service states, not on this ultimate moment.
- **Falsification:** show the last-jacked tendon reading 1300 MPa in the bonded section under the external demand G1 alone.
- **Affected outputs:** tendon initial strain of every tendon grouted after another (`stress → grout → stress → grout`), hence tendon stress, decompression and the per-point resistance domains of staged-injection models. A single tendon, or tendons grouted together, are not affected.
- **Addendum (author's reply, same day):** the author confirms the double count and proposes `and j not in schedule` in the `eff_only` filter. Checked on a scratch copy of `src/` (`/tmp/fix`, reviewed tree untouched; `PYTHONPATH=/tmp/fix/src … review/probes/p21_timeline_resolution.py`, `p29_eps_init_readback.py`): `grout_eps_init` = 6.8616 / 7.1176 / 7.3144 ‰ (hand 6.860 / 7.113 / 7.306), read-back under G1 = 1195.9 / 1253.8 / 1300.0 MPa, `test_R15` passes. Two reservations on the proposed acceptance test: (1) the read-back must be done in the linear view the datum is reconciled in (`sls_view` with the datum moduli) — under the section's design law even the first tendon reads 1285 MPa, not 1300 (`review/probes/p24_readback_steps.py`); (2) with the fix the earlier tendons read 1195.9 / 1253.8 MPa against the ledger's `sigma_p_after` 1190.6 / 1250.6 MPa (0.45 % / 0.26 %): only the tendon being grouted closes to `grout_readback_rel`, so the test as worded ("every bonded tendon") still fails after the fix. The fix does not touch R-14.

### R-16 — Staged casting: the automatic datum of a new zone is computed with the code modulus, the SLS walk with the declared one; the new concrete is born stressed and the state does not balance
- **Severity:** S1 (sign depends on the declared modulus: topping stress +13 % for E = 30000, −18 % for E = 45000)
- **Location:** `solver/timeline.py` — `ConstructionTimeline._auto_datum`, `_datum_moduli`; `solver/sls.py` — `verify_sls_staged`
- **Claim:** `cast: {datum: auto}` stores the negated substrate plane computed with E_cm derived from f_ck through the declared code, while the SLS walk loads the substrate with `sls.moduli`; unless the two moduli coincide the zone activated at casting receives a stress at zero load, and the walk does not re-establish equilibrium.
- **Evidence:** Hand calculation written in `review/probes/p30_two_stage_composite.py` (precast 300×600 under −90 kNm, topping 300×200 cast stress-free, −120 kNm on the composite, E₂/E₁ = 2/3): topping top row −3.137 MPa, precast bottom row +9.014 MPa for any E₁. Obtained (`PYTHONPATH=src .venv/bin/python review/probes/p32_two_stage_moduli.py`): E₁ = 36283 (= E_cm of f_ck 45) → −3.1373 / +9.0161, resultant N = 0.000 kN, Mx = −210.000 kNm; E₁ = 30000 → topping **−3.5447** (ratio 1.130), resultant N = −18.9 kN, Mx = −215.9 kNm; E₁ = 45000 → topping **−2.5720** (ratio 0.820), N = +26.3 kN, Mx = −201.8 kNm (external: 0, −210). Stored datum χ = 4.5948·10⁻⁷ against the walk's substrate curvature 5.5556·10⁻⁷ (ratio 0.827 = 30000/36283); topping stress right after casting −0.22 … −0.41 MPa instead of 0 (`review/probes/p31_two_stage_diag.py`).
- **Confidence:** [Certain — reproducer] `review/tests/test_R16_cast_datum_modulus.py` (4 tests fail; the E_cm case passes and is kept as oracle O-04)
- **Falsification:** show the topping top stress −3.137 MPa and a balanced field for `moduli: {base: 30000, topping: 20000}`.
- **Affected outputs:** SLS stresses of every zone cast on a loaded substrate when `sls.moduli` differ from the code's E_cm (the shipped `section_trave_getto*.yaml` declare `base: 29962`); the precast stresses are not affected.

### R-18 — Between jacking and grouting the walk carries every tendon at σ_p0; the elastic shortening caused by later jacks is not applied to the stage demand
- **Severity:** S1 (prestress overstated; unconservative wherever prestress is favourable, conservative at transfer compression checks)
- **Location:** `solver/timeline.py` — `ConstructionTimeline._stress_stage` / `_grout_stage` (actions emitted at σ_p0, cancelled at σ_p0); the sequence result (`sigma_p_after`) is used only for `eps_init`
- **Claim:** A tendon jacked before another one loses stress when the later one is jacked (the sequence driver computes it), but the equivalent action in the stage demand stays at σ_p0·A_p until grouting, where the same σ_p0·A_p is cancelled and the tendon re-enters bonded at its reduced stress: the section sees a jump of prestress at a `grout` event, where nothing physical happens.
- **Evidence:** Staged-injection section with history `stress P1, stress P2, stress P3, point, grout all` (`PYTHONPATH=src .venv/bin/python review/probes/p33_related_sigma_after.py` and `p34_sigma_after_trace.py`): actions emitted −1950 / −1950 / −1950 kN (3 × 1300 MPa × 1500 mm² = 5850 kN) and +1950 × 3 at grout; `sigma_p_after` handed to the grout reconciliation 1191.95 / 1251.33 / 1300.00 MPa = 5615 kN. Prestress force at the point `jacked`: 5850 kN carried against 5615 kN (+4.2 %).
- **Stage engine (pass 3):** `run_sls` at the point `jacked` of that history (`review/probes/q05_R18_verdict.py`) carries external N = −6270.0 kN and reports concrete −31.46 MPa (bottom) / +4.82 MPa (top); hand with the actual tendon stresses: N = −6034.9 kN, −29.19 / +4.02 MPa.
- **Confidence:** [Certain — reproducer] `review/tests/test_R18_jacked_force.py`
- **Falsification:** show that the cumulative stage demand at `jacked` is G1 − 5615 kN.
- **Affected outputs:** ULS and SLS checks at any point located after two or more non-simultaneous `stress` events and before their `grout`; unbonded tendons that are never grouted keep σ_p0 for the whole history.

### R-7 — `eta_2D` / ray metrics assume the ray base is inside the domain: outside demand → η < 1, inside demand → η > 1
- **Severity:** S1 when `eta_2D` is the only enabled metric (S2 otherwise: a demand inside the domain is reported failed)
- **Location:** `solver/check.py` — `MxMyContour._ray_eta_2d`, `MxMyContour.eta_2D`, `DomainChecker._ray_eta` (same construction: `eta_norm_ray`, `eta_path_norm_ray`, `eta_path_2D` when the base point is outside)
- **Claim:** The ray takes the smallest positive crossing of *any* facet line from the base; when the base (the moment origin for `eta_2D`) lies outside the contour, that crossing is not the exit of the domain.
- **Evidence:** Reference (independent oracle): section 300×500, As = 3000 mm² at y = 40 only; at N = −2930.8 kN (0.90 N_min) admissible Mx ∈ [170.4, 295.7] kNm. Expected: Mx = 85.2 kNm not verified; Mx = 233.1 kNm verified. Obtained (`PYTHONPATH=src .venv/bin/python review/probes/p13_eta2d_origin_outside.py`): flags `eta_norm: false, eta_norm_beta: false, eta_2D: true` → `OUT0 … inside: False, verified: True, eta_2D: 0.6848`; default flags + `eta_2D` → `IN0 … inside: True, verified: False, eta_2D: 1.8731`.
- **Confidence:** [Certain — reproducer] `review/tests/test_R07_eta2d_origin_outside.py` (2 tests fail). For `eta_path_norm_ray` with an exterior base: [Certain — `PYTHONPATH=src .venv/bin/python review/probes/v01_checker_geometry.py`]: base outside, target inside → 53509.56 (exact exit ratio 0.556); both outside with the segment crossing the domain → 107019.13 (exact 1.111). `eta_path_norm_beta` returns 1.25 and 1.11 on the same cases.
- **Falsification:** show `verified: False` for `OUT` with `eta_2D` alone, and `eta_2D ≤ 1` for `IN`.
- **Affected outputs:** `eta_2D`, `eta_path_2D`, `eta_norm_ray`, `eta_path_norm_ray` and the verdicts derived from them, for sections with asymmetric reinforcement (or prestress) at axial forces where M = 0 is not attainable.

### R-12 — The "attained moment" guard against hull-filled concavities never runs on the domains `gensec run` builds for grid-meshed sections
- **Severity:** S1 (measured overstatement 0.4–0.5 % on the shipped prestressed slab; no bound in general)
- **Location:** `solver/check.py` — `VerificationEngine._attained_check` (`if dom.ndim != 2 … return None`); `cli.py` — `_run` (3-D domain whenever `n_fibers_x > 1 and n_fibers_y > 1`, i.e. every grid mesh, since `n_fibers_x: 1` means "isotropic")
- **Claim:** The non-convexity verdict exists for 2-D domains only, and the CLI produces a 2-D domain only for triangle meshes (R-5); for all other sections a demand inside the convex hull is verified even where no admissible state attains it.
- **Evidence:** Independent oracle on `examples/example_strand_only_slab.yaml`: largest attainable sagging moment at N = +400 kN is 126.66 kNm (GenSec `attained_moment`: 126.54); the hull gives 127.30 kNm. Demands at 1.002 and 1.004 × 126.66 kNm are reported `verified` at N = 300 and 400 kN, for n_points = 50 and 200 (command block in the session; reproducer below). The project's own text (convexity.py) names brittle tension branches and bonded prestrained tendons as sources of larger concavities ("smallest real concavity measured is 1.87 %"); I could not build a larger one that the sampler actually reaches, so the size beyond 0.5 % is [Likely].
- **Addendum (pass 9):** the project's own diagnostic, `NMDiagram.measure_concavity`, returns `max_excess_frac = 0.000`, `flagged = False` on this slab (`probes/x01_uncalled_physics.py`); see R-50.
- **Confidence:** [Certain — reproducer] `review/tests/test_R12_hull_fills_concavity_3d.py` for the 0.4 % case; [Likely] for larger overstatements — confirm by running the project's own 2-D concavity cases (AUD-D-2 / AUD-D-4 inputs, not shipped) on a grid mesh.
- **Falsification:** show `verified: False` for the test demand on the 3-D domain, or that the true domain contains (400 kN, −127.16 kNm).
- **Affected outputs:** `verified`, η of every biaxial-mesh model whose true domain is not convex (prestressed sections, laws with a brittle or softening branch).

### R-11 — Steel with hardening reaches k·f_yd at the declared ultimate strain: +1.4 % over EN 1992-1-1 Fig. 3.8 for class C
- **Severity:** S1 (small: ≈ 0.1·(k − 1) on the steel stress at ultimate)
- **Location:** `materials/steel.py` — `Steel` (`ftd = k_hardening * fyd` reached at `eps_su`); `docs/theory/constitutive_laws.rst`, `examples/yaml_reference_example.yaml` (`k_hardening: … # ft/fy ratio`, `eps_su: 0.075`)
- **Claim:** The law has no ε_uk: the inclined branch is drawn to (ε_su, k·f_yd), whereas EN 1992-1-1 3.2.7(2)a draws it to (ε_uk, k·f_yk/γ_s) and cuts it at ε_ud = 0.9 ε_uk; a user who declares k as documented ("f_t/f_y ratio") and ε_su = ε_ud gets a stress above the code's.
- **Evidence:** EN 1992-1-1 Fig. 3.8, class C (k = 1.15, ε_uk = 7.5 %): σ(ε_ud) = 391.30·[1 + 0.15·(0.0675 − 0.0019565)/(0.075 − 0.0019565)] = 443.97 MPa. Obtained under `code: ec2`: `Steel(... k_hardening=1.15, eps_su=0.0675).stress(0.0675) = 450.0` MPa (+1.36 %). The reference example declares `eps_su: 0.075` (= ε_uk, not ε_ud) under `code: ec2`; `yaml_reference.rst` still documents "(default 0.01)" / "(default 1.0)" for keys that are now mandatory.
- **Confidence:** [Certain — reproducer] `review/tests/test_R11_steel_hardening_ec2.py`
- **Falsification:** show a documented mapping from (k, ε_uk, ε_ud) to (`k_hardening`, `eps_su`) that reproduces Fig. 3.8, or a law parameter for ε_uk.
- **Affected outputs:** capacities of sections whose steel is declared with `k_hardening > 1` (tension-controlled bending: up to ≈ +1.4 % for class C, ≈ +0.8 % for class B; more for structural steels with f_u/f_y ≈ 1.35).

### R-39 — `deactivate` of a loaded passive element lowers the external demand by the force the element carried
- **Severity:** S1
- **Location:** `solver/section_state.py` — `deactivation_actions`, `released_force_action`; consumer `StagedDomainManager`
- **Claim:** When an element is deactivated the engine adds to the cumulative demand the action `−F_element`. For a bar that carried compression this is a *tensile* increment: the external load of the following stages is reduced by the force the bar held, whereas statics requires the opposite — the external load is unchanged and the remaining section takes the bar's share. When the stage equilibrium does not converge the release is silently zero.
- **Evidence:** 300×300 column, f_cd = 22.67 MPa, 4 φ 20; G = −900 kN, bars removed, then Q (`PYTHONPATH=src .venv/bin/python review/probes/v06_deactivation_uls.py`):

  | external N at the end | reported resultant | stage `bars_removed` increment | verdict |
  |---|---|---|---|
  | −1200 kN | −1100.36 | +99.64 kN | verified |
  | −1650 kN | −1550.36 | +99.64 kN | verified |
  | −2100 kN | −2000.36 | +99.64 kN | **verified, η = 0.9824** |

  Plain-concrete capacity by hand: 22.67·(90000 − 1256.6) = 2011.5 kN < 2100 kN → the last case does not verify. SLS refuses deactivation loudly (correct).
- **Addendum (pass 11, tendon):** deactivating a bonded tendon (700 mm², ε_pe = 5·10⁻³, y = 100) after G = (−300 kN, −60 kNm) on the 300×500 section (`PYTHONPATH=src .venv/bin/python review/probes/z06_tendon_deactivation.py`): the stage increment is (−630.5 kN, +94.58 kNm) and the resultant (−930.5 kN, +34.58 kNm). That is the reading "the tendon leaves the resistance but stays anchored and keeps pulling" (an external tendon); with `section_ops: {deactivate: [T1], release: false}` the resultant is (−300, −60), the reading "the tendon is cut". Both are defensible for a tendon; the default is the first, and the key `release` that selects between them is not in `docs/user_guide/yaml_reference.rst` (only in a docstring of `io_yaml.py`). For a passive bar the default has no physical reading (the bar cannot keep pushing once removed), which is what this finding reports.
- **Confidence:** [Certain — command above] for the numbers; [Likely] that no reading of "release" makes +99.64 kN an external action (if the bar is cut and its force is carried elsewhere, the declaration should say where).
- **Falsification:** resultant −2100 kN and a failed verdict in the third case.
- **Affected outputs:** staged combinations with `section_ops: deactivate` (demolition, bar cutting, strand removal): cumulative demand, η, verdict.

### R-38 — `gensec analyze` ignores the construction history: anchored combinations are decomposed without the history loads and without prestress
- **Severity:** S1
- **Location:** `cli.py` — `_analyze`
- **Claim:** `_analyze` resolves a combination from its `components` only. For a combination anchored to the timeline (`at:`, `history_factors`, `gamma_P`) the history loads and the prestress action are dropped, with no message; the force decomposition, strain plane and stresses printed are those of another load case.
- **Evidence:** `PYTHONPATH=src .venv/bin/python -m gensec analyze examples/example_staged_cracking.yaml` (stdout kept in `probes/v04_analyze_staged_cracking.stdout.txt`): `ULS_composite (N=0.0 kN, Mx=-390.00 kNm)`. Declared: `history_factors {G1: 1.35, G2: 1.35}` + `1.5·Q` with G1 = (−300 kN, −220 kNm), G2 = (0, −180), Q = (0, −260): by hand N = −405 kN, Mx = −930 kNm. The analysed moment is 42 % of the declared one. `SLS_char` likewise: −260 kNm instead of −300 kN / −660 kNm.
- **Confidence:** [Certain — command above]
- **Falsification:** the `analyze` header of `ULS_composite` showing N = −405 kN.
- **Affected outputs:** everything `gensec analyze` prints or exports for anchored combinations (`analysis.json/csv`).

### R-37 — `api.contour_at_N` / `NMDiagram.slice_mx_my_at_N`: the Mx–My contour at an axial force is the hull of a ±5 % band of the cloud, up to +49 % outside the real contour
- **Severity:** S1
- **Location:** `solver/capacity.py` — `NMDiagram.slice_mx_my_at_N`; `api.py` — `contour_at_N` (the HTTP end point that serves the interaction contour)
- **Claim:** The slice keeps every cloud point with |N − N_target| ≤ max(10 kN, 5 % of the N range) and returns the convex hull of their (Mx, My). Where capacity varies with N the hull takes the largest moment of the band, not the moment at N_target. `NMDiagram.generate_mx_my` (the contour of the CLI run) does not have the defect.
- **Evidence:** 300×500, 8 bars, ε_ud = 10 ‰; reference = reviewer's own biaxial strip integration (`oracles/ref_rc.py`), radius ratio slice/reference over 24 directions (`PYTHONPATH=src .venv/bin/python review/probes/v03_slice_eta_demand.py`, band ±203 kN):

  | N [kN] | −600 | −1500 | −2400 | −2700 | +600 |
  |---|---|---|---|---|---|
  | min / max ratio | 1.008 / 1.029 | 1.047 / 1.069 | 1.107 / 1.236 | 1.382 / 1.568 | 1.379 / 1.522 |
  | mean | 1.017 | 1.055 | 1.164 | 1.491 | 1.478 |

  On the same cloud `NMDiagram.eta_demand` returns 0.499 / 0.948 / 1.048 / 1.996 for demands at 0.50 / 0.95 / 1.05 / 2.00 of the reference radius: the cloud is right, the slice is wrong. Test `test_R37_R40_pass6.py::test_R37_*`.
- **Confidence:** [Certain — command above]
- **Falsification:** a slice whose radius stays ≤ 1.02 × reference at N = −2400 kN.
- **Affected outputs:** every contour served by `api.contour_at_N` (front end); not the CLI `mx_my_N*.csv/json`.

### R-55 — An element placed exactly at its strain limit is accepted as admissible and integrated as ruptured (σ = 0); on an eccentrically prestressed section this puts spurious points — the origin among them — into the resistance domain, and a load state the section cannot carry is verified
- **Severity:** S1
- **Location:** `solver/integrator.py` — `FiberSolver.admissible_batch` (`ADMISSIBILITY_REL = 1e-9`: a strain up to `eps_max·(1 + 1e-9) + 1e-15` is admissible); `materials/steel.py` — the steel / strand laws return σ = 0 for `eps > eps_su` strictly; `solver/capacity.py` — `NMDiagram.generate_biaxial` / `_extra_planes` (pivot planes that put an element exactly at its limit)
- **Claim:** the two tests of "is this strain allowed" disagree by the admissibility tolerance. The pivot templates place a bar or a strand exactly at its limit strain; rounding puts part of them just above it; the plane is kept (admissible) and the element is integrated at zero stress. The cloud then holds resultants that miss that element's whole force.
- **Evidence** (`PYTHONPATH=src .venv/bin/python review/probes/c12_limit_rounding.py`; cloud captured at `_integrate_chunked` inside `generate_biaxial`, 36 × 40):

  | section | planes | kept with an element above `eps_max` | exact (0,0,0) points | of those, outside the hull of the other points |
  |---|---|---|---|---|
  | s03 RC 300×500, 4 φ20 | 12 880 | 819 | 180 | 0 |
  | v16 reinforced | 13 896 | 1 322 | 180 | 0 |
  | 300×300, centric strand, ε_pe = 0.006 | 13 320 | 0 | 0 | 0 |
  | 300×300, strand at y = 40, ε_pe = 0.006 | 13 320 | 839 | 729 | 835 (up to 7.1 kN / kNm) |

  On the eccentric case the strand reaches ε_tot = 0.0315 = ε_ud while the whole concrete is in tension (σ = 0): the plane integrates to exactly (0, 0, 0). The strand's stress at 0.03150000000000001 is 1588.99 MPa and 0 at 0.0316; the planes sit at the rounding step above `eps_max`.

  Demands on that section (`gensec run` call sequence, `gs.verify`), against a direct equilibrium solve checked with `admissible_batch`:

  | demand (N kN, Mx kNm) | GenSec | direct solve |
  |---|---|---|
  | (0, 0) | inside, **verified**, η_norm 1.0, η_β 0.0 | not admissible (solved plane: concrete strain −1.30) |
  | (−200, 0) | verified, 0.93 | admissible |
  | (−200, −50) | verified, 0.45 | admissible |
  | (−200, +50) | not verified, 1.003 | not admissible |

  The section is crushed by its own prestress when no external load acts (elastic estimate: bottom fibre −41.6 MPa against f_cd = 26.7 MPa); the attained moment at N = 0 is −6.1 … −233 kNm, so the origin lies outside the true domain. With the strand law evaluated at min(ε, ε_max) on a copy of the material, the zero points vanish and the origin is outside the corrected hull.
- **Consequence:** a transfer-type check (prestress alone, or small external load) on an over-prestressed or strongly eccentric section is verified. On reinforced sections without prestress the dropped-bar points stay inside the hull of the others in the two cases measured, so the domain is not changed there.
- **Confidence:** [Certain — command above] for the mechanism and the two sections; [Likely] that any section whose true domain excludes the origin is affected in the same way, because the zero points arise whenever every tension element sits at its limit while the bulk carries nothing.
- **Falsification:** no kept plane with an element strain strictly above `eps_max`; or the zero demand on the y = 40 section reported outside.
- **Affected outputs:** `gensec run` verdicts, `eta_norm`, `eta_norm_beta`, staged and timeline checks that read the same cloud, N–M plots of prestressed sections.
- **Note on the related `eta_demand` result** (`probes/c11_capacity.py`): on the same section at N = −200 kN the Mx–My contour (−214.4 … −1.1 kNm) excludes the origin; `eta_demand` takes the nearest face plane along the ray and returns η = 36 for Mx = −50 kNm and 108 for −150 kNm (both admissible by direct solve; conservative) and 0.36 for −0.5 kNm. `eta_demand` has no caller in the package (R-50).
- **Related (pass 12, `probes/c05_check_analysis_run.py`):** on a domain that excludes the origin (synthetic shift), `DomainChecker.eta_norm_beta(0, 0, 0)` returns 0.0 although (0, 0, 0) is outside the hull — the same blind spot reached by a different route.

### R-56 — Staged combinations: a prestress action declared at one stage stays in the cumulative demand after a later stage gives the same bonded tendon its prestrain; the force is counted twice, the guard checks only the declaring stage, and the cancelling action by `ref` is refused
- **Severity:** S1
- **Location:** `io_yaml.py` — `_refuse_prestress_counted_twice` (replays the stage state and compares it with the actions declared **at** that stage only); the staged demand walk accumulates stage increments
- **Claim:** in a raw staged combination (no timeline), stage *a* applies the jacking force of P1 as an action (P1 has no prestrain yet: allowed), stage *b* sets P1's prestrain with `eps_override` (grouting). The stage-*a* action remains in the cumulative demand at stage *b* while P1 now carries the same force as a section element. The guard does not see it, because it compares each stage's `eps_override` with the actions of that stage only. The natural correction — a cancelling action `{ref: P1, P_kN: −1300}` at stage *b* — is refused by the same guard ("would be counted twice"); only an action located by `x`/`y` can cancel it. The timeline compiler does this cancellation itself (ledger `cancel`); raw staged input does not.
- **Evidence** (`PYTHONPATH=src .venv/bin/python review/probes/c17_staged_double_count.py`; 300×300 C40, strand P1, Ap = 1000 mm², through `gensec run`):

  | case | stage *b* cumulative demand | η_norm / η_β at *b* | verified |
  |---|---|---|---|
  | centric, A: action at *a*, ε_override 0.005 at *b* (accepted) | N = −1301 kN | 0.695 / 0.753 | yes |
  | centric, B: A + cancelling action by `ref` | refused | — | — |
  | centric, C: A + cancelling action by `x`/`y` | N = −1 kN | 0.0675 / 0.0008 | yes |
  | centric, R: physical state (no action, ε_override 0.005) | N = −1 kN | 0.0675 / 0.0008 | yes |
  | strand at y = 60, G = (−1, −60), A | N = −586 kN, Mx = −7.35 kNm | 0.377 / 0.482 | yes |
  | strand at y = 60, G = (−1, −60), R | N = −1 kN, Mx = −60 kNm | 0.390 / 0.571 | yes |
  | strand at y = 60, G = (−1, +60), A / R | N = −586 kN, Mx = 112.65 / N = −1, Mx = 60 | A 1.008 / 1.005; R 1.003 / 1.004 | no / no |

  With the eccentric strand the double count lowers η_β from 0.571 to 0.482 (−16 %): unconservative. With the centric strand it raises η ten-fold: conservative.
- **Confidence:** [Certain — command above]
- **Falsification:** the accepted case A refused (or the earlier action cancelled automatically at the stage that sets the prestrain), and B accepted.
- **Affected outputs:** staged combinations of `gensec run` that model stressing and grouting by hand.

### R-19 — Staged injection: the sequence driver (ledger) gives an earlier-grouted tendon a larger elastic-shortening loss than if it had stayed unbonded
- **Severity:** S2 (loss overstated by about 5 % of the elastic-shortening loss; the ledger is a record, the section state is not affected once R-15 is fixed)
- **Location:** `solver/posttension.py` — `solve_posttension_sequence` with a `bonded_before` schedule; `solver/timeline.py` — `_reconcile_grout`, `_record_driver`
- **Claim:** Bonding an earlier tendon can only stiffen the section a later jack pulls against, so its loss is bounded above by the all-unbonded value; the driver's `sigma_p_after` falls below that bound.
- **Evidence:** Linear transformed-section hand calculation, `PYTHONPATH=src .venv/bin/python review/probes/p35_step_losses.py`: final P1 / P2 with earlier tendons bonded 1197.45 / 1254.54 MPa, with earlier tendons absent from the stiffness 1191.95 / 1251.33 MPa (GenSec's own driver returns exactly 1191.95 / 1251.33 on the history `stress ×3, grout all`, `review/probes/p34_sigma_after_trace.py`). Driver on the staged-injection history: **1190.64 / 1250.56 MPa**, below the lower bound. GenSec's bonded view with the author's fix of R-15 applied on a scratch copy: 1195.94 / 1253.75 MPa, inside the hand range (1195.7 … 1198.6 for P1, depending on whether bonded steel displaces concrete).
- **Cause (traced):** in `_run_sequence` a tendon scheduled in `bonded_before` joins the resisting view with `eps_init_map[t] = -plane`, i.e. at zero total strain instead of σ_p/E_p − plane. A later jack then puts it at negative strain, where a strand declared `works_in_compression: false` has no stiffness; what remains is the displaced concrete (−E_c·A_p). Hand model with bonded tendon = hole only: 1243.41 | 1190.64 / 1250.56 MPa, the driver's values to 0.01 MPa (`review/probes/p36_driver_hypothesis.py`). Same example with only `works_in_compression: true` in an input copy: the driver returns 1245.93 | 1197.45 / 1254.54 MPa, the physical hand values to 0.01 MPa (`review/probes/p37_driver_wic.py`).
- **Confidence:** [Certain — reproducer] `review/tests/test_R19_driver_bonded_stiffness.py`
- **Falsification:** show a linear staged calculation in which bonding P1 before jacking P2 increases P1's loss.
- **Affected outputs:** the prestress ledger and any reported elastic-shortening loss for tendons grouted before later jacks; the acceptance test "earlier tendon reads back the driver's `sigma_p_after`" (fails by 0.45 % / 0.26 % after the R-15 fix, and the driver is the side that is off). Any strand with `works_in_compression: false`, which the shipped examples declare.

### R-20 — Interval losses: the creep-inducing concrete stress is E_cm·ε with ε taken from the nonlinear service law
- **Severity:** S2 (loss overstated by 1.2 % in the probe; grows with the stress level)
- **Location:** `solver/losses.py` — `compute_interval_losses` (`sigma_c_tendon`, `sigma_zone0`)
- **Claim:** With a declared rheology the state before the interval is solved with the EN 1992-1-1 (3.14) law, and the stress that drives creep is then recovered as E_cm times that strain, which is larger than the stress the section actually carries.
- **Evidence:** Statics: σ_c,QP = −(1300·10³ + 10³)/(90000 − 1000) = −14.618 MPa. Obtained (`PYTHONPATH=src .venv/bin/python review/probes/q04_interval_hand.py`): `sigma_c_tendon` = **−14.907 MPa** (= 35220 MPa × 4.2326·10⁻⁴, the strain of the (3.14) law at 14.6 MPa; `q03_interval_moduli.py`). Loss over 10000 days: hand, eq. (5.46), 184.93 MPa; GenSec 187.17 MPa; (5.46) fed with GenSec's σ_c gives 187.17 MPa. Everything else matches the hand calculation: φ = 1.5941, ε_cs = 245.5·10⁻⁶, relaxation 34.21 MPa, and the increments are in equilibrium (187.17 kN on both sides).
- **Sign:** on the two-zone case of `review/probes/q23_interval_composite_hand.py` the same recovery gives a stress *below* the statical one (−7.69 MPa against −7.78 MPa at the reference fibre, stress increments 1.4 % low), so the error is not conservative in general.
- **Addendum (pass 9):** the same stress is used to date a load applied between two intervals. Case of O-10 without relaxation, interval 100 d, then Q = −200 kN at 128 d, then 9900 d (`PYTHONPATH=src .venv/bin/python review/probes/x06_load_between_intervals.py`), against the reviewer's step-by-step solution (general method): without Q the two intervals give 94.87 + 62.96 MPa against 94.77 + 62.92 (the dating and the superposition are right). With Q the second interval gives 76.81 against 75.32 MPa: the part due to Q is 13.85 against 12.40 MPa (+11.7 %), because the concrete stress step attributed to Q is −2.349 MPa where statics gives −2.116 (more than Q/A_c,net = −2.247, i.e. more than the whole load).
- **Confidence:** [Certain — reproducer] `review/tests/test_R20_interval_sigma_c.py` (2 tests fail, 2 oracle tests pass)
- **Falsification:** show `sigma_c_tendon` = −14.62 MPa for the probe input.
- **Affected outputs:** creep part of every interval loss when a rheology is declared; conservative for prestress-favourable checks.

### R-23 — The section state stored after an interval does not reproduce the loss the interval computed
- **Severity:** S2 (prestress understated by a further 13 MPa in the probe, 7 % of the time-dependent loss)
- **Location:** `solver/losses.py` — `compute_interval_losses` (what is emitted as `eps_override` and `bulk_plane_delta`); `solver/timeline.py` — `_losses_stage`
- **Claim:** The interval solves the age-adjusted problem (χ = 0.8) and reports it in the trace, but hands the stage state only the free strain of the concrete, φ·σ₀/E + ε_cs, and the intrinsic relaxation of the tendon; every later solve re-equilibrates that imposed strain with the instantaneous modulus, so the creep relief of the stress *change* (χ·φ·Δσ/E) is lost and the tendon ends lower than the trace says.
- **Evidence:** Concentric case of R-20 (300×300, tendon 1000 mm², 1300 MPa, 10000 days). Trace: Δσ_p = −187.17 MPa → 1112.83 MPa, equal to eq. (5.46). Stored ops: tendon `eps_override` 7.08992 ‰ → 6.91447 ‰ (−34.21 MPa, relaxation only), `bulk_plane_delta` = 9.2023·10⁻⁴ (= φ·σ₀/E + ε_cs). Elastic re-solve of that state by hand: 1300 − (195000·9.2023·10⁻⁴ + 34.21)/(1 + (195000/35220)·1000/89000) = 1098.86 MPa. Obtained from the materialised state at the point after the interval, linear view, external demand (`PYTHONPATH=src .venv/bin/python review/probes/q21_interval_state.py`): **1099.87 MPa**; at the point before the interval the same read-back gives 1300.00 MPa.
- **Confidence:** [Certain — reproducer] `review/tests/test_R23_state_after_interval.py`
- **Falsification:** show the tendon at 1112.83 MPa in the stage state after the interval.
- **Affected outputs:** tendon prestrain and concrete datum of every state after an `interval`, hence the per-point domains and stresses of long-term points; conservative where prestress is favourable.

### R-24 — `attained_moment` stops short of the ultimate state on an unreinforced no-tension section
- **Severity:** S2 (5 – 9 % low; plain concrete only)
- **Location:** `solver/capacity.py` — `NMDiagram.attained_moment`, `_chi_max_for_direction`
- **Claim:** The curvature sweep is bounded by (largest admissible tensile strain − ε_cu)/depth; with no steel there is no tensile strain limit to open the section, the neutral axis cannot move inside it far enough, and the state with ε_cu2 at the compressed face is never reached, whatever `n_chi`.
- **Evidence:** Statics, 300×800, f_cd = 17 MPa, parabola-rectangle block 0.8095·f_cd·b·x at 0.416·x: N = −500 kN → x = 121 mm, M = 174.8 kNm. Obtained (`PYTHONPATH=src .venv/bin/python review/probes/q32_attained_plain.py`): 159.5 kNm with `n_chi` = 200 and 2000 (ratio 0.912); N = −200 / −1000 / −2000 kN: ratios 0.926 / 0.920 / 0.955. The reviewer's brute-force domain gives 174.3 kNm (`q30_staged_uls.py`). With 4 ϕ 20 in the section the same routine matches the brute-force domain within 0.3 % (`q33_staged_uls_reinforced.py`).
- **Confidence:** [Certain — reproducer] `review/tests/test_R24_attained_plain_concrete.py`
- **Falsification:** show 174.8 kNm at N = −500 kN.
- **Affected outputs:** `eta_2D` / attained checks of unreinforced sections and zones; conservative. (The N–M *hull* of the same section is far lower still, ±65 kNm at N = −500 kN: that is the known under-sampling item and is not reported.)

### R-26 — Curvature sweeps are bounded by (ε_su − ε_cu)/depth: the ultimate point and the ductility are missing at N = 0, and the polar ductility reports the bound
- **Severity:** S2
- **Location:** `solver/capacity.py` — `NMDiagram._chi_max_for_direction`, `generate_moment_curvature`, `generate_polar_curvature`
- **Claim:** The largest curvature swept assumes the steel strain limit at the extreme fibre; with the reinforcement at its real depth the section reaches its ultimate state at a larger curvature, which is never visited.
- **Evidence:** 300×500, 4 ϕ 20 at d = 450, f_cd = 17, f_yd = 391.3, ε_su = 10 ‰, N = 0. Hand: T = 491.7 kN → x = 119.1 mm, ε_s = 9.72 ‰ < 10 ‰, χ_u = 3.5·10⁻³/119.1 = 2.939·10⁻⁵ mm⁻¹, χ_y = 7.355·10⁻⁶ (reviewer's integration), ductility 4.00. Obtained (`PYTHONPATH=src .venv/bin/python review/probes/s04_mc_ultimate.py`): sweep ends at 2.711·10⁻⁵ = (0.010 + 0.0035)/500; `ultimate_chi_neg = None`, `ductility = None`; `generate_polar_curvature` gives χ_u = 2.63·10⁻⁵ in that direction (−10.5 %). The curve itself matches the reference to 8·10⁻⁶ and the yield point to 0.5 %; at N = −300 and −600 kN, where the ultimate curvature is below the bound, χ_u and the ductility agree within 1.5 %.
- **Confidence:** [Certain — reproducer] `review/tests/test_R26_R29_mchi_analyze.py::test_R26_*`
- **Falsification:** show χ_u = 2.94·10⁻⁵ and a ductility of 4.0 at N = 0.
- **Affected outputs:** moment–curvature ultimate marker and ductility, polar ductility plot, at low axial force — the case ductility is usually asked for. Conservative. Same bound as R-24 and R-28.

### R-27 — `gensec analyze`: every cracked state is flagged as violating the strain limits, and the on-demand η of an interior demand is of the order of 10⁸
- **Severity:** S2
- **Location:** `solver/integrator.py` — `FiberSolver.strains_within_limits` (bulk test `e > mat.eps_max`, with `eps_max = 0.0` for a no-tension concrete); `solver/analysis.py` — `AnalysisEngine.analyze`, `_is_feasible`, `compute_eta`
- **Claim:** The admissibility test used by the analysis engine treats any tensile strain in a no-tension concrete as beyond its limit, so a normally cracked section is "not ok" and the bisection of `compute_eta` finds no feasible point other than the origin.
- **Evidence:** Section of R-26, N = −200 kN, Mx = −150 kNm. Reviewer's integration: ε_s = 1.23 ‰ (limit 10 ‰), ε_c = −1.14 ‰ (limit −3.5 ‰), M_Rd(N = −200 kN) = 223.07 kNm → η = 0.67. Obtained (`PYTHONPATH=src .venv/bin/python -m gensec analyze review/probes/s05_analyze_input.yaml --eta`, stdout in `review/probes/s05_analyze_eta.stdout.txt`): `D … [WARN]`, `η = 153391689.1429  inside=False`. The strain plane and the force decomposition are right (ε₀ = 1.76598·10⁻⁴ against 1.76595·10⁻⁴; steel 308.5 kN). `strains_ok` is true only for uncracked demands (`review/probes/s05_analyze.py`).
- **Addendum (pass 10):** through `gensec analyze --eta` (`probes/y12_server_cli_rest.py`): demand (−800 kN, −250 kNm), at 0.796 of the capacity → `η = 268435456.0000  inside=False`.
- **Confidence:** [Certain — reproducer] `review/tests/test_R26_R29_mchi_analyze.py::test_R27_*` (2 tests)
- **Falsification:** show `strains_ok = True` and η ≈ 0.67 for that demand.
- **Affected outputs:** the `analyze` sub-command: status column, `strains_ok` in `analysis_results.json`, `--eta`. Conservative, and visibly absurd for η.

### R-28 — A steel material used as a zone of a concrete section carries no tension in the resistance domain
- **Severity:** S2 (tensile resistance reported as zero; bending −14 %)
- **Location:** `solver/capacity.py` — `NMDiagram` strain range (`_exg`, the largest admissible tensile strain, is taken from rebars and tendons only)
- **Claim:** The range of strain planes that the domain generator visits ignores the tensile strain capacity of bulk-zone materials; with no bar or tendon in the section it stops at zero tensile strain, so the tension side of a steel–concrete section is never generated.
- **Evidence:** Concrete 300×220 (f_cd = 17) with a steel plate 150×10 at the bottom as `material_zones` (f_y = 355, γ = 1, ε_su = 5 %). Hand: N_Rd,t = 355·1500 = 532.5 kN; at N = 0, x = 129 mm, plate strain 2.33 ‰ > 1.69 ‰, M_Rd = 532.5·(215 − 0.416·129) = 85.9 kNm. Obtained (`PYTHONPATH=src .venv/bin/python review/probes/s09_steel_zone.py`): domain N ∈ [−1629.0, **0.0**] kN, attained moment **73.6 kNm**, demand (N = 0, M = −80 kNm) not verified. The solver itself is right: uniform +2 ‰ integrates to 532.50 kN, the hand ultimate plane to −85.92 kNm and passes `_admissible`; `_exg = 0.0` (`review/probes/s11_steel_zone_diag.py`). The same steel as *bulk* material is exact: plate ±532.5 kN and M_pl 1.331 kNm; I section N_pl 2992.6 kN, M_pl 361.72 kNm against 361.75 (`s10_steel_section.py`).
- **Confidence:** [Certain — reproducer] `review/tests/test_R28_steel_zone_tension.py` (2 tests fail; the all-steel oracle passes)
- **Falsification:** show a domain reaching +532.5 kN for the probe input.
- **Affected outputs:** N–M and N–Mx–My domains and every verdict of mixed sections whose tension material is declared as a zone (steel–concrete, steel–timber). Conservative. The project's own gate `tools/material_assumption_inventory.py --gate` passes on this code: it checks that each assumption is explained, not that the result is right.

### R-29 — The "ultimate" moment of the moment–curvature output is read one sample past the strain limit
- **Severity:** S2 (up to −22 % in the probe; erratic)
- **Location:** `solver/capacity.py` — `NMDiagram.generate_moment_curvature` (ultimate marker)
- **Claim:** The ultimate point is the first sampled curvature at which a strain limit is exceeded; the moment stored for it is integrated on that inadmissible plane, after the drop, not at the limit.
- **Evidence:** Section of R-26, reviewer's integration: N = −300 kN → χ_u = 1.825·10⁻⁵, M_u = 233.1 kNm; N = −1200 kN → M_u = 200.4 kNm. Obtained (`PYTHONPATH=src .venv/bin/python review/probes/s14_mc_ultimate_moment.py`): N = −300 kN: `ultimate_M_neg` = **−180.9 kNm** at χ = 1.8346·10⁻⁵, while the previous sample of the same curve is −233.1 kNm; N = −1200 kN: **−177.3 kNm** (previous sample −199.8); N = −600 kN: −251.1 against 251.2 (the limit falls on a sample). On `example_staged_injection.yaml` the plot annotation reads "Ultimate (+): Mx = 117.7 kNm" on a curve whose plateau is about 360 kNm.
- **Confidence:** [Certain — reproducer] `review/tests/test_R26_R29_mchi_analyze.py::test_R29_*`
- **Falsification:** show `ultimate_M_neg` = −233.1 kNm at N = −300 kN.
- **Affected outputs:** ultimate marker and annotation of the M–χ plots, `mx_chi_*.json/csv`. Conservative.

### R-30 — EN 10025-2: S235 between 16 and 40 mm is given 215 MPa instead of 225 MPa; tensile strength at exactly 3 mm is taken from the thinner range
- **Severity:** S2 (−4.4 %, conservative) for the yield strength; the 3 mm edge is unconservative for f_u (510 instead of 470 MPa for S355)
- **Location:** `materials/en10025_properties.py` — `Steel_EN10025_2._calculate_properties`
- **Claim:** One cell of the yield table is wrong, and the first thickness range is closed at 3 mm where the standard opens it.
- **Evidence:** EN 10025-2 Table 7 (values as reproduced in ArcelorMittal's catalogue, https://industry.arcelormittal.com/catalogue/H30/EN, and thyssenkrupp's S235JR sheet), minimum R_eH for S235: 235 (≤ 16), 225 (> 16 ≤ 40), 215 (> 40 ≤ 100), 195 (> 100 ≤ 150); R_m: 360–510 for t < 3 and for 3 ≤ t ≤ 100 (S235), 510–680 for t < 3 and 470–630 for 3 ≤ t ≤ 100 (S355). Obtained (`PYTHONPATH=src .venv/bin/python review/probes/s07_tables.py`): `Steel_EN10025_2('S235', 20).f_yk` = **215**; `Steel_EN10025_2('S355', 3.0).f_uk` = **510**. All other cells of S235, S275 and S355 agree with the table.
- **Confidence:** [Certain — reproducer] `review/tests/test_R30_R33_tables_and_inputs.py::test_R30_*`
- **Falsification:** the clause of EN 10025-2 that gives 215 MPa for S235 at 20 mm.
- **Affected outputs:** `steel_from_en10025` (Python API; not reachable from YAML). The class also defaults `young = 200000` MPa where EN 1993-1-1 3.2.6 gives 210000; the bridge function makes the caller declare it.

### R-17 — A failed anchored (timeline) combination is absent from every exported verdict; `all_verified` stays true and the exit code is 0
- **Severity:** S3 (S1 for a workflow that reads the JSON)
- **Location:** `cli.py` — `_run` (anchored combinations are printed, then removed from `combinations`; `build_verification_summary` receives demands, legacy combinations and envelopes only)
- **Claim:** The verdict of a combination declared with `at:` exists only as a console line; it is written to no file and does not enter `verification_statistics.json`.
- **Evidence:** Statics: the combination of `review/probes/R17_anchored_fail.yaml` carries N = −17000 kN on a section whose squash load is 180000·25.5 + 60000·17 = 5610 kN. Obtained (`PYTHONPATH=src .venv/bin/python -m gensec run review/probes/R17_anchored_fail.yaml --output-dir /tmp/o17`, stdout in `review/probes/R17_anchored_fail.stdout.txt`): `ULS_anchored: governing point 'service' eta=1.0405 (NOT VERIFIED)`; `verification_statistics.json`: `"all_verified": true`; `grep -c ULS_anchored /tmp/o17/*.json /tmp/o17/*.csv` → 0 in every file; exit code 0. (η = 1.04 at three times the squash load is R-2 again.) The shipped `example_staged_injection.yaml` behaves the same: two anchored combinations NOT VERIFIED, `"all_verified": true`.
- **Confidence:** [Certain — reproducer] `review/tests/test_R17_anchored_verdict_exported.py`
- **Falsification:** show the anchored combination in an exported file with `verified: false`, or `all_verified: false`.
- **Affected outputs:** `verification_summary.json`, `verification_statistics.json`, the "ALL VERIFIED" block, for every model with a `construction_history`.

### R-31 — Impossible geometry is accepted: a bar outside the concrete outline, a negative width; a YAML document that is not a mapping ends in a traceback
- **Severity:** S3
- **Location:** `io_yaml.py` — `load_yaml`, `_parse_rebars`, rectangular section builder; `server.py` — `analyze_endpoint`
- **Claim:** Rebar coordinates are not checked against the section polygon and `B` is not checked for sign, so a typing error produces a resistance instead of an error.
- **Evidence:** Section of R-26 (300×500, bars at y = 50). Obtained (`PYTHONPATH=src .venv/bin/python review/probes/u05_bar_outside.py`, `u03_invalid_values.py`): bar A1 at y = 900 → accepted, hogging resistance at N = 0 rises from 3.0 to **107.4 kNm**, sagging from 196.8 to 207.1 kNm; `B: -300` → accepted, fibres at x ∈ [−299, −1] while the bars stay at x = 50 … 250. Refused with a clear message: zero height, negative f_ck, γ_c ≤ 0, inverted strain limits, negative f_yk, E_s = 0, negative diameter, k < 1, ε_su = 0. A YAML list as input: `AttributeError: 'list' object has no attribute 'get'`, HTTP 500 from the server (`review/probes/u02_server.py`).
- **Confidence:** [Certain — reproducer] `review/tests/test_R30_R33_tables_and_inputs.py::test_R31_*` (2 tests)
- **Falsification:** show the bar at y = 900 refused, or reported.
- **Affected outputs:** every result of a section with a mistyped bar coordinate (a bar with `embedded: false` outside the outline is a legitimate external element; a default bar is not).

### R-32 — Tendons named in one `stress` event are jacked one after another in list order; simultaneity cannot be declared and the order is not reported
- **Severity:** S3 (undeclared assumption with a numerical effect: −28 MPa on the first tendon of the probe)
- **Location:** `solver/timeline.py` — `_reconcile_grout` / stress handling (`order` = list order); `solver/posttension.py` — `solve_posttension_sequence`
- **Claim:** `stress: {tendons: [P1, P2]}` applies the mutual elastic shortening of a sequential operation; a group tensioned by one jack, or a symmetric pair, cannot be described, and swapping the names changes the result.
- **Evidence:** 300×300, two tendons of 500 mm² at y = 100 and 200, symmetric about the centroid, one `stress` event at 1300 MPa. By symmetry a simultaneous jacking leaves both at 1300 MPa and no curvature. Obtained (`PYTHONPATH=src .venv/bin/python review/probes/t02_interval_chi_twotendons.py`): stresses at the next event **1271.85 / 1300.00 MPa** (hand for "P1 first, then shortened by P2": 1273.3), a curvature increment of −4.2·10⁻⁸ mm⁻¹ over the following interval and different losses (182.4 / 186.4 MPa).
- **Confidence:** [Certain — reproducer] (script, expected vs obtained)
- **Falsification:** a documented key that declares the tendons of one event as tensioned together.
- **Affected outputs:** tendon stresses, `eps_init` and everything downstream for any event that names more than one tendon.

### R-33 — `mesh_size` and `mesh_method` are injected when omitted (10 mm, grid)
- **Severity:** S3
- **Location:** `io_yaml.py` — generic section builder (`sec_spec.get("mesh_size", 10)`, `sec_spec.get("mesh_method", "grid")`)
- **Claim:** A numerical parameter that changes the result is defaulted without notice, against the project's "no default, no silent fallback" rule; no coarse value is refused either.
- **Evidence:** Tee 600/100/200/400 with 2 ϕ 25, hand M_Rd(N = 0) = 384.2 kN·(450 − 0.416·46.5 mm) = 165.4 kNm. Obtained (`PYTHONPATH=src .venv/bin/python review/probes/u04_mesh_default.py`): no mesh keys → accepted, 1400 fibres, 163.97 kNm (identical to `mesh_size: 10`); `mesh_size: 50` → 163.27; `mesh_size: 100` (14 fibres) → 153.66 kNm (−7.1 %), accepted.
- **Confidence:** [Certain — reproducer] `review/tests/test_R30_R33_tables_and_inputs.py::test_R33_*`
- **Falsification:** show the input without `mesh_size` refused.
- **Affected outputs:** every generic-shape section declared without mesh keys.

### R-6 — Mx–My contour at fixed N is empty for ordinary compression when ε_su is the class-C value; `eta_2D` silently becomes `None`
- **Severity:** S3
- **Location:** `solver/capacity.py` — `NMDiagram.generate_mx_my` (curvature sampling `chi_max * frac**0.7`, `frac ≥ 1/n_chi`); `solver/check.py` — `VerificationEngine._get_contour` (bare `except Exception`), `_compute_etas`
- **Claim:** The curvature sweep starts at (1/n_chi)^0.7 ≈ 16 % of the pivot-A curvature (n_chi = 14); with ε_su = 0.0675 every sampled curvature crushes the concrete at N ≲ −15 % of N_Rd,c, no admissible point converges, the contour is NaN and `eta_2D` is dropped from the verdict.
- **Evidence:** Reference Mx capacity at N = −1500 kN: 463.5 kNm (independent biaxial fibre reference) → η_2D expected 0.216 for Mx = 100 kNm. Obtained (`PYTHONPATH=src .venv/bin/python review/probes/p06_eta2d_missing.py`): ε_su = 0.0675 → `eta_2D=None` for N = −750 … −4500 kN (N range of the section −5021 … +983 kN), with `RuntimeWarning: generate_mx_my: only 0 converged points`; ε_su = 0.01 → 0.2165. The verdict then rests on the remaining metrics only; with `eta_2D` as the only enabled metric it falls back to `inside`.
- **Confidence:** [Certain — reproducer] `review/tests/test_R06_eta2d_available.py`
- **Falsification:** show `eta_2D` numeric for N = −1500 kN on that input.
- **Affected outputs:** `eta_2D`, `eta_path_2D`, Mx–My diagrams at fixed N (`generate_mx_my`), for any steel declared with a large ε_su (B450C, class B/C).

### R-8 — Rebar and tendon entries accept unknown keys; `eps_pe`, `bonded`, `embedded`, demand `N_kN` are defaulted in silence
- **Severity:** S3
- **Location:** `io_yaml.py` — `_parse_rebars`, `_parse_tendons`, `_parse_demand`, `_parse_envelope` (inline members); `solver/check.py` — `check_envelope` (`member.get("N_kN", 0)`)
- **Claim:** Unlike every other block, rebar and tendon mappings are read with `.get(key, default)` and never checked for unknown keys, so a misspelt key falls back to a default: `eps_pe → 0.0`, `bonded → True`, `embedded → True`, `As → 0` then the diameter area; a demand without `N_kN` (or `Mx_kNm`) gets 0.
- **Evidence:** Contract stated by the project ("no silent fallbacks"; unknown keys are refused elsewhere). Obtained (`PYTHONPATH=src .venv/bin/python review/probes/p15_tendon_keys.py`, `p14_unknown_keys.py`): `typo 'bounded: false' → accepted: bonded=True`; `typo 'eps_p: 0.0060' → accepted: eps_pe=0.0` (the strand becomes passive: M_Rd(N=0) 150.67 → 147.03 kNm, and the prestressing force disappears from every service state); `rebar: embeded (typo) → ACCEPTED`; `rebar As: -100 → As = 706.86` (taken from the diameter); `demand: N_kN missing → N = 0.0`; `envelope member: N_kN missing → 0.0`.
- **Confidence:** [Certain — reproducer] `review/tests/test_R08_silent_keys.py` (5 tests fail)
- **Falsification:** show the loader refusing each of the five inputs of the test.
- **Affected outputs:** capacity (±f_cd·A_s per bar through `embedded`), tendon force and all prestress-dependent states, verdicts of demands whose axial force was omitted.

### R-9 — Time-dependent losses run on undeclared EN 1992 defaults: RH = 70 %, cement N, relaxation class 2, χ = 0.8, relaxation reduction 0.8
- **Severity:** S3
- **Location:** `materials/rheology.py` — `EC2RheologicalModel.__init__` (`cement_class="N", RH=70.0, relaxation_class=2`); `solver/losses.py` — `LossModel` (`chi="lump"`, `relaxation_reduction=EC2_LUMP_RELAXATION_REDUCTION`, `n_steps=100`), module constants `EC2_LUMP_CHI`, `EC2_LUMP_RELAXATION_REDUCTION`; `io_yaml.py` — `_parse_losses_models`
- **Claim:** A `losses_models` entry that omits `RH`, `cement_class`, `chi` or `relaxation_reduction` is accepted and computed with values taken from EN 1992-1-1, and the two constants of expression (5.46) are defined and named after the Eurocode inside the solver package.
- **Evidence:** Project contract ("no normative defaults"; "the solver names no clauses"). Obtained: after deleting the four keys from `examples/example_composite_losses.yaml` the file loads and reports `chi= lump relaxation_reduction= 0.8 n_steps= 100 | provider: {'RH': 70.0, 'cement_class': 'N', 'relaxation_class': 2, 'rho_1000': 2.5}` (command in `review/tests/test_R09_rheology_defaults.py`; note `rheo_precast` was declared `cement_class: R` and silently becomes `N`). The shipped example itself relies on it: `rheo_topping` declares no `relaxation_reduction`.
- **Confidence:** [Certain — reproducer] `review/tests/test_R09_rheology_defaults.py` (4 tests fail)
- **Falsification:** show the loader refusing a loss model without each of the four keys, and `grep -n "EC2_LUMP" src/gensec/solver` returning nothing.
- **Affected outputs:** creep, shrinkage and relaxation losses, hence long-term tendon stress and every SLS stress of timeline models whose loss model is incompletely declared (RH and cement class enter φ and ε_cs directly).

### R-10 — `type: tabulated` cannot be loaded from YAML (AttributeError)
- **Severity:** S3
- **Location:** `io_yaml.py` — `load_yaml` (`mat.name = mat_name`); `materials/tabulated.py` — `TabulatedMaterial.name` (read-only property)
- **Claim:** Every input declaring a tabulated material aborts at load with `AttributeError: property 'name' of 'TabulatedMaterial' object has no setter`, under any `code`.
- **Evidence:** README: "user-defined piecewise-linear σ-ε curves"; project scope: generic materials (steel, timber, FRP). Obtained: minimal input in `review/tests/test_R10_tabulated_yaml.py` → the exception above (`code: custom` and `code: ec2`).
- **Confidence:** [Certain — reproducer] `review/tests/test_R10_tabulated_yaml.py`
- **Falsification:** the test input loads.
- **Affected outputs:** none wrong; the non-concrete / mixed-material use case is unreachable from the CLI and the API. It blocked the first attempt at a hand-checked two-stage composite test with linear materials; that test was later run through `run_sls` with declared moduli (R-16, O-04).

### R-0 — Baseline is red beyond the known items (four stale validators)
- **Severity:** S3
- **Location:** `tests/run_material_identity_falsification.py`, `tests/run_p01_digest_validation.py`, `tests/run_phase4_yaml_validation.py`, `tests/run_phase8_task1_validation.py`
- **Claim:** Four shipped validators exit 1 for reasons unrelated to files missing from the snapshot: they call the pre-"Phase 39" API (`Concrete(...)` without `n_parabola/eps_c2/eps_cu2`, a `steel` YAML without `Es/k_hardening/eps_su/works_in_compression`) or compare against hard-coded checksums the current tree no longer produces.
- **Evidence:** `PYTHONPATH=src .venv/bin/python tests/<file>` → rc=1 for each (log in `review/baseline/<file>.log`). `run_phase8_task1_validation`: "RESULT: 6 FAILED / 52 checks" (V3 "plane + domain checksums" on 6 examples); `run_p01_digest_validation`: "4 / 8 axes green", child process `TypeError` on `Concrete(...)`; `run_material_identity_falsification`: "5 / 7 axes on target … a red axis here is a regression"; `run_phase4_yaml_validation`: `ValueError: material 'steel' … 'Es', 'k_hardening', 'eps_su', 'works_in_compression' are not declared`.
- **Confidence:** [Certain — reproducer] (the four commands above)
- **Falsification:** the four scripts exit 0 on a clean checkout with the documented environment.
- **Affected outputs:** none directly; the regression net these validators were meant to provide (domain checksums of 6 examples, hash-seed independence of digests, YAML phase-4 path) is not active, and V3 cannot distinguish "reference stale" from "domain changed".

### R-40 — `governing_point`: an anchor point with no result is skipped and the combination is declared verified
- **Severity:** S3
- **Location:** `solver/timeline.py` — `governing_point`
- **Claim:** Points whose η is `None` or NaN are skipped in the maximum; the verdict is `best_eta <= 1.0` over the remaining points and ignores `inside`. A combination anchored at two points, one unsolved, is reported verified on the other alone.
- **Evidence:** `PYTHONPATH=src .venv/bin/python review/probes/v20_governing_point.py`: {transfer: NaN, service: 0.60} → governing `service`, verified True; {transfer: η 1.0 with inside False, service 0.60} → verified True (R-1 mechanism); all unsolved → verified False (correct).
- **Confidence:** [Certain — command above]
- **Falsification:** `verified` False (or an exception) for the first case.
- **Affected outputs:** `combination_summary.json`, `verification_statistics.json` for anchored combinations.

### R-46 — Three figures do not draw the computed numbers: polar ultimate curvature (filtered), M–χ surface (peak cut), utilisation chart (unsolved = zero bar)
- **Severity:** S3
- **Location:** `output/plots.py` — `plot_polar_ductility`, `plot_polar_ductility_refactored`, `plot_moment_curvature_surface`, `plot_demand_heatmap`
- **Claim / Evidence** (`PYTHONPATH=src .venv/bin/python review/probes/w07_remaining_figures.py`; section 300×500, 6 bars, N = −800 kN):
  1. *Polar χ_u.* Before drawing, values that differ by more than 50 % from a 5-point median are replaced by the median, then a 3-point moving average is applied — unconditionally, with no note on the figure. Data (`generate_polar_curvature`, 12 directions): 25.91, 15.23, 15.30, 27.00, 13.42, 11.48 … km⁻¹. Drawn: 15.25, 15.28, 15.25, 14.65, 13.38, 12.76 … The value about the strong axis (25.9 km⁻¹, equal to the ultimate curvature of the M–χ curve at the same N) is drawn 41 % lower; the value at 150° is drawn 11 % higher than computed. A section with different depths in x and y has a legitimately anisotropic χ_u; the filter treats it as an outlier. The two routines (original and "refactored") also disagree with each other by 1 % (15.107 against 15.253 at 0°).
  2. *M–χ surface.* Curves are resampled on 150 points; the curve at N = −800 kN is drawn between −285.4 and +253.0 kNm, the array holds −314.2 and +266.1 (peak 9 % lower). `plot_moment_curvature_bundle` draws the arrays exactly.
  3. *Utilisation chart.* A result with η = `None` is a bar of length 0; η = NaN is no bar; a demand outside the domain with capped η = 1.0000 (R-2) is drawn in the pass colour (red only for η > 1.0); one NaN in the list breaks the descending order (a demand at 1.30 drawn fourth of five).
  Correct, read back from the artists: N–M, Mx–My, M–χ, M–χ bundle, section state, neutral axis, 3-D surface (6426 vertices, none outside the hull of the cloud; demand marker at the declared values), section-property figure (centroidal and principal axes at 0°/90° and 22.5°/112.5° on the L-section hand case).
- **Addendum (pass 11, `probes/z10_output_branches.py`):** (i) in the section-property figure a bar declared by area (`As: 1000`) is drawn with a fixed radius of 8 mm instead of √(1000/π) = 17.84 mm; bars declared by diameter are drawn to scale. (ii) A 3-D cloud with no volume makes `plot_3d_surface` raise a `QhullError` (an empty contour and an empty demand list are handled with a message on the figure). Correct: neutral axis of a one-column section at the zero-strain level of the solved plane (229.341 mm both ways), no line and a note for a fully compressed section; legend of zones by casting step, including "never cast by this history"; Z/W = 1.5000 on a rectangle about all four axes.
- **Confidence:** [Certain — command above]
- **Falsification:** polar figure whose drawn radii equal `chi_u_km`; a zero-length bar never produced for a missing η.
- **Affected outputs:** `polar_ductility_*.png`, M–χ surface figure, `demand_utilization.png`.

### R-47 — Non-finite actions and empty checks are accepted: a staged combination with a NaN stage is verified; an empty envelope is verified
- **Severity:** S3
- **Location:** `io_yaml.py` — `_parse_combination`, demand and envelope parsing (no finiteness test on `factor`, `N_kN`, `Mx_kNm`, `My_kNm`); `solver/check.py` — `check_combination` (staged branch), `check_envelope`; `output/summary.py` — statistics
- **Claim / Evidence** (`PYTHONPATH=src .venv/bin/python review/probes/x12_nan_inputs.py`, `x02_envelopes.py`, `x11_declared_rules_refusals.py`; section 300×500, 6 bars):

  | input | result |
  |---|---|
  | staged combination, second stage `factor: .nan` | resultant NaN, `inside: False`, **`verified: True`**, η 0.7147 (taken from the first stage), `all_verified: True` |
  | envelope with a member `Mx_kNm: .nan` | envelope `verified: False`, η NaN, but **`all_verified: True`** |
  | envelope with `members: []` | **`verified: True`**, η 0.0, `all_verified: True` |
  | demand `Mx_kNm: .nan`, `N_kN: .inf`; plain combination with NaN / inf factor; staged with NaN in the first stage | accepted by the loader, reported not verified (η NaN / inf) |
  | material zone lying entirely outside the outline, then cast by `activate_bulk` | accepted, combination verified |

  The loader refuses the other malformed inputs tried (unknown zone, operation, demand, element, tendon, material; datum without `chi_x`; NaN datum; duplicate demand; `stages` together with `components`).
- **Confidence:** [Certain — commands above]
- **Falsification:** a refusal at load for any non-finite number; `verified: False` for the first three rows.
- **Affected outputs:** `combination_summary.json`, `envelope_summary.json`, `verification_statistics.json`.

### R-48 — `declared:` rules of a losses model: unknown quantity names are accepted, and declared `phi` and `E_c` have no effect
- **Severity:** S3
- **Location:** `io_yaml.py` — `_parse_declared_rules`; `materials/base.py` — `RheologicalModel` (`declared`, `check_vocabulary`); `materials/rheology.py` — `EC2RheologicalModel`
- **Claim:** A rule declared under `losses_models.<name>.declared` is consulted only for the quantities the provider routes through the guard. `linearity_limit` is; `phi` and `E_c` — both in the provider's published vocabulary — are not, and a name outside the vocabulary is not refused. The module's own comment states the principle the behaviour breaks: an override that can be silently disregarded is a silent error.
- **Evidence:** case of O-10 with a load at 128 d that brings the concrete to 19.80 MPa (limit 18.0) (`PYTHONPATH=src .venv/bin/python review/probes/x11_declared_rules_refusals.py`): no declaration → refused; `linearity_limit: 25` over [0, 20000] d → runs, interval losses 94.87 / 98.30 MPa; domain [0, 100] d (not covering 128 d) → refused (correct); no `source` → refused (correct). Adding `banana: {value: 1.0, …}`, or `phi: {value: 0.0, …}`, or `E_c: {value: 70000, …}` → runs, losses 94.87 / 98.30 unchanged. With φ = 0 the creep loss must vanish.
- **Confidence:** [Certain — command above]
- **Falsification:** a refusal for `banana`; a changed loss for `phi: 0`.
- **Affected outputs:** time-dependent losses of a model whose user believes a declared creep coefficient or modulus is in force.

- **Addendum (pass 12):** an instance-level `_domain` for `phi` is not enforced either: `phi` is not routed through `_stated`, so the declared validity interval of a creep rule is never checked (`probes/c03_rheology_ec2props.py`).

### R-49 — API: the polar plot always fails, the 3-D plot is refused on biaxial sections, anchored combinations have no row, the domain resolution is defaulted
- **Severity:** S3
- **Location:** `api.py` — `render_plot`, `_Session.build`, `_build_analysis_result`
- **Claim / Evidence** (`PYTHONPATH=src .venv/bin/python review/probes/x09_api_rest.py`):
  1. `render_plot("polar")` → `TypeError: plot_polar_ductility_refactored() got an unexpected keyword argument 'n_points'` for every input.
  2. `render_plot("surface")` on a section with `n_fibers_x: 60` → `ValueError: 3D surface requires a biaxial section.` The surface is built lazily by `contour_at_N` only; the message names the wrong cause.
  3. `api.analyze` on the two-stage composite case (one combination anchored to the timeline) returns the two demand rows and `combinations: []`: the anchored combination is neither verified nor listed (R-17 through the API).
  4. `n_points` defaults to 400 and the biaxial domain to 36 meridians when `output_options` is silent — a different domain from the CLI run of the same file, with no trace in the result.
  Correct: rows of plain combinations and envelopes equal the CLI (verdicts; η to the resolution of the domain); `api.inspect` on the L-section equals the hand values (A, I_x, I_y, I_xy, α = 0.3927 rad, plastic moduli with and without bars: 2.10167·10⁷ and 1.98566·10⁷ mm³ against 2.10167·10⁷ and 1.98565·10⁷ by hand); `nm`, `nm_y`, `section`, `mxmy`, `mchi` return PNG images; an unknown kind is refused.
- **Addendum (pass 10, HTTP layer, `probes/y12_server_cli_rest.py`):** a syntactically broken YAML document returns status 500 (the parser's exception) where the other input errors return 400; `/api/contour` at an axial force outside the domain returns 200 with 144 null points and an empty `warnings` list; `/api/plot/polar` returns 500 (item 1); `/api/plot/surface` returns 400 before any contour request and 200 after one (item 2).
- **Confidence:** [Certain — command above]
- **Falsification:** a PNG from `render_plot("polar", N_kN=-800)`.
- **Affected outputs:** API responses (the GUI back end).

- **Addendum (pass 12):** `api.inspect` fails on the shipped `examples/example_input.yaml` — see R-59.

### R-51 — Loader mutation sweep: unknown keys in timeline events are ignored, a history factor on a name that is no load is accepted, quoted booleans are truthy, NaN coordinates and a negative jacking stress load
- **Severity:** S3
- **Location:** `io_yaml.py` (event, combination, rebar, tendon parsing); `solver/timeline.py` — `ConstructionTimeline.from_block`, `compile_combination`
- **Claim:** A sweep that deletes, corrupts (NaN, a string, a sign change) every leaf of six valid documents and adds an unknown key to every mapping (`PYTHONPATH=src .venv/bin/python review/probes/z01_mutation_sweep.py`, result in `probes/z01_mutation_sweep.json`) is refused in most cases, but not in these:

  | mutation | tried | accepted by the loader |
  |---|---|---|
  | key deleted | 322 | 105 |
  | value → NaN | 185 | 70 |
  | value → a string | 319 | 50 |
  | sign changed | 185 | 89 (most are legitimate: loads, coordinates) |
  | unknown key added | 109 | 28 |

  Followed through a full run on the interval case of O-10 (`probes/z02_mutations_through_run.py`; baseline η 0.9289, control `history_factors: {G: 8.0}` → 0.8855):

  | input | outcome |
  |---|---|
  | `load: {demand: G, factor: 3.0}`; `stress: {…, losses_pct: 20}`; `interval: {…, temperature: 40}` | accepted, key ignored, no message, η 0.9289 |
  | `history_factors: {Gg: 8.0}` (misspelt `G`) | accepted, η 0.9289: the factor acts on nothing and G takes 1.0. A warning on stderr says that G is left out and defaults to 1.0; the code's own description says a key that names no load is refused. |
  | `history_factors: {}`; `gamma_P` omitted | accepted (G at 1.0 with the same warning; γ_P defaulted) |
  | tendon `bonded: 'false'` (a string) | accepted and treated as bonded (η 0.9289). `works_in_compression: 'false'` is refused (correct). |
  | `sigma_p0: -1300`; `sigma_p0: 2500` (above f_pk = 1860) | accepted; the run goes on to "NOT VERIFIED" (η 1.0696, 1.0138) with no remark on the jacking stress |
  | rebar `x`, `y` = NaN; tendon `eps_pe` = NaN (loader only) | accepted by the loader |
  | section `B` = NaN | `GEOSException` (an exception of the geometry library, not a refusal of the loader) |

  Refused, correctly: NaN γ_P, NaN or negative interval duration, unknown anchor point, NaN tendon area, missing age or curing of a zone, and the other 778 mutations of the sweep.
  Deletions already reported are not repeated here (R-8, R-9, R-33).
- **Addendum (pass 11, `probes/z09_misc_features.py`):** three more silent acceptances. (i) `section: {prestrain: .nan}` loads; the domain becomes N ∈ [0, 0] with no message (a finite value is consumed correctly: b = −5·10⁻⁴ gives N(ε = 0) = −1115.62 kN against −1115.63 by hand; the two aliases with different values are refused). (ii) `parent:` on a rebar (the key exists for tendons only) is accepted and ignored: the bar stays in the zone of its position. (iii) An unknown key `parts` inside `params` of a custom shape is accepted and ignored; a `GenericSection` built from two disjoint polygons (60000 + 30000 mm²) keeps the larger one and drops 30000 mm² of concrete in silence.
- **Confidence:** [Certain — commands above]
- **Falsification:** a refusal for the first, second and fourth rows of the second table.
- **Affected outputs:** any run of a document with a typing error in an event or a factor.

### R-52 — Numbers returned where no state exists: `eta_demand` gives η = 0 for a pure axial load beyond the capacity; the polar curvature is computed at axial forces outside the domain
- **Severity:** S3
- **Location:** `solver/capacity.py` — `NMDiagram.eta_demand`, `generate_polar_curvature`, `attained_moment`
- **Claim / Evidence** (`PYTHONPATH=src .venv/bin/python review/probes/y05_capacity_edges.py`; section 300×500, 6 bars, axial capacity −3272 … +819.5 kN):
  1. `eta_demand(N = −4000 kN, 0, 0)` → `{'eta': 0.0, 'M_Rd_kNm': 0.0}`; `eta_demand(+1000 kN, 0, 0)` → 0.0. With a moment at the same N the result is `inf` and a warning (correct). The zero-moment shortcut is taken before asking whether N is inside the domain. No routine of the package calls `eta_demand` (R-50), so no verdict depends on it today.
  2. `generate_polar_curvature(N = −4000 kN)` → χ_u = 0.48 … 0.92 km⁻¹; `(+1000 kN)` → 20.5 … 38.9 km⁻¹, no warning. `generate_moment_curvature` at the same N returns NaN for all 199 samples (correct); `generate_mx_my` returns an empty contour with a warning (correct).
  3. `attained_moment` is a lower bound and can be several per cent low: +763.8 kN on the strand-only slab → 96.48 kNm; reviewer's integration 99.77 kNm (−3.3 %; at +400 kN the difference is 0.1 %, R-12). Conservative. The 2-D verdict is not affected in this case because a cloud point within ±0.5 % of the N range settles the test first (`probes/y07_true_uniaxial.py`: demands at 0.975 – 0.996 of M_Rd verified, 1.005 not).
- **Addendum (pass 11, `probes/z07_attained_branch.py`):** the "domain not convex" verdict of the 2-D check was reached for the first time with coarse clouds on the one-column strand-only slab (reviewer's M_Rd = 99.766 kNm at +763.8 kN): with 112 cloud points a demand at 0.990 M_Rd, with 58 points a demand at 0.975 M_Rd, are rejected on the strength of the lower bound 96.485 kNm. Conservative; with 202 points or more every demand up to 0.990 is verified and 1.005 rejected. No case of acceptance beyond the reference was found.
- **Confidence:** [Certain — commands above]
- **Falsification:** `eta = inf` for item 1; NaN or a refusal for item 2.
- **Affected outputs:** `polar_ductility_*.png/json` at axial levels outside the domain (reachable with `n_levels_mode: demands` when a demand lies outside); library callers of `eta_demand`.

### R-54 — Material zones are assigned by fibre centroid: a thin zone is over- or under-represented by up to a whole row of fibres, and disappears without a message when it is thinner than half a row
- **Severity:** S3
- **Location:** `geometry/geometry.py` — `GenericSection` meshing (`mat_indices` from the zone that contains each fibre centroid); no area check per zone
- **Claim:** a fibre takes the material of the zone that contains its centroid; fibres are not clipped to the zone boundary. The zone areas therefore move by whole fibres, and a zone that contains no centroid has no fibre at all. No warning is given, and the base zone can also be left with no fibre.
- **Evidence** (`PYTHONPATH=src .venv/bin/python review/probes/c13_zone_areas.py`; whole-outline zone: `probes/c08_sls.py`) — the q22 composite (300×800, topping C30 on base C45):

  | mesh | topping | fibres base / topping | area base / topping [mm²] | exact |
  |---|---|---|---|---|
  | 50 | 30 mm | 90 / 6 | 225 000 / 15 000 | 231 000 / 9 000 |
  | 50 | 10 mm | 96 / 0 | 240 000 / 0 | 237 000 / 3 000 |
  | 100 | 40 mm | 24 / 0 | 240 000 / 0 | 228 000 / 12 000 |
  | 100 | 20 mm | 24 / 0 | 240 000 / 0 | 234 000 / 6 000 |

  A zone covering the whole outline leaves the base zone with 0 fibres (accepted; `materialize_view` refuses the stage later: "the active bulk is empty").
- **Consequence:** the weaker topping is replaced by the stronger base concrete when it vanishes (unconservative in capacity: 12 000 mm² × (25.5 − 17.0) MPa ≈ 102 kN on a ≈ 5 900 kN axial capacity, 1.7 %); a staged history that casts the vanished zone casts nothing. The default `mesh_size` (10 mm, R-33) keeps the error to a few per cent for usual toppings.
- **Confidence:** [Certain — measurement above]
- **Falsification:** zone areas within one fibre-row tolerance stated and enforced, or a refusal when a declared zone receives no fibre.
- **Affected outputs:** every result of sections with `material_zones`.

### R-58 — Library paths that return zero or a computed default instead of refusing (pass 12)
- **Severity:** S3
- **Location / claim / evidence** (each reached and recorded in `review/baseline/closure/<probe>.json`; command `PYTHONPATH=src .venv/bin/python review/probes/<probe>.py`):

  | # | location | behaviour | probe |
  |---|---|---|---|
  | 1 | `materials/en10025_properties.py` — `Steel_EN10025_2` | unknown grade → f_yk = f_uk = 0 (`properties.get(grade, (0, 0))`); the YAML bridge `steel_from_en10025` refuses, the library class does not | c01 |
  | 2 | `materials/rheology.py` — `EC2ReferenceModulus.E_c` | f_ck = −5 MPa → E_c = 15 330.6 MPa (E_cm formula on f_cm = 3 MPa), no refusal | c03 |
  | 3 | `materials/rheology.py` — `TabulatedRheologicalModel` | no shrinkage table → imposed strain 0; no relaxation table → relaxation 0; no message, while creep is tabulated | c03 |
  | 4 | `solver/section_state.py` — `released_force_action`, `StagedDomainManager.deactivation_actions` | pre-removal solve not converged → a zero action tagged `origin = "release_unconverged"`; no consumer reads the tag. The stage before the removal is then itself not verified, so the combination verdict fails anyway [Likely]; the released force of later stages is lost | c14 |
  | 5 | `solver/capacity.py` — `generate_polar_curvature` | a direction in which no bulk / bar limit is reached takes the last scanned curvature as χ_u, with no flag (reached with a tendon outside the bulk: 7.0e-5 vs 1.9e-5 … 4.4e-5 1/mm in the other directions) | c11 |
  | 6 | `solver/capacity.py` — `generate_moment_curvature` | χ_max from the direction scan not finite or ≤ 0 → heuristic `|ε_cu|/(0.3·d)·1.5` (reached by fault injection only) | c11 |
- **Confidence:** [Certain — probes above] for each behaviour; consequence of item 4 [Likely].
- **Falsification:** a refusal (or a flag consumed downstream) in each case.

### R-59 — Malformed or degenerate input ends in an uncaught Python error instead of a message (pass 12)
- **Severity:** S3
- **Evidence** (`PYTHONPATH=src .venv/bin/python review/probes/c16_loader.py`, `c21_cli.py`, `c22_api_server.py`):

  | input | result |
  |---|---|
  | `losses_models: 5` | `AttributeError` in `_check_schema_version` (`.values()` on an int) before the block's own type check; the check `_parse_losses_models` (io_yaml.py:1558) is reachable only by a direct call |
  | `losses_models: []` | accepted as "no model" |
  | `materials: {steel: 5}` | `AttributeError` |
  | envelope member `- 5` | `TypeError` |
  | staged combination on a one-fibre section (`n_fibers_y: 1`) | uncaught `QhullError` traceback from `_check_staged`, exit 1 |
  | `api.inspect` / HTTP `inspect` on the shipped `examples/example_input.yaml` (and any concrete without a declared `Ec`) | `AttributeError: Concrete.E requested but Ec was not set`; HTTP 500. The refusal itself is right (no silent modulus); it is not converted into a message or an `InspectResult` warning, and the inspect view is unusable for the standard material types |
- **Confidence:** [Certain — probes above]
- **Falsification:** a `ValueError` naming the key (or a warning in `InspectResult.meta.warnings`) in each case.

### R-13 — Documentation states values the code contradicts
- **Severity:** S4
- **Location:** `solver/capacity.py` — `NMDiagram` class docstring; `materials/concrete.py` — `Concrete` docstring; `README.md`; `REPO_MAP.md`; `docs/user_guide/yaml_reference.rst`
- **Claim:** Five statements do not match the code.
- **Evidence:** (1) `NMDiagram`: "include_pivot_a … Default ``False`` (Pivot B only)" — signature is `include_pivot_a=True`. (2) `Concrete`: "EN 1992-1-1 §3.1.6(1)P … recommends 0.85" — `_ANNEXES["EC2"]["alpha_cc"]` is 1.0 with the note "recommended value 1.0" (1.0 is the EN value). (3) README: "requires Python ≥ 3.10", "`triangle` optional" — `pyproject.toml`: `requires-python = ">=3.13.13,<3.14"`, `triangle` is a hard dependency; README minimal input (`type: steel, fyk: 450` only; no `code:`) is refused by the loader. (4) `REPO_MAP.md`: "tests/ 25 file", "examples/ 19 YAML" — 63 test files collected, 26 examples. (5) `yaml_reference.rst`: "(default 0.01)", "(default 1.0 = perfectly plastic)" for `eps_su`, `k_hardening`, which are mandatory. Also: `pip install -e .` / `uv sync` rewrites the tracked `src/gensec/_version.py` (`git status` → ` M src/gensec/_version.py`), which makes the tree dirty for the tools that check it.
- **Confidence:** [Certain — reproducer] by inspection: `grep -n "include_pivot_a" src/gensec/solver/capacity.py`; `git status --short` after `uv sync`.
- **Falsification:** the quoted lines are absent.
- **Affected outputs:** none numerically, except (1): a reader relying on the docstring believes the domain is the pivot-B-only one.

### R-25 — Drying geometry of the bulk zone is the outline of the whole section, later-cast zones included
- **Severity:** S4 (about 1 % on φ in the probe)
- **Location:** `solver/losses.py` — `_zone_drying_geometry`
- **Claim:** For zone 0 the notional size is computed from the full section polygon, not from the zone's own polygon as the routine states for the other zones.
- **Evidence:** Precast 300×600 with a 300×200 topping (`review/probes/q23_interval_composite_hand.py`): GenSec's φ for the precast, 1.2409, is EN 1992-1-1 Annex B with h₀ = 2·240000/2200 = 218 mm (reviewer's Annex B: 1.2409); with the precast's own outline, h₀ = 2·180000/1800 = 200 mm, it is 1.2519. The topping uses its own polygon (h₀ = 120 mm: φ 2.4536 and ε_cs 354.0·10⁻⁶, both equal to the reviewer's values).
- **Confidence:** [Certain — reproducer] (the script above, expected vs obtained)
- **Falsification:** show φ = 1.2519 for the precast zone.
- **Affected outputs:** creep and shrinkage of the substrate in composite sections; small.

### R-34 — The timeline dump carries the jacking stress forward as the tendon's stress at every later step
- **Severity:** S4
- **Location:** `output/timeline_dump.py` — `_step_entries`, `_latest_cell`; `solver/prestress_ledger.py`
- **Claim:** A tendon's `sigma` at a step where nothing was recorded for it is the value of its last recorded cell, so a tendon shortened by later jacks is shown at σ_p0 to the end of the history.
- **Evidence:** `examples/example_staged_injection.yaml`: P1 after the jacking of P2 and P3 is 1197.5 MPa by hand (1190.6 in the driver, R-19). Obtained (`PYTHONPATH=src .venv/bin/python review/probes/t03_ledger_dump.py`): steps 3 to 7 list `"P1": {"state": "bonded", "sigma": 1300.0, …, "recorded_here": false}`; the same for P2.
- **Addendum (pass 7):** the same holds for time-dependent losses, and the dump carries no loss quantity at all. Hand case of O-10 (stress → grout → 10000 d; Δσ_p = 187.17 MPa reproduced by eq. (5.46)): the interval step reads `"P1": {"state": "bonded", "sigma": 1300.0, …}`, `"losses_integrated": true`, and no key holds Δσ_p, creep, shrinkage or relaxation (`PYTHONPATH=src .venv/bin/python review/probes/w02_dump_roundtrip.py`). By hand σ_p = 1112.83 MPa. The dump declares no units (forces are in N, N·mm; stresses in MPa). `load_dump` checks the schema version only: a document with `sigma_p0` edited or a step removed is accepted with its old `content_digest` (not claimed otherwise by the code; noted for whoever relies on the digest). Correct in the dump: casting datum (equal to the engine's to the last digit), declared loads, cumulative demand, bar list, round trip, digest stable for equal input.
- **Confidence:** [Certain — reproducer] (script, expected vs obtained)
- **Falsification:** show P1 below 1300 MPa at step 7 of the dump.
- **Affected outputs:** the dump only (`build_timeline_dump`; not called by the CLI). No effect on checks.

### R-35 — The API rows carry no utilisation ratio: `eta_3D` and `eta_2D` are always null
- **Severity:** S4
- **Location:** `api.py` — `VerificationRow`, `_build_analysis_result`, `verify_point`
- **Claim:** The response model exposes `eta_3D` / `eta_2D` / `eta_path*`, which the engine no longer produces; the ratios it does produce (`eta_norm`, …) are dropped, so the GUI back end returns a traffic light without a number.
- **Evidence:** 300×500 with six bars; CLI sequence: `eta_norm` 0.5019 (inside), 1.0031, 1.252, 1.0015 (outside). Obtained (`PYTHONPATH=src .venv/bin/python review/probes/u01_api_parity.py`): `api.analyze` and `api.verify_point` return `eta_3D = None, eta_2D = None` for all five demands. The statuses agree with the CLI and with statics (kept as oracle O-23); NaN and infinite demands are answered `fail`.
- **Confidence:** [Certain — reproducer] (script, expected vs obtained)
- **Falsification:** show a numeric η in a `VerificationRow`.
- **Affected outputs:** `/api/analyze`, `/api/verify_point`. The front end (`web/`) is not in the snapshot and was not reviewed.

### R-36 — Tabulated f_p0.1k of the strand classes is 2 – 3.5 % below the values producers quote for prEN 10138-3
- **Severity:** S4 (conservative)
- **Location:** `materials/prestress_properties.py` — `PrestressClassData`
- **Claim:** The strand classes carry f_p0.1k = 0.86·f_pk; data sheets quoting prEN 10138-3 give 0.88 (0.89 for Y1960).
- **Evidence:** Producers' data sheets for prEN 10138-3 strand (Bekaert, https://www.bekaert.com/content/dam/corporate/en/products/construction/concrete-reinforcement/pdf/7-wire%20strand_DataSheet.pdf ; voestalpine, https://www.voestalpine.com/wiretechnology/en/products/drawn-wire/prestressing-7-wire-strands/ ; Sumitomo, https://global-sei.com/steel-wire/products/strand/bare.html ; 15.2 mm, 139 mm²): Y1770S7 F_p0.1 = 216 kN → 1554 MPa; Y1860S7 228 kN → 1640 MPa; Y1960S7 242 kN → 1741 MPa. Tabulated: 1520 / 1600 / 1680 MPa (`PYTHONPATH=src .venv/bin/python review/probes/s15_prestress_classes.py`: ratios 0.978 / 0.975 / 0.965). The design diagram built from the tabulated values is exact for all seven classes (EN 1992-1-1 Fig. 3.10: f_pd, inclined branch at ε_ud, ε_ud = 0.9 ε_uk).
- **Confidence:** [Likely] — the standard itself was not read, only data sheets that cite it; an older draft has 0.86. Confirm against the edition of prEN 10138-3 the project targets.
- **Falsification:** the table of that edition.
- **Affected outputs:** f_pd of tendons declared by class (−2.4 % for Y1860S7).

### R-41 — `eta_norm` is not a utilisation ratio: 0.50 at zero load, 0 at the centre of the domain, non-monotonic along a load path
- **Severity:** S4
- **Location:** `solver/check.py` — `DomainChecker.eta_norm`; exported in every summary beside `eta_norm_beta`
- **Claim:** `eta_norm` measures the distance from the hull boundary normalised to the inscribed radius. An unloaded section scores 0.4998 on a test ellipsoid and 0.57 on an RC section, the deepest point scores 0, any exterior point scores 1.0000 (R-1, R-2). It decreases when a compressive load is added to an unloaded column.
- **Evidence:** `PYTHONPATH=src .venv/bin/python review/probes/v01_checker_geometry.py` (analytic ellipsoid, exact ray ratio as reference): origin 0.4998 (ray 0); centre 0.0001 (ray 0.333); 0.9 on a ray 0.8972; 1.2 → 1.0000; 4.0 → 1.0000. `eta_norm_ray` matches the exact ratio to 4 digits for all seven points. In `probes/v15_…stdout.txt` a stage at half capacity scores `eta_norm` 0.2229.
- **Confidence:** [Certain — command above]
- **Falsification:** not applicable to the numbers; a documentation statement that `eta_norm` is a depth index, not a demand/capacity ratio, would close it.
- **Affected outputs:** `eta_norm` columns, `eta_max / eta_mean` statistics when `eta_norm` governs, colour maps.

### R-42 — γ_P of EN 1992-1-1 hard-coded for every code
- **Severity:** S4 (normative agnosticism)
- **Location:** `solver/timeline.py` — `_GAMMA_P_EC2`, `_resolve_gamma_P`; callers in `solver/timeline_run.py`, `cli.py`
- **Claim:** `gamma_P: favourable / unfavourable` resolves to 1.0 / 1.3 through a module constant. The `gamma_P_provider` argument exists but no caller passes it, so the EN values apply under `code: ntc18`, `aci318-19` and `custom` alike, silently. 1.3 is EN 1992-1-1 2.4.2.2(2) (stability with external prestress); 2.4.2.2(3) gives 1.2 for local effects.
- **Evidence:** `PYTHONPATH=src .venv/bin/python review/probes/v20_governing_point.py` → `'unfavourable'` = 1.3 with no provider; `grep -rn gamma_P_provider src/gensec/cli.py src/gensec/api.py` → no hit.
- **Confidence:** [Certain — command above] for the behaviour; [Likely] for the NTC/ACI values differing (not read in this session).
- **Falsification:** a run under `code: custom` that refuses the keyword and asks for a number.
- **Affected outputs:** prestress action of every anchored combination declared with a keyword.

### R-43 — Ideal (transformed) section properties omit every tendon and every `embedded: false` element
- **Severity:** S4
- **Location:** `geometry/geometry.py` — `compute_ideal_properties`; `solver/sls.py` — `sls_transformed_properties` (no caller) does include bonded tendons: 95500 mm² on the 300×300 case of `probes/z05_sls_library.py`
- **Claim:** Only `rebars` with `embedded: true` are homogenised. The documentation (`docs/theory/ideal_gross_properties.rst`) states that every point fibre — rebar, tendon, FRP strip — contributes.
- **Evidence:** 300×500, E_c = 30000, one element of 2000 mm² at y = 50 (`PYTHONPATH=src .venv/bin/python review/probes/v19_ideal_props_external.py`):

  | element | A_id GenSec | A_id by hand | y_G GenSec | y_G by hand |
  |---|---|---|---|---|
  | bar, embedded | 161333.3 | 161333.3 | 235.95 | 235.95 |
  | bar, not embedded | 150000.0 | 163333.3 | 250.00 | 233.67 |
  | bonded tendon (E_p = 195000) | 150000.0 | 161000.0 | 250.00 | 236.34 |
- **Confidence:** [Certain — command above]
- **Falsification:** A_id = 163333.3 for the non-embedded bar.
- **Affected outputs:** printed and plotted section properties (area, centroid, inertia, moduli, kern), `api` section payload. The solvers do not use them.

### R-44 — `activate_bulk` "datum" is the *negated* substrate plane; the user reference does not say so
- **Severity:** S4
- **Location:** `io_yaml.py` — `_parse_section_ops_spec`; `solver/section_state.py` — `with_bulk_activated`; `docs/user_guide/yaml_reference.rst`
- **Claim:** The declared plane is added to the section plane (mechanical strain of the cast zone = plane + declared). The theory page says "negated strain plane"; the YAML reference has no entry for the key. Entering the substrate plane itself doubles the strain of the new concrete instead of cancelling it.
- **Evidence:** base 300×400 at −8.5 MPa (plane −5.858·10⁻⁴), topping 300×100 cast on it (`probes/v13_activate_bulk.py`, `v14_activate_bulk_domain.py`): declared −5.858·10⁻⁴ → topping at −14.08 MPa with no load on it, N of the plane −1442.5 kN instead of −1020, stage flagged η = 1.0029 with no load change. Declared +5.858·10⁻⁴ → topping stress-free, capacity consistent with the reviewer's strip integration (`v15`: inside at 0.97 × reference limit, outside at 1.03 ×).
- **Addendum (pass 10):** the scalar `bulk_eps` operation follows the same convention (law evaluated at section strain + declared value) and is not in the user reference either. Staged SLS hand case (300×300, centred bonded tendon, E_c = 30000; `probes/y08_staged_sls_ops.py`): a shrinkage of the concrete, entered as −2·10⁻⁴, raises the concrete compression (−13.403 → −13.812 MPa) and the tendon stress (692.88 → 729.23 MPa); the physical effect (−12.995 MPa, 656.53 MPa) is obtained with +2·10⁻⁴. Both results equal the hand values for the convention used.
- **Confidence:** [Certain — commands above]
- **Falsification:** a sentence in the YAML reference stating the sign.
- **Affected outputs:** staged combinations with a manually declared casting datum (the timeline `cast` event computes its own).

### R-45 — Exports: N–My file labelled `Mx_kNm`, figures show net bar stress as σ, M–χ samples beyond failure unflagged
- **Severity:** S4
- **Location:** `output/export.py` — `export_nm_domain_csv`, `export_moment_curvature_*`; `output/plots.py` — `plot_section_state`, `_draw_field_panel`, `plot_stress_profile`; `cli.py` — `_run`
- **Claim / Evidence** (`PYTHONPATH=src .venv/bin/python review/probes/v16_exports.py`, `v17_mchi_export.py`; 300×500, 6 bars):
  1. `n_my_domain.csv` has the header `N_kN, Mx_kNm`; the column holds My (±146.97 kNm against ±315.7 kNm of the Mx file).
  2. Section-state figures (`plot_section_state`, `plot_stress_profile`, panels of `state_*.png`) colour and label the bars with the *net* stress (bar stress minus the stress of the displaced concrete) under the title σ [MPa]: top bars of D1 read −263.4 and −122.0 MPa; by hand E_s·ε = −278.8 and −131.4 MPa (−5.5 %, −7.1 %). `fibers_<demand>.csv` gives both columns (`sigma_MPa`, `sigma_net_MPa`) and balances: bulk −808.71 kN + bars +8.71 kN = −800.00 kN (`probes/w05_state_plot_values.py`).
  3. `mx_chi_N*.csv/json` keep the samples beyond the ultimate curvature with post-rupture values and no flag: N = +200 kN, χ = −27.27 km⁻¹ → M = +40.0 kNm (opposite sign; ultimate −184.1); N = 0, χ ≥ 26.7 km⁻¹ → M = 3.0 kNm, and `ultimate_M_pos_kNm` = 2.90 against a peak of 114.4 (R-29).
  Everything else in the files agrees with the computed values and declared units (domain extremes, contours, statistics; `gensec plot` re-plots all JSON files).
- **Confidence:** [Certain — commands above]
- **Falsification:** header `My_kNm`; bar colour −278.8 MPa in the σ figure (or the title saying net).
- **Affected outputs:** `n_my_domain.csv`, section-state figures, `mx_chi_N*` files.

### R-50 — Code no command reaches: physics helpers and normative defaults that are never exercised by the package
- **Severity:** S4
- **Location:** listed below
- **Claim:** The routines below have no caller inside `src/gensec` (checked by search and by combined statement coverage of the review suite, all probes and the CLI subprocesses). They are importable, some are documented as features, and three carry defaults the project rules forbid. Checked directly in pass 9:

  | routine | result of the direct check |
  |---|---|
  | `solver/prestress_transfer.py` (whole module): `elastic_shortening_loss`, `sequential_posttension_loss`, `solve_pretension_transfer` | `one_pass` and the transfer solve equal the hand values (O-37). Scheme `coupled` is not the exact solution with anchored tendons contributing stiffness: 1193.86 / 1251.27 MPa against 1198.42 / 1255.15 (losses 6 % too large, conservative). Bars enter with E_s·A_s, bonded tendons with (E_p − E_c)·A_p: two conventions for the displaced concrete in one formula. |
  | `materials/prestress_properties.delta_sigma_p_uls(NA='EC2')`, `PrestressAction.from_force_uls` | 100 MPa and the composed action equal EN 1992-1-1 5.10.8(2) and statics; the National Annex is defaulted to `'EC2'`. |
  | `materials/rheology.EC2ReferenceModulus.E_c` | falls back in silence to E_cm of cement class N at 28 d when nothing is declared (`except Exception: return None` around it). |
  | `materials/codes.EC2Code.rheological_model` | `cement_class` defaulted to `'N'`. |
  | `materials/ec2_properties.en2pr`, `en2sargin`, `en2sargin_array` | values equal the hand ones; `en2pr` raises `AttributeError` on a Python float (`.any()` on a bool). |
  | `NMDiagram.measure_concavity` / `solver/convexity.py` | returns 0.000 % on the strand-only slab where R-12 measured a hull excess of 0.64 kNm (0.27 % of M_ref): the attained moment is taken as the maximum over a band of N, which hides concavities smaller than \|dM/dN\|·band. |
  | `NormativeCode.capacity_envelope` | never called: no φ is applied anywhere (R-3, R-4). |
  | `NMDiagram._scan_chi`, `_mega_batch_integrate`, `_build_edge_template_mx_my`; `sls.sls_transformed_properties`; `PrestressLedger.items`; `PosttensionSequenceResult.total_effective_action`; `output.export_analysis_csv`; `plots._resample_contour`; `plot_polar_ductility` (original); `timeline_dump.build_timeline_dump` (no CLI command) | not checked beyond reading, except those already covered in passes 7 – 8. |
- **Evidence:** `PYTHONPATH=src .venv/bin/python review/probes/x01_uncalled_physics.py`, `x07_sequential_loss_options.py`, `x13_plastic_bars_en2laws.py`; caller search `grep -rn "<name>" src/gensec`.
- **Addendum (pass 10):** (i) the post-tension driver has the same uncalled option, `solve_posttension_sequence(scheme='coupled')` (no YAML key selects it): on the staged-injection example, where every tendon is grouted before the next jack and the option should be inert, it changes the first tendon from 1190.64 to 1192.80 MPa (`probes/y09_timeline_rest.py`). (ii) `NMDiagram.eta_demand` has no caller (R-52). (iii) Three further blocks of `solver/capacity.py` are never executed and have no caller: the bodies following `measure_concavity` (strain-pair template, per-angle batch integration) and the non-vectorised curvature scan. (iv) `materials/base.Material` fallbacks for a subclass that defines only `stress()` (array law and numerical tangents) are correct on a quadratic test law.
- **Addendum (pass 11, `probes/z08_solver_misc_direct.py`, `z03_materials_direct.py`, `z04_capacity_direct.py`, `z05_sls_library.py`):** (i) `PrestressLedger.assert_single_side()` called without `bonded_at` — the form its docstring describes as using the ledger's own recorded state — raises `SingleSideViolation` on the resolved ledger of the valid interval case (O-10); the package calls it only with `bonded_at` supplied, which passes. (ii) Checked and correct when called directly: numba kernels equal their Python source to 0.0; `_build_edge_template_mx_my` + `_mega_batch_integrate` equal `FiberSolver.integrate` of the same planes to 3·10⁻¹³; `_scan_chi` equals `_scan_chi_vectorized` to 5·10⁻⁶ relative; `EC2ReferenceModulus` gives 32836.6 MPa for C30 (Table 3.1: 32837); EN (3.29) relaxation 12.41 MPa at 1000 h, μ = 0.699 (hand 12.41); `DeclaredRule`, `encode_value`, content tokens behave as documented; SLS modulus keys in every slot form, including tendon and element overrides (811.58 MPa against 811.58 by hand), and the injected member-level stress of an unbonded tendon (1500 > 1395 MPa fails, 1300 passes); `sls_transformed_properties` = 95500 mm² with the bonded tendon homogenised. (iii) Each code object answers every slot: EN 1992-1-1 and NTC 2018 with their pivot, γ_c and E_cm; ACI 318-19 with E_c = 4700√f'_c = 25743 MPa for f'_c = 30 and a declared empty slot (refusal) for φ and the axial cap; `custom` and undeclared refuse every slot.
- **Confidence:** [Certain — commands above] for the values; [Likely] for "no caller" (static search; dynamic dispatch not excluded).
- **Falsification:** a call site inside the package for any routine of the table.
- **Affected outputs:** none today; any future caller inherits the defaults and the `coupled` discrepancy.

### R-53 — Explicit axial levels for the contours (`n_levels_values`) are documented and read by the CLI, and refused by the loader
- **Severity:** S4
- **Location:** `io_yaml.py` — list of admissible `output` keys; `cli.py` — `_run` (`output_opts.get("n_levels_values", [])`); `docs/user_guide/yaml_reference.rst` (`n_levels_values: [-3000, -1500, 0]  # for "explicit" mode`)
- **Claim:** `n_levels_mode: explicit` needs its list; the key that carries it is not in the loader's list of known output keys, so the document is refused. The explicit branch of the CLI cannot be reached from YAML.
- **Evidence:** `PYTHONPATH=src .venv/bin/python review/probes/y12_server_cli_rest.py`: `output: {n_levels_mode: explicit, n_levels_values: [-1500.0, -300.0]}` → `ERROR: output: unknown key(s) ['n_levels_values']`. `auto` with 3 values and the default `demands` work (contours at −2252, −1228, −204, 0 kN and at the demand forces).
- **Confidence:** [Certain — command above]
- **Falsification:** contour files `mx_my_Nm1500.csv`, `mx_my_Nm300.csv` from that input.
- **Affected outputs:** none wrong; a documented feature is unavailable.

### R-57 — The documented invocation `gensec <file>.yaml --output-dir …` fails; the fallback written for it is unreachable
- **Severity:** S4
- **Location:** `docs/user_guide/quickstart.rst:26, 32`; `docs/user_guide/examples.rst:28, 49, 68`; `cli.py` — `_dispatch` (lines 174 – 181, the "no-subcommand fallback")
- **Claim:** the quick-start and the examples page give `uv run gensec examples/example_input.yaml --output-dir results` (and `python -m gensec …`). argparse parses the first positional as the sub-command and stops with `invalid choice: '…yaml' (choose from 'run', 'plot', 'analyze')`, exit status 2. `_dispatch` contains a fallback that re-routes a first argument ending in `.yaml` to `run`, but argparse rejects the command line before `_dispatch` is called, so the fallback never runs (it runs only when no argument at all is given, and then prints the help).
- **Evidence:** `PYTHONPATH=src .venv/bin/python review/probes/c21_cli.py` → case "documented 'gensec <file>.yaml --output-dir'": `(2, True)`; coverage of `cli.py:178-179` stays at zero after every pass.
- **Confidence:** [Certain — command above]
- **Falsification:** the documented command producing the outputs.
- **Affected outputs:** first use of the program by anyone following the documentation.

### R-60 — Labels and branches that cannot say what they are written to say (pass 12)
- **Severity:** S4
- **Evidence:**

  | location | observation | probe |
  |---|---|---|
  | `solver/capacity.py:2678-2684` | moment–curvature diagnostic: a scan that ends in tension below ε_cr is labelled `no_tension_in_range` (bottom fibre +2.2e-5 < ε_cr 1e-4 at χ = 8e-7, N = −500 kN); `below_threshold` can never be produced (dead-code proof) | c18 |
  | `output/plots.py` — `plot_section_properties` | the title "Homogenized section" needs a bar object carrying its own `E`; `RebarLayer` has none, so it is never shown for a section built by the loader | c04 |
  | `__init__.py` / `_version.py` | with neither package metadata nor `_version.py` the version is the string `"X.X.X"` | c04 |
  | `geometry/section.py` — `RectSection`; `io_yaml.py` docstring | `n_fibers_x: 1` (the loader's own example of a uniaxial strip) gives an isotropic mesh of 60 columns on a 300 mm wide section; a one-column rectangle is obtained only when B is smaller than one fibre height | c21 |
- **Confidence:** [Certain — probes above]

## 4. Independent oracle suite added

All in `review/tests/`; run with `PYTHONPATH=src MPLBACKEND=Agg .venv/bin/python -m pytest review/tests -q -p no:cacheprovider -o addopts=""` → **84 failed, 122 passed** in 16 min 16 s, exit code 1 (`review/baseline/review_suite.log`). Every failure is a reproducer (a test in a `test_R*` file or named `test_R*`): R-1 … R-12, R-14 … R-24, R-26 … R-31, R-33, R-34 (addendum), R-37 … R-43, R-45 … R-49, R-51 … R-53 and the pass-11 addenda of R-46 and R-51. Every oracle passes.

| Test | Reference |
|---|---|
| `test_pass12.py::test_O57 … O61` (5) | O-57 three-zone squash load = Σ A_z f_cd,z (hand); O-58 scalar curvature scan against the reviewer's strip integration; O-59 released force = −(σ_s − σ_c) A_s at the solved plane; O-60 extreme-fibre stresses on a holed region (Sargin law) against a dense grid; O-61 every source statement executed or proven unreachable (`baseline/closure/CLOSURE.md`) |
| `test_pass11.py::test_O53 … O56` (4) | O-53 compiled kernels against their Python source and a hand value; O-54 SLS modulus keys and member-level tendon stress by linear statics; O-55 bulk pre-strain by hand; O-56 neutral axis at the zero-strain level |
| `test_pass10.py::test_O44 … O52` (9) | O-44 every utilisation metric against exit fractions on the reviewer's contours; O-45 staged SLS operations by linear statics; O-46 prestress-action forms by statics; O-47 303 demands counted; O-48 explicit datum = automatic datum; O-49 one-dimensional solver balance and verdicts; O-50 contour outside the domain; O-51 timeline dump records; O-52 ACI 318-19 19.2.2.1 modulus |
| `test_pass9.py::test_O37 … O43` (7) | O-37 transfer helpers by hand and by a linear model; O-38 stepped losses against the reviewer's step-by-step solution; O-39 envelope verdicts by statics; O-40 SLS tendon and transfer limits (EN 1992-1-1 7.2(5), 5.10.2.2(5)); O-41 NumPy laws against compiled laws, f_ct options against Table 3.1; O-42 staged analysis balance; O-43 plastic moduli with bars by hand |
| `test_pass8.py::test_O33 … O36` (4) | O-33 section properties of an L-section by hand; O-34 plastic moduli by hand; O-35 state export inside / outside the domain (forces, strain limits); O-36 projections against the dump |
| `test_pass7.py::test_O30 … O32` (3) | O-30 iso-strain snap: five hand cases; O-31 bonded admissible equilibrium: integration to the demand, refusal outside; O-32 figures: artists read back against the arrays and the solved plane |
| `test_R37_R45_pass6.py::test_O24 … O29` (6) | O-24 ageing coefficient: Volterra equation solved by the reviewer; O-25 pivot C by statics; O-26 EN 1992-1-1 (5.46) by hand; O-27 tabulated compliance at its nodes; O-28 tolerance loader; O-29 stress-free casting changes no state |
| `test_O01_published_benchmarks.py::test_ecp_example_6_1[600/2000/5000/10000]` | European Concrete Platform, *Eurocode 2 Worked Examples* (2008), Example 6.1: M_Rd = 2031 / 2524 / 2606 / 1000 kNm (table read from the GeoStru RC-SEC manual, which reproduces it). GenSec (bars `embedded: false`, n_points 200): 2035.4 / 2519.0 / 2582.1 / 991.8 |
| `test_O01_…::test_mosley_example_4_2` | Mosley, Bungey, Hulse, *Reinforced Concrete Design to Eurocode 2*, 6th ed., Ex. 4.2: 284 kNm (value read from the SkyCiv verification page; input data recalled, reproduce 284.4 with the book's formula). GenSec 282.9 (parabola-rectangle closed form 283.0) |
| `test_O02_hand_oracles.py::test_pure_compression`, `test_pure_tension` | closed form, pivot C: −2579.97 kN; 2·A_s·f_yd = 472.06 kN |
| `test_O02_…::test_balanced_point` | hand calculation in the docstring: N = −1006.6 kN, M = 226.5 kNm |
| `test_O02_…::test_pure_bending_against_quadrature_oracle` | independent quadrature oracle 102.44 kNm; mirror symmetry |
| `test_O02_…::test_high_strength_c70_block_coefficients` | closed-form block coefficients of (3.17) for n = 1.45, ε_c2 = 2.4 ‰, ε_cu2 = 2.7 ‰ |
| `test_O03_laws_and_invariants.py::test_ec2_table_3_1[8 classes]` | EN 1992-1-1 Table 3.1 |
| `test_O03_…::test_annex_b_creep_and_shrinkage[18]`, `test_relaxation_3_3_2[3]` | Annex B (B.1)–(B.12), (3.9)–(3.13), (3.28)–(3.30), typed independently |
| `test_O03_…::test_hull_vertices_are_admissible_states[6 examples]` | EN 1992-1-1 6.1 / Fig. 6.1 predicate written by the reviewer |
| `test_O03_…::test_prestressed_slab_against_oracle[4 N levels]` | oracle with the 3.3.6(7) inclined tendon diagram and prestrain |
| `test_O03_…::test_rotation_by_30_degrees_rotates_the_domain` | physical invariant |
| `test_R16_cast_datum_modulus.py::test_O04_two_stage_composite_with_code_modulus` | two-stage composite hand calculation (docstring of `probes/p30_two_stage_composite.py`): topping −3.137 / −1.725 MPa, precast +9.014 MPa |
| `test_R14_sls_after_grout.py::test_concrete_stress_before_grouting_matches_closed_form` | closed form −(P + N)/A = −11.12 MPa |
| `test_O14_O23_pass5_oracles.py` (14), `test_R26_R29_…::test_O17_*` (2), `test_R28_…::test_O16_*`, `test_R30_R33_…::test_O21_*` (2) | O-14 closed-form section properties; O-15 mesh integrals against the polygon; O-16 plastic resistance of steel sections (N_pl, M_pl = f_y·W_pl); O-17 reviewer's M–χ integration and strain plane; O-18 restrained-shrinkage closed form; O-20 synthetic clouds of known concavity; O-21 EN 1992-1-1 Fig. 3.10 and 7.2, EN 10025-2 Table 7; O-22 step-by-step superposition solution of the creep problem; O-23 statics (squash and tensile resistance) |
| `test_O08_O13_history_oracles.py` (6) | O-08 decompression by statics (N_dec = 975 kN, M_dec = 276 kNm); O-09 prestress action by statics, T-section reference point; O-10 biaxial history by statics and 90° rotation; O-11 staged ULS domain against the reviewer's brute-force domain; O-12 eq. (5.46) with eccentricity; O-13 two-zone age-adjusted hand solution and Annex B per zone |
| `test_O05_pretension.py` | statics + compatibility of a bonded pre-tensioned strand: concrete −10.22 MPa, tendon 908.6 MPa |
| `test_R20_interval_sigma_c.py::test_O06_*` (2) | EN 1992-1-1 Annex B, 3.3.2(7), and equilibrium of the loss increments (hand calculation in `probes/q04_interval_hand.py`) |
| `test_R22_sls_cracking.py::test_O07_cracked_state_with_the_cracking_law` | reviewer's integration of EN 1992-1-1 (3.14), brittle in tension: σ_c −12.57 MPa, σ_s 193.6 MPa |
| `test_R15_grout_eps_init.py::test_first_tendon_matches_hand` | linear transformed-section hand calculation, ε_init = 6.860 ‰ |

Published cases: 5 (ECP Ex. 6.1 × 4 axial levels, Mosley Ex. 4.2). Honest limits: the ECP table was read through a third-party page that reproduces it, not from the PDF; the Mosley input data are recalled and validated only by reproducing the published result. No ACI published example was run (nothing ACI-specific is implemented to compare).

## 5. Open questions for the author

1. Is `code: aci318-19` supposed to issue verdicts in this build? (yes/no)
2. Under `code: ntc18`, is there any declaration that gives a class concrete α_cc = 0.85? (yes/no)
3. Is a section meshed with `mesh_method: triangle` meant to be verified biaxially? (yes/no)
4. Is η > 1 meant to be proportional to the exceedance, as the `eta_norm` docstring says? (yes/no)
5. Is `eps_su` the design strain ε_ud (0.9 ε_uk under EN 1992-1-1) rather than ε_uk? (yes/no)
6. Is a tendon without `eps_pe` (passive strand) a legal input? (yes/no)
7. Are the tendons named in one `stress` event meant to be tensioned one after another in list order, with no way to declare them simultaneous? (yes/no)
8. Which `n_points` do you regard as the reference for a verdict? (number — the CLI default 50 loses up to 3.8 %)
9. Will the attained-moment check exist for 3-D domains before a release that verifies prestressed sections? (yes/no)
10. Is a pre-existing tendon of a `retrofit` meant to carry its prestrain on the section entry (`eps_pe`) in addition to `sigma_pe` in the event? (yes/no)

## 6. Future evolutions (not in the code) and implementation guidelines

Listed against the project description; none of these is a defect of the snapshot. Order = suggested order of work. Items 1 – 3 should precede any new feature: they are the hand-over defects of section 3.

1. **One state object across engines.** R-14 … R-23 and R-39 share one cause: each engine rebuilds the section state from its own inputs. Guideline: a single immutable `SectionState` (per-element mechanical datum, active set, bonded flag, age) is the only thing a driver may return and the only thing a stage, an interval or the SLS walk may consume; add one invariant test per hand-over — "integrate(state, plane) equals the cumulative external demand" — run after every event of every example.
2. **Verdict = inside ∧ solved ∧ attained.** R-1, R-2, R-7, R-12, R-17, R-40. Guideline: one function issues verdicts; η for exterior points from the ray metric (uncapped); `eta_norm` renamed as a depth index (R-41) or dropped from summaries; NaN/None is a failure; the attained check extended to 3-D before prestressed sections are verified biaxially.
3. **Element removal.** R-39. Guideline: deactivation changes the active set only; the next equilibrium at unchanged external demand redistributes by itself. A release action exists only if the user declares where the force goes.
4. **Code providers complete or absent.** R-3, R-4, R-42. Guideline: `capacity_envelope` for ACI (φ as a function of ε_t, 0.80/0.85 axial cap) applied per cloud point *before* the hull; γ_P, α_cc, pivot rule all served by the code object; no module-level normative constants; `custom` asks for each value.
5. **Materials named in the project description but absent**: timber, FRP/carbon, generic elastic-brittle. Guideline: they need no new solver — a law (σ(ε), tangent, strain limits, tension/compression asymmetry) plus a bulk or point element. Make `tabulated` and `elastic` reachable from YAML first (R-10); then FRP as a point/strip element with a declared debonding strain limit (the limit is the normative part: user- or code-supplied, never default); timber as bulk with separate f_c, f_t and a declared k_mod/γ_M route.
6. **Initial strain of added elements (plating, FRP on a loaded section).** The mechanism exists (`eps_override`, casting datum). Guideline: one sign convention for every "strain at installation" key, stated in the YAML reference (R-44), and a helper that reads the datum from a named stage instead of numbers typed by hand.
7. **Cracked SLS.** R-22: the service walk is always uncracked. Guideline: the cracked branch already converges when the law is supplied (O-07); select it per zone from the declared f_ct and report which branch was used; then crack width (EN 1992-1-1 7.3.4) as a post-processor of the cracked state (σ_s, ρ_p,eff, s_r,max) — it needs bar diameters and cover, which the section already holds.
8. **Shear, torsion, interface slip.** Not present. Guideline: keep them out of the fibre solver. (a) Shear/torsion resistance as code-provider post-processors fed by the converged state (z, σ_cp, ε_x at mid-depth for MCFT-type rules); (b) longitudinal shear flow at an interface from the difference of the axial force of the part beyond the interface between two states (ΔF/Δx needs the user's Δx or V: q = V·S/I only in the elastic range) — the staged engine already gives the force of each zone; (c) partial interaction (slip) is a different kinematics (two planes + a slip law): a separate solver, not a flag.
9. **Prestress.** Simultaneous jacking of several tendons (R-32), time-aware driver (losses between jacks), unbonded tendons at ULS with a declared Δσ_p, deactivation in SLS, tendons in exports and in ideal properties (R-43, R-45).
10. **Domain generation.** Sampling of cracked states for unreinforced or lightly reinforced sections (known item, quantified in section 2); exact slice at N by interpolation along the meridians of the cloud instead of a band (R-37).
11. **Output.** A machine-readable record per verdict (demand, state, domain hash, n_points, tolerances) so that a result can be re-checked without re-running; headers and units tested by a round-trip test (R-45).
12. **GUI.** Out of scope here. Guideline for the rewrite: the server must call the same verdict function as the CLI (item 2) and `generate_mx_my`, never `slice_mx_my_at_N` (R-37); reject non-finite input at the boundary (R-35).


## 7. How to use this review — plan and method for the fix campaign

This section turns the 61 findings into a campaign whose end state is a **bedrock**: a code base where every physical and contractual invariant is written down as a test, every statement is executed by a checked case or listed as unreachable, and every new feature starts from that state. It was written blind, like the rest of the review: it does not know the project's own phase or ratification protocol, and should be fitted into it. Order and grouping are recommendations; the decisions in 7.4 are the author's.

### 7.1 What is in `review/` and how to read it

| path | what it is | how to use it |
|---|---|---|
| `REVIEW_GenSec.md` | this report: baseline (§1), coverage (§2), findings (§3), oracles (§4), open questions (§5), future evolutions (§6), this guide (§7) | read §1 bottom line, then §3 table; open a finding only when you work on it |
| `findings/R-*.md` | one file per finding: **Claim**, **Evidence** (command + numbers), **Confidence**, **Falsification** (what would prove it wrong), **Affected outputs** | the Falsification line is the acceptance criterion of the fix |
| `TRACKER.csv` | one row per finding: severity, work package, decision needed, reproducer test(s), evidence probes, status | the campaign's single source of status; open it in a spreadsheet |
| `tests/test_R*.py`, `tests/test_pass*.py::test_R*` | **reproducers**: assert the *correct* behaviour, so they fail today (84) | a fix is done when its reproducer passes |
| `tests/test_O*.py`, `tests/test_pass*.py::test_O*` | **oracles**: independent references that pass today (122) | must stay green through the whole campaign; never edited to match the code |
| `oracles/gs.py` | the reviewer's reference integrations and helpers (`ref_M`, strip integration, `run_cli`, `verify`) | reuse for new oracle tests |
| `probes/*.py` + `.stdout.txt` | evidence scripts and their recorded output | rerun to see a finding live; not tests |
| `baseline/closure/` | coverage closure: `CLOSURE.md` (per-module table, 17 unreachable statements with proofs), `coverage_lines.json`, case records `*.json` | the coverage gate of 7.6 starts from here |

Certainty tags: `[Certain — source]` = reproduced by the cited command; `[Likely]` = inferred, with the check that would settle it. Treat `[Likely]` items as hypotheses to confirm before fixing.

### 7.2 The bedrock: invariants to make permanent

Each fix should leave behind a test of the invariant it restores, not only of the case it repairs. The findings group under nine invariants:

| # | invariant | findings that break it today |
|---|---|---|
| I1 | **No silent input**: every key is declared, known and typed; nothing normative is defaulted; malformed input ends in a message naming the key | R-8, R-9, R-31, R-33, R-42, R-47, R-48, R-51, R-53, R-58, R-59, R-10 |
| I2 | **One strain limit, one meaning**: the admissibility test and the constitutive law agree at the limit (closed interval, stress at the limit = the law's value there) | R-55, R-11 |
| I3 | **Laws and tables equal the cited clause**, and code-specific factors live only in the code provider | R-3, R-4, R-30, R-36, R-42 |
| I4 | **Domain membership is physical**: a demand is inside iff an admissible equilibrium state exists; the hull is an approximation checked against that test, never the definition | R-12, R-5, R-37, R-54, R-28, R-55 |
| I5 | **One utilisation ratio, defined once**: η < 1 ⇔ inside, η = 1 on the boundary, monotone along a ray, finite and meaningful outside; every verdict is derived from it | R-1, R-2, R-6, R-7, R-35, R-40, R-41, R-52, R-17, R-27 |
| I6 | **Every reported state is in equilibrium** with the demand it reports, after every event (cast, stress, grout, interval, retrofit, deactivate) | R-14, R-15, R-16, R-18, R-19, R-21, R-23, R-39 |
| I7 | **Each force is counted once**: a prestress is either a demand-side action or a section pre-strain, at every stage, cumulatively | R-56, R-38, R-39, R-15 |
| I8 | **Service analyses state their model**: cracked/uncracked, modulus source, creep stress source | R-20, R-22, R-25, R-16, R-44 |
| I9 | **Outputs say what was computed**: labels, units, figures, API rows and documentation match the numbers | R-13, R-34, R-43, R-45, R-46, R-49, R-50, R-57, R-60, R-24, R-26, R-29 |

### 7.3 Work packages and order

Order follows dependencies, not only severity: inputs before laws, laws before domains, domains before verdicts and history, outputs last. Within a package, S1 first.

| WP | content | findings (S1 in bold) | depends on | exit criterion | size [Guess] |
|---|---|---|---|---|---|
| **WP0 — Harness** | import the review suite into the repository (7.6); make the existing baseline green (R-0); tracker in place | R-0 | — | CI runs: repo tests green, oracles green, reproducers `xfail(strict=True)` | S |
| **WP0b — Safety stops** | temporary refusals that turn the worst wrong verdicts into explicit errors until the real fix lands: refuse `code: aci318-19` until φ is applied (R-3), refuse `mesh_method: triangle` with a My demand (R-5), refuse NTC class concrete without α_cc (R-4), make a failed anchored combination fail the run (R-17), never report "verified" for a demand with η undefined or > 1 (R-1, R-40, R-47) | **R-1, R-3, R-4, R-5, R-17**, R-40, R-47 | WP0 | no S1 path ends in "verified" silently | S |
| **WP1 — Input contract** | strict schema for every block (unknown key → refusal), no defaults for normative or physical parameters, typed errors | R-8, R-9, R-10, R-31, R-32, R-33, R-42, R-47, R-48, R-51, R-53, R-58, R-59 | WP0 | I1 tests; the 1120-document mutation sweep of R-51 gives only named refusals | M |
| **WP2 — Laws, tables, meshing** | limit semantics (D6), hardening branch, code factors in providers, EN 10025 / strand tables, zone assignment by clipped area | **R-3, R-4, R-11, R-55**, R-28, R-30, R-36, R-54 | WP1 | I2, I3 tests; zone areas exact to a declared tolerance | M |
| **WP3 — Domain and verdicts** | domain built and checked against admissible equilibrium; one η (D1); contour at N by solving, not by banding; ultimate points on the limit | **R-1, R-2, R-5, R-7, R-12, R-37**, R-6, R-17, R-24, R-26, R-27, R-29, R-35, R-40, R-41, R-52 | WP2 | I4, I5 property tests over the 15 examples + over-prestressed and plain-concrete cases | L |
| **WP4 — Construction history and SLS** | one state model carried through every event; equilibrium check after each event; ledger as the only bookkeeper of prestress (staged combinations included); SLS model declared (D4) | **R-14, R-15, R-16, R-18, R-21, R-22, R-38, R-39, R-56**, R-19, R-20, R-23, R-25, R-34, R-44 | WP3 | I6, I7, I8 tests on the nineteen hand cases of passes 2 – 4 | L |
| **WP5 — Outputs, API, CLI, documentation** | labels, exports, figures, API rows, documented commands; remove or wire the uncalled code of R-50 | R-13, R-43, R-45, R-46, R-49, R-50, R-57, R-60 | WP3, WP4 | I9 tests; every documented command runs in CI | M |

Sizes are relative (S < M < L) and assume one developer; they are not estimates of calendar time.

### 7.4 Decisions to take before coding

| ID | question | findings | options (first = reviewer's recommendation) |
|---|---|---|---|
| D1 | definition of the utilisation ratio | R-2, R-7, R-37, R-41 | (a) ray from a declared reference state that is verified to be inside (e.g. the permanent-load state), η = |d| / |d_boundary|, with "no reference inside" a refusal; (b) keep `eta_norm` but rename it and stop deriving verdicts from it |
| D2 | where code factors live | R-3, R-4, R-11, R-36, R-42 | (a) a code provider object supplies φ, α_cc, γ, γ_P, table values; the engine never names a code; (b) per-material declarations only, no provider |
| D3 | defaults policy | R-9, R-33, R-54 | (a) none: every parameter declared, the loader refuses omissions; (b) a declared `defaults:` block in the YAML, echoed in the output |
| D4 | service model | R-22 | (a) cracked analysis with the declared tension law, refusal when the law is absent (detail in 7.4.1); (b) uncracked only, with a refusal past the cracking moment |
| D5 | history semantics | R-32, R-38, R-39 | (a) simultaneous jacking declared explicitly; `analyze` refuses anchored combinations or replays the history; deactivation releases the element force as an action; (b) document the current behaviour as the contract |
| D6 | strain limit semantics | R-55 | (a) closed interval: σ(ε_lim) = law value, rupture only beyond ε_lim·(1 + tol) with the **same** tol as admissibility; (b) open interval with templates placed at ε_lim·(1 − tol) |

#### 7.4.1 D4 in detail — the concrete tension law declared in every SLS check

Basis: EN 1992-1-1 7.1(2) — a section is taken as uncracked while the flexural tensile stress does not exceed f_ct,eff, cracked beyond; f_ct,eff may be f_ctm or f_ctm,fl, consistently with the minimum-reinforcement calculation.

**What every SLS check declares** (no value derived or defaulted by the engine):

| item | content | why |
|---|---|---|
| tension law | `none`: σ = 0 for ε > 0 (fully cracked from the first tensile strain); `brittle`: σ = E·ε for ε ≤ f_ct,eff / E, then σ = 0, no softening | the state solved depends on it; R-22 shows the uncracked default understates the bar stress about 5.6 times |
| f_ct,eff | a number in MPa with its source (e.g. "f_ctm, EN 1992-1-1 Table 3.1", "f_ctm,fl (3.23)", a reduced value for early age or restraint) | normative choice, so declared; same value as used for the minimum reinforcement |
| tension modulus | the modulus of the same check: E_cm (short term) or E_c,eff = E_cm / (1 + φ) (long term) | keeps ε_cr = f_ct,eff / E consistent with the compression side |
| compression law in service | linear with the declared modulus, or (3.14) | already declared through `moduli`; to be stated in the same block |

**Engine behaviour:**
- the cracked equilibrium is solved with the declared law (the solver already does this when it receives `ServiceConcrete` with its brittle `fct_eff` branch; the defect of R-22 is only that the YAML route cannot pass it);
- crack memory across stages and timeline steps: a fibre cracked at one stage stays cracked (stored mask in the section state), otherwise I6 fails on unloading;
- the output states: cracked yes / no, largest tensile strain against ε_cr, the law and f_ct,eff used;
- refusal when the law is not declared, even if no fibre ends in tension, so that the input stays explicit every time.

**Not a fibre law:** tension stiffening of EN 1992-1-1 7.4.3, eq. (7.18), interpolates deformations (curvature, deflection, crack width) between states I and II; it gives no fibre stress and does not belong in the stress checks of 7.2. It can be added later as a member-level quantity [Likely — the clause defines the deformation parameter α, not σ].

**Possible input shape** (proposal; the current grammar has no such key):

```yaml
sls:
  moduli: {base: 32837.0}
  concrete_tension:
    law: brittle            # none | brittle — required
    fct_eff: 2.9            # MPa — required when law = brittle
    source: "EN 1992-1-1 7.1(2): fct_eff = fctm (Table 3.1)"
```

**Acceptance oracle:** the R-22 beam (300 × 500, 4 φ20 at d = 450, C30, N = 0, M = 100 kNm). With `brittle`, f_ct,eff = f_ctm: σ_s = 193.6 MPa, σ_c = −12.57 MPa, x = 131.5 mm (reviewer's integration of (3.14), `probes/q09_cracked_sls.py`), within 0.5 %. With `none`: about 195.4 / −12.8 MPa (classical linear cracked section, hand). Today: 34.7 MPa in the bars and +7.17 MPa of concrete tension, verified (`probes/q10_cracked_sls_run.py`).

### 7.5 Method — the loop for one finding

1. **Read** the finding file; copy its Falsification line into the tracker `notes` as the acceptance criterion.
2. **Reproduce**: run the reproducer (`pytest review/tests/... -k <name>`) and, if needed, the evidence probe. It must fail for the reason stated. If it does not, mark the row `cannot-reproduce` and stop.
3. **Locate the root cause**, not the symptom: open the other findings of the same invariant (7.2) — several are the same defect seen from different outputs (e.g. R-1/R-2/R-7/R-41; R-14/R-15/R-18/R-23).
4. **Write the invariant test** first (property over several sections, not one case), next to the reproducer. Use `oracles/gs.py` for references; the code is never its own oracle.
5. **Fix** the root cause. No fallback, no default; a case the fix does not handle must be refused with a message.
6. **Run**: the reproducer passes, all oracles pass, the repo suite passes, coverage does not drop (7.6). If an existing project test now fails because its expected number was wrong, change it only with the reference it now matches written in the test.
7. **Document**: docstring and user docs of the changed behaviour, changelog line `Fix R-n: …`, tracker row → `fixed`, commit hash, test that verifies it.
8. **Review the diff against the finding's Affected outputs**: every listed output re-checked once.

Definition of done for a finding: steps 2 – 8 complete, the `xfail` marker removed, and the tracker row `fixed` with commit and test. A finding closed by a refusal (WP0b) stays `mitigated` until the real fix.

### 7.6 Tooling

**Bring the suite into the repository** (WP0):

```text
mkdir -p tests/review && cp -r review/tests/* review/oracles tests/review/
# in each reproducer: @pytest.mark.xfail(strict=True, reason="R-n")
# strict=True: when a fix makes it pass, CI fails until the marker is removed — no silent closure
```

**CI gates** (every merge request):
1. project tests green; 2. oracle tests green; 3. reproducers: `xfail` strict; 4. coverage gate (below); 5. every command in `docs/user_guide/*.rst` executed (R-57).

**Coverage gate**: statement coverage of `src/gensec` with the review suite and probes must stay at "executed + listed unreachable = 100 %". The list is `review/baseline/closure/CLOSURE.md`; a new unreachable statement needs a written proof in that list, a removed one leaves it. Command used for the closure (several hours; duration not measured in one run [Guess]):

```text
pip install coverage
echo "[run]
source = src/gensec
parallel = True
" > /tmp/covrc
export COVERAGE_PROCESS_START=/tmp/covrc PYTHONPATH=src MPLBACKEND=Agg
python -m pytest review/tests -q -p no:cacheprovider -o addopts=""
for p in review/probes/*.py; do python -m coverage run --rcfile=/tmp/covrc "$p"; done
python -m coverage combine && python -m coverage report --skip-covered
```

Use branch coverage as the next target after the campaign (statement coverage is complete; path coverage is not).

**Tracker**: `TRACKER.csv` columns `status` (open / in-progress / mitigated / fixed / wont-fix / cannot-reproduce), `fixed_in_commit`, `verified_by`. A `wont-fix` needs a sentence in the user documentation stating the limitation.

### 7.7 Couplings and traps

- **Numbers will move.** R-55 (limit semantics), R-11 (hardening), R-4 (α_cc) and R-54 (zone areas) change domains; expected values in project tests that were taken from GenSec itself will break. Re-derive them from a reference, never re-record them from the new output.
- **Fix families together.** η family (R-1, R-2, R-7, R-41, R-52, R-35); state family (R-14, R-15, R-18, R-19, R-23, R-21); domain family (R-12, R-37, R-55, R-5); input family (R-8, R-9, R-51, R-59). Fixing one member alone tends to move the defect to another output.
- **Safety stops first.** WP0b costs little and removes the silent wrong "verified" while WP3 – WP4 are in progress.
- **Under-sampling is a known item**, not a finding: domain tests need tolerances tied to `n_points`; the closure probes show the size (≤ 0.2 % uniaxial at n_points = 200, ≈ 1 % biaxial, larger near N_min).
- **Blind-review limits**: the GUI and visual rendering were not judged; combinations of branches were not tested; the project's own design documents were not read.

### 7.8 Bedrock checklist (end of campaign)

- [ ] 84 reproducers pass, no `xfail` left; 122 oracles still pass.
- [ ] I1 – I9 each covered by a property test over more than one section.
- [ ] Coverage: executed + listed unreachable = 100 %; branch coverage measured and published.
- [ ] Loader: unknown key, missing parameter, malformed block → named refusal (mutation sweep clean).
- [ ] Every documented command and example runs in CI.
- [ ] Tracker: every row `fixed` or `wont-fix` with a documented limitation.
- [ ] A new feature starts with: invariant stated (7.2 style), oracle written, reproducer of the missing behaviour, then code.
