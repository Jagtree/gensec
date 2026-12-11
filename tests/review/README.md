# REVIEW_02 suite

Imported in Phase 42 (H-1) from `audit/20261117/review_GenSec.zip`
(`review/tests`, `review/oracles`, `review/probes`,
`review/baseline/closure/CLOSURE.md`). The report is
`audit/20261117/REVIEW_GenSec.md`; the campaign plan is
`audit/20261117/ROADMAP_POST_REVIEW_02.md`; the status of each finding is
`audit/20261117/TRACKER.csv`.

| Path | Content |
|---|---|
| `suite/test_O*`, `suite/test_pass*::test_O*`, other non-registered tests | **oracles**: independent references. They pass and must stay green. Never edit one to follow the code. |
| `suite/_xfail_registry.py` | the **reproducers** (84 on 2026-11-26), applied as `xfail(strict=True, reason="R-n")` by `suite/conftest.py` |
| `oracles/` | the reviewer's reference integrations and helpers |
| `probes/` | the evidence scripts the tests import (`.py`, `.yaml`, `.npy`, `.json`); their recorded `.stdout.txt` stay in the zip |
| `baseline/closure/CLOSURE.md` | coverage closure of the review (read by O-61) |

Run alone: `pytest -m review` from the repository root (paths are relative to
the root). Run time ≈ 35 min on the development machine.

## Closing a finding

1. The fix makes the reproducer pass, so the run fails as XPASS(strict).
2. In the same commit, remove the entry from `suite/_xfail_registry.py` and
   set the row of `audit/20261117/TRACKER.csv` to `fixed` (commit, test).

A finding stopped by a refusal (Phase 42 safety stops) stays `mitigated` and
keeps its entry unless its reproducer asserts exactly that refusal.

## Environment adaptations (the only edits to the reviewer's files)

| File | Change | Reason |
|---|---|---|
| all files | `review/probes/` → `tests/review/probes/` in path literals and docstrings | new location |
| `suite/test_R37_R45_pass6.py` | `ROOT` goes up three levels instead of two | the suite is one level deeper |
| `suite/test_pass12.py` (O-61) | `open(..., encoding="utf-8")` | on Windows the default encoding is cp1252 and `CLOSURE.md` is UTF-8 |
| `suite/conftest.py` | rewritten: `review` marker, xfail registry, `timeout(900)` per test | the review ran with `--timeout=900`; the project default is 60 s |
| `suite/_xfail_registry.py`, `suite/test_xfail_registry.py` | new | registry and its consistency check |
| `suite/conftest.py` | autouse fixture: snapshot of the `gensec`/`scipy`/`shapely` module and class namespaces, replaced names restored after each review test | the probes patch library functions in place (q21 via test_R23 never restores `posttension.grout_selfconsistent`); alone that was harmless, inside the project suite it leaked into test_phase12_p3_closure ×2 and test_phase40 F-2 (`KeyError: 'modmap'`) |

## Input adaptations of Phase 44 (A-6: no key optional, no library default)

Ratified by the user on 2026-12-07 (roadmap 02, A-6).  Only **inputs** are
edited, and only to write the value that was implicit until Phase 44; no
expectation, assertion or tolerance is touched.  Per file, the keys
written (count of insertions in parentheses):

| Key written (value that was implicit) | Files |
|---|---|
| `embedded: true` on bars / tendons (YAML and library `RebarLayer` / `Tendon`) | `oracles/gs.py` (`rect_yaml`: `embedded=None` now writes `true`), `probes/R1_exterior.yaml`, `R_eta2d_origin.yaml`, `R_my_legacy_auto.yaml`, `R_my_legacy_nfx1.yaml`, `R_my_triangle.yaml`, `v06_deact_Q1.0/2.5/4.0.yaml`, `s05_analyze_input.yaml`, `c14_state_integrator.py`, `c16_loader.py`, `c20_geometry.py`, `p02_materials.py`, `p05_biaxial.py`, `p06_eta2d_missing.py`, `p11_rotation.py`, `p12_my_dropped.py`, `p28_concentric_tendon.py`, `q09_cracked_sls.py`, `q33_staged_uls_reinforced.py`, `s03_moment_curvature.py`, `s08_bulk_prestrain.py`, `u04_mesh_default.py`, `v05_deactivation.py`, `v12_custom_pivot.py`, `v16_exports.py`, `x01_uncalled_physics.py`, `y06_line_section.py`, `y11_loader_features.py`, `z09_misc_features.py`; `suite/test_O03_laws_and_invariants.py`, `test_R03_aci_nominal_strength.py`, `test_R04_ntc_class_concrete.py`, `test_R05_triangle_mesh_drops_my.py`, `test_R06_eta2d_available.py`, `test_R08_silent_keys.py` (the misspelt-key mutation now searches `material: s, embedded: true}`, the fragment `rect_yaml` writes) |
| `My_kNm: 0.0` (and `Mx_kNm: 0.0` where absent) on demands and inline envelope members, YAML and request dicts | `probes/R17_anchored_fail.yaml`, `v06_deact_Q*.yaml`, `s05_analyze_input.yaml`, `c11`, `c12`, `c14`, `c16`, `c17`, `c21`, `c22`, `c23`, `p14`, `p28`, `p30`, `q01`, `q02`, `q06`, `q09`, `q14`, `q22`, `q27`, `q28`, `q30`, `s03`, `s06`, `s08`, `s09`, `s10`, `s15`, `u02`, `u03`, `u04`, `v05`, `v12`, `v13`, `v19`, `w06`, `x01`, `x06`, `x09`, `x11`, `y02`, `y03`, `y08`, `y12` (probes); `suite/test_O14_O23_pass5_oracles.py`, `test_R30_R33_tables_and_inputs.py`, `test_pass12.py`.  Search fragments of `.replace()` calls are rewritten with the same key, so every mutation still finds its target (checked: 0 fragments that matched a document before and match none after) |
| `mesh_method: grid` on `shape:` sections, YAML and library `GenericSection` | `probes/R17_anchored_fail.yaml`, `c20`, `p17`, `p30`, `q22`, `q28`, `q29`, `q30`, `s09`, `s10`, `u04`, `v13`, `w06`, `z09`; `suite/test_R30_R33_tables_and_inputs.py`, `test_pass11.py` |
| `relaxation_class: 2` on `ec2` / `ntc` loss models; `cement_class="N"`, `RH=70.0`, `relaxation_class=2` on library `EC2RheologicalModel` / `EC2Code.rheological_model` | `probes/c02_base_codes.py`, `c03_rheology_ec2props.py`, `c10_timeline.py`, `p16_annexB.py`, `q02_interval.py`, `q11_cracked_sls_rheology.py`, `q22_interval_composite.py`, `q24_interval_between_jacks.py`, `z03_materials_direct.py` (line 50; line 64 left as written: it now prints the refusal); `suite/test_O03_laws_and_invariants.py` |
| `Ep`, `ls="F"`, `NA="EC2"`, `eps_ud_factor=0.9` on library `fbpren`; `eps_pe=0.0`, `bonded=True` on library `Tendon` | `suite/test_O14_O23_pass5_oracles.py` (O-21), `probes/c20_geometry.py` and the library calls listed above |
| `n_steps: 100` with `chi: from_J` | `probes/v09_aging_coefficient.py` (O-24) |
| `compression_pivot: none` on the `code: custom` tabulated material (D0-2) | `suite/test_R10_tabulated_yaml.py` (A6-7; R-10 removed from the registry) |

## Input adaptations of Phase 44, part B

| Item | Key written (value that was implicit) | Files |
|---|---|---|
| L-2 (R-11) | `eps_uk` on every `type: steel` and `Steel(...)`, equal to `eps_su` (the law of Phases 39-43: the hardening line ended where it was cut) | `oracles/gs.py` (`rect_yaml(euk=None)` writes `esu`), `probes/R1_exterior.yaml`, `R_eta2d_origin.yaml`, `R_my_legacy_auto.yaml`, `R_my_legacy_nfx1.yaml`, `R_my_triangle.yaml`, `s05_analyze_input.yaml`, `v06_deact_Q*.yaml`, `c01`, `c07`, `c14`, `c16`, `p02`, `q09`, `q33`, `s03`, `s08`, `s09`, `s10`, `u04`, `v05`, `v08`, `v12`, `v16`, `v19`, `z09` (probes); `suite/test_R03_aci_nominal_strength.py`, `test_R04_ntc_class_concrete.py`.  `probes/x10_material_rest.py`: the mutation `k_hardening 1.0 -> 1.08, eps_su 0.01 -> 0.05` carries `eps_uk` along (`0.01 -> 0.05`), the former law |
| L-2 (R-11) | `euk=0.075` in the reproducer's `rect_yaml` call | `suite/test_R11_steel_hardening_ec2.py`: the class C strain at maximum load its own docstring states (eps_uk = 7.5 %); the expectation (443.97 MPa) is untouched |
| L-7 (R-30) | `young=200000.0` on `Steel_EN10025_2(...)` (the former default; the class stores it and derives nothing from it) | `probes/c01_materials_small.py`, `probes/s07_tables.py`, `suite/test_R30_R33_tables_and_inputs.py` |

Registry after Phase 44: 51 -> 45 (closed: R-10, R-55, R-11, R-28 x2, R-54).

## Input adaptations of Phase 45

| Item | Key written (value that was implicit) | Files |
|---|---|---|
| N-2 | `thin_cast_in_place: false` on concrete materials under `code: ntc18` (the member reduction of NTC 2018 §4.1.2.1.1.1–2 was not applied before Phase 45) | `suite/test_R04_ntc_class_concrete.py` (the refusal it meets is still the one of `NA` under ntc18), `probes/p02_materials.py` (ntc18 rows only), `probes/y10_codes_and_base.py` (`per_code("ntc18")` only) |
| N-4 | `gamma_m: 1.0` on `type: tabulated` materials (the table was the design law; since Phase 45 it is the characteristic curve and the factor is declared, decision of 2026-12-10) | `suite/test_R10_tabulated_yaml.py`, `probes/p17_two_stage.py` |

## Input adaptations of Phase 46

| Item | Key written (value that was implicit) | Files |
|---|---|---|
| F-1 | `fct` of the custom concrete law renamed `fctm` (same value; the key now says which tensile strength it is, decision of 2026-12-10; `fctm` on every existing row, user decision of 2026-12-11).  Search fragments of `.replace()` calls rewritten with the same key (`"fct: 0.0, Ec: 0.0"` -> `"fctm: 0.0, Ec: 0.0"`, and their replacements); checked: the same 8 fragments match no document before and after, none of them about `fct` | `oracles/gs.py` (`rect_yaml`), `probes/R17_anchored_fail.yaml`, `R1_exterior.yaml`, `R_eta2d_origin.yaml`, `R_my_legacy_auto.yaml`, `R_my_legacy_nfx1.yaml`, `R_my_triangle.yaml`, `s05_analyze_input.yaml`, `v06_deact_Q1.0/2.5/4.0.yaml`, `c11`, `c14`, `c16`, `c18`, `p03`, `p30`, `q14`, `q28`, `q30`, `s03`, `s06`, `s08`, `s09`, `s15`, `u04`, `v05`, `v12`, `v13`, `v16`, `v19`, `w06`, `x01`, `x10`, `y08`, `z03` (line 81 only; line 30 is the argument list of a compiled kernel, not an input) (probes); `suite/test_O14_O23_pass5_oracles.py`, `test_R03_aci_nominal_strength.py`, `test_R30_R33_tables_and_inputs.py`, `test_pass9.py` |
| E-7 | `output.domain_resolution` (Phase 46, no default): `n_points: 50` (the former `--n-points` default of `gensec run`; the oracles that call `gs.verify` pass their own `n_points` and are not affected), `n_angles: 36` (the fixed meridians), `n_angles_mx_my: 144` (the loader's former default, read by `gs.verify` through the output flags); the former `output.n_angles_mx_my` moves into the block.  Every review section is biaxial by geometry (G-1). | `oracles/gs.py` (`RECT_YAML`), `probes/*.yaml` and every probe that writes a document (`materials:` block), `v13`, `y11` (flow `output` blocks), `v16`, `y01` (block `output`); found by the review run after E-4 (two reds, the documents build their `output` block themselves): `y13` (replaces the `output` block of `v16`: the same three values) and `suite/test_R12_hull_fills_concavity_3d.py` (cuts the example before `demands:`, dropping its `output`: `n_points: 200`, the value the test passes to `gs.verify`); found by the closure baseline rewritten in the POST suite: `c14` (`Yy` makes the biaxial document of `s03` uniaxial, so its block takes the uniaxial form `{n_points: 50}`) |
