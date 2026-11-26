# Coverage closure — GenSec source tree (pass 12)

Statements: **12353**. Executed by the review's probes and tests: **12336** (99.86 %). Proven unreachable: **17** (0.14 %). Unaccounted: **0**.

Measurement: coverage 7, subprocess hook, every probe in `tests/review/probes/` and every test in `review/tests/` combined (`/home/claude/covdata/.cov`, contexts on). Pass-12 cases: 731 recorded in `closure/*.json` (expectation met: all), of which 64 use fault injection.

## Per module

| module | statements | executed | unreachable (proof below) |
|---|---|---|---|
| `__init__.py` | 8 | 8 | 0 |
| `__main__.py` | 2 | 2 | 0 |
| `_about.py` | 2 | 2 | 0 |
| `_version.py` | 11 | 11 | 0 |
| `api.py` | 454 | 454 | 0 |
| `cli.py` | 443 | 441 | 2 — lines 178, 179 |
| `geometry/__init__.py` | 5 | 5 | 0 |
| `geometry/fiber.py` | 39 | 39 | 0 |
| `geometry/geometry.py` | 272 | 272 | 0 |
| `geometry/primitives.py` | 63 | 63 | 0 |
| `geometry/properties.py` | 314 | 312 | 2 — lines 601, 787 |
| `geometry/section.py` | 12 | 12 | 0 |
| `io_yaml.py` | 749 | 748 | 1 — lines 3272 |
| `materials/__init__.py` | 10 | 10 | 0 |
| `materials/base.py` | 338 | 338 | 0 |
| `materials/codes.py` | 253 | 253 | 0 |
| `materials/concrete.py` | 130 | 130 | 0 |
| `materials/ec2_bridge.py` | 61 | 61 | 0 |
| `materials/ec2_properties.py` | 149 | 149 | 0 |
| `materials/elastic.py` | 30 | 30 | 0 |
| `materials/en10025_properties.py` | 30 | 30 | 0 |
| `materials/prestress_properties.py` | 50 | 50 | 0 |
| `materials/rheology.py` | 240 | 240 | 0 |
| `materials/service_concrete.py` | 68 | 68 | 0 |
| `materials/steel.py` | 253 | 253 | 0 |
| `materials/tabulated.py` | 56 | 56 | 0 |
| `materials/verification_limits.py` | 86 | 85 | 1 — lines 576 |
| `output/__init__.py` | 7 | 7 | 0 |
| `output/_polydraw.py` | 41 | 41 | 0 |
| `output/export.py` | 213 | 213 | 0 |
| `output/geometry_plot.py` | 263 | 263 | 0 |
| `output/plots.py` | 751 | 749 | 2 — lines 331, 332 |
| `output/report.py` | 108 | 108 | 0 |
| `output/sls_state_plots.py` | 48 | 48 | 0 |
| `output/state_plots.py` | 83 | 83 | 0 |
| `output/summary.py` | 199 | 199 | 0 |
| `output/timeline_dump.py` | 280 | 280 | 0 |
| `output/timeline_projections.py` | 125 | 125 | 0 |
| `server.py` | 123 | 123 | 0 |
| `solver/__init__.py` | 5 | 5 | 0 |
| `solver/analysis.py` | 223 | 222 | 1 — lines 419 |
| `solver/capacity.py` | 944 | 943 | 1 — lines 2684 |
| `solver/check.py` | 475 | 474 | 1 — lines 474 |
| `solver/convexity.py` | 77 | 76 | 1 — lines 215 |
| `solver/integrator.py` | 888 | 888 | 0 |
| `solver/losses.py` | 355 | 355 | 0 |
| `solver/posttension.py` | 533 | 531 | 2 — lines 2561, 2565 |
| `solver/prestress_ledger.py` | 166 | 166 | 0 |
| `solver/prestress_transfer.py` | 125 | 125 | 0 |
| `solver/section_state.py` | 431 | 431 | 0 |
| `solver/sls.py` | 729 | 726 | 3 — lines 2922, 2960, 2979 |
| `solver/timeline.py` | 864 | 864 | 0 |
| `solver/timeline_run.py` | 88 | 88 | 0 |
| `tolerances.py` | 81 | 81 | 0 |

## Unreachable statements (17) — proofs

| location | statement | proof |
|---|---|---|
| `materials/verification_limits.py:575-576` (`ec2_stress_limits`) | `if key == "fct_eff": _refuse_fct_eff()` inside `for key in overrides` | Line 572 raises when `"fct_eff" in overrides`; the loop at 574 is reached only when it is not, so `key == "fct_eff"` is never true. |
| `geometry/properties.py:600-601` (`compute_section_properties`) | `if A_p <= 0.0: raise` | Line 584 refuses empty and invalid polygons; `_polygon_moments_about_origin` orients the ring (a clockwise square gives +1.0, `probes/c04`); a valid non-empty shapely polygon has positive area. |
| `geometry/properties.py:786-787` (`compute_kern_polygon`) | `if L < 1e-12: continue` | The loop runs over consecutive vertices of `polygon.convex_hull.exterior` (line 765); shapely's convex hull has no repeated consecutive vertices, so no edge has zero length. |
| `solver/convexity.py:214-215` (`measure_concavity`) | `if h is None: continue` | The slices are taken in `[N_lo + 2 band, N_hi - 2 band]`, strictly inside the N range of the hull (line 207); a convex polygon crosses every interior vertical line twice, so `_hull_M_at_many` returns both bounds. A collinear cloud is refused earlier by `ConvexHull`. |
| `solver/check.py:473-474` (`DomainChecker.boundary_point_along_ray`) | `if not np.isfinite(eta): raise` | Line 462 refuses when the origin is outside the hull and the zero direction is refused before; from an interior origin every ray leaves a bounded convex hull at a finite positive t, so `eta = 1/t` is finite. |
| `solver/analysis.py:417-419` (`AnalysisEngine.compute_eta`) | `else: return {"eta": 0.0, …}` after 20 doublings | Reached only if the demand scaled by 2²⁰ is still feasible. Feasibility requires `solve_equilibrium` to converge and the strains to be within limits; a demand 10⁶ times a non-zero vector lies outside the bounded resistance domain, so it does not converge and the loop breaks. |
| `solver/sls.py:2921-2922` (`verify_sls_staged`) | `if not np.array_equal(u_idx_lo, u_idx_pe): raise RuntimeError` | The branch runs only when `eps_changed`; line 2818 refuses `eps_changed` with entering elements and line ~2800 refuses leaving elements, so `resist == prev_resist`. `materialize_view` keeps exactly the `active & bonded` elements (section_state.py: `resist = state.active & state.bonded`), so both views carry the same `_union_index` and the two arrays are equal. |
| `solver/sls.py:2959-2960` (`verify_sls_staged`) | `if not present_zones: raise RuntimeError` | `materialize_view` (called at line 2837 for every stage before this point) refuses a state whose base zone is inactive ("The base bulk zone is always active by contract"); zone 0 is therefore present from stage 0 and `present_zones` is never empty. Checked: c08 case "no zone cast at the only stage" stops at that refusal. |
| `solver/sls.py:2978-2979` (`verify_sls_staged`) | `if idx_present.size == 0: raise RuntimeError` | `zone_present` contains every zone active at the current stage, and `materialize_view` (line 2837) refuses a stage in which no fibre belongs to an active zone ("the active bulk is empty"). So at least one fibre has a present zone. Checked: c08 case with the base zone emptied of fibres stops at that refusal. |
| `solver/posttension.py:2560-2565` (`grout`) | two `raise RuntimeError` on the bonded/load partition | `_grouted_state` builds a state with every tendon inactive and unbonded and calls `with_grouted` on exactly the `grouted` union indices, so the bonded tendons are `grouted` and the loads are `ungrouted = range(nt) − grouted`: disjoint and complete by construction. |
| `io_yaml.py:3271-3272` (`_resolve_section_ops`) | `except AttributeError: raise ValueError("…does not expose bulk zones…")` | The section passed here is the one `load_yaml` builds with `GenericSection(...)` (io_yaml.py:875), and `GenericSection` defines `zone_index` (geometry.py:555); the attribute lookup cannot fail on the loader path. |
| `solver/capacity.py:2683-2684` (`_scan_chi_vectorized`) | `else: diagnostics["cracking_reason"] = "below_threshold"` | `crack_mask = valid & (margin_max >= 0)`. The `else` branch runs only when no valid entry has `margin_max >= 0`, so `reached = margin_max[valid]` is all negative and `reached.max() < 0.0` holds whenever `reached` is non-empty: the label `no_tension_in_range` is taken instead. Consequence (note N8): a range that ends in tension below ε_cr is labelled "no tension". |
| `cli.py:176-179` (`_dispatch`) | re-route of a first argument ending in `.yaml` to `run` | `main` calls `parser.parse_args(argv)` first; the sub-command positional has `choices = {run, plot, analyze}`, so any first argument ending in `.yaml` is rejected by argparse (exit 2) before `_dispatch` runs. `_dispatch` reaches this `else` only with no argument at all, where `argv` is empty. R-57. |
| `output/plots.py:331-332` (`_draw_neutral_axis`, one-column branch) | annotation when no sign change is found | The function returns earlier (line 290) unless the bulk strains contain both signs. Any sequence holding a negative and a positive value has at least one adjacent pair of different sign in any order, so `np.diff(np.sign(es))` has a non-zero entry and `crossings` is never empty. |

## Reached only by fault injection or with input the loader refuses

These execute in the closure probes but not from a document the loader accepts.

| location | statement | note |
|---|---|---|
| `solver/capacity.py:536-537` (`_extra_planes._line`) | `if abs(pb - pa) < 1e-9: return` | Every call is preceded by a guard: zone lines need `hi − lo ≥ 1e-9` with the anchor at `P_lo ≤ lo` or `P_hi ≥ hi`; pivot lines need `hi − lo ≥ 1e-9`; anchor lines go to the farther face of a band with `B_hi − B_lo ≥ 1e-9`. Reached only with injected extremes (c18), where `P_lo` (fibre centroids) equals a zone vertex projection. [Likely] unreachable on a meshed section — equality to 1e-9 between a centroid and a vertex projection would need a zone thinner than half a fibre placed exactly there. |
| `cli.py:583-586` (`_run`) | explicit N levels | `n_levels_values` is refused by the loader (R-53), so `n_levels_explicit` is always empty on the loader path; reached only with the levels injected after loading (c21). |

## Closure cases per probe

| probe | cases | fault-injected |
|---|---|---|
| c01 | 75 | 0 |
| c02 | 40 | 0 |
| c03 | 37 | 0 |
| c04 | 67 | 0 |
| c05 | 48 | 0 |
| c07_losses | 25 | 7 |
| c08_sls | 61 | 5 |
| c09_posttension | 50 | 2 |
| c10_timeline | 64 | 0 |
| c11_capacity | 34 | 9 |
| c14_state_integrator | 56 | 11 |
| c15_ledger | 4 | 0 |
| c16_loader | 53 | 0 |
| c18_capacity_tail | 7 | 6 |
| c19_dump | 26 | 9 |
| c20_geometry | 17 | 2 |
| c21_cli | 12 | 3 |
| c22_api_server | 29 | 8 |
| c23_plots | 24 | 2 |
| c24_last | 2 | 0 |

Line-level record: `coverage_lines.json` (executed and missing lines per module).
