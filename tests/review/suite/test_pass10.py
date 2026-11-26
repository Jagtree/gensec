"""Pass 10 (remaining never-executed lines): reproducers of R-51 ... R-53 (fail) and oracles O-44 ... O-52 (pass)."""
import os, sys, warnings, io, contextlib
import numpy as np, pytest
HERE = os.path.dirname(os.path.abspath(__file__))
for d in ("probes", "oracles"):
    sys.path.insert(0, os.path.join(HERE, "..", d))
warnings.simplefilter("ignore")
import gs
pytestmark = pytest.mark.timeout(1800)   # CLI runs: longer than the package default of 60 s


def _q(name):
    with contextlib.redirect_stdout(io.StringIO()):
        return __import__(name)


# ---------------------------------------------------------------- reproducers
def test_R51_unknown_key_in_a_load_event_is_refused():
    X = _q("z02_mutations_through_run")
    assert X.run(X.CASES["unknown key in load event"]).startswith("refused")


def test_R51_history_factor_on_a_name_that_is_no_load_is_refused():
    X = _q("z02_mutations_through_run")
    assert X.run(X.CASES["history factor 8.0 on the misspelt name Gg"]).startswith("refused")


def test_R52_pure_axial_overload_is_not_zero_utilisation():
    X = _q("v16_exports")
    from gensec.solver import FiberSolver, NMDiagram
    nmg = NMDiagram(FiberSolver(gs.load(X.Y)["section"]))
    assert nmg.eta_demand(-4000e3, 0.0, 0.0, n_angles=24, n_points_per_angle=60)["eta"] > 1.0


def test_R53_documented_explicit_levels_load():
    X = _q("v16_exports")
    gs.load(X.Y.replace("output:\n", "output:\n  n_levels_mode: explicit\n  n_levels_values: [-1500.0, -300.0]\n"))


# ---------------------------------------------------------------- oracles
def test_O44_ray_metrics_against_reference_contour():
    X = _q("y01_all_metrics")
    out, js, names, d = X.run()
    ds = js["demand_summary.json"]; L = {r["name"]: r for r in (ds if isinstance(ds, list) else ds["demands"])}
    assert L["D_a"]["eta_2D"] == pytest.approx(X.ref_2d(-800, (0, 0), (-250, 0)), rel=0.03)
    assert L["D_b"]["eta_2D"] == pytest.approx(X.ref_2d(-800, (0, 0), (-150, 40)), rel=0.03)
    C = {c["name"]: c for c in js["combination_summary.json"]["combinations"]}
    assert C["S1"]["stages"][1]["eta_path_norm_ray"] == pytest.approx(X.ref_2d(-800, (-100, 0), (-250, 0)), rel=0.02)
    assert C["S2"]["stages"][1]["eta_path_norm_ray"] == pytest.approx(X.ref_2d(-800, (-100, 0), (-150, 60)), rel=0.02)
    assert C["S2"]["stages"][1]["eta_path_2D"] == pytest.approx(X.ref_2d(-800, (-100, 0), (-150, 60)), rel=0.03)
    assert C["S3"]["stages"][1]["eta_path_2D"] is None and "skipped" in C["S3"]["stages"][1]["warning"]


def test_O45_staged_sls_operations_by_linear_statics():
    X = _q("y08_staged_sls_ops")
    out, r = X.run("{eps_override: {P1: 0.004}}", "{bulk_eps: 0.0002}")
    assert [(o[1], o[2][0]) for o in out] == [(-15.445, 874.61), (-13.403, 692.88), (-12.995, 656.53)]


def test_O46_prestress_action_forms_and_double_count_refusal():
    X = _q("y11_loader_features")
    for st, mx in (("        prestress_actions: [{P_kN: 500.0, x: 150, y: 100}]", 15.0), ("        prestress_actions: [{sigma_p0: 1000.0, Ap: 500.0, x: 150, y: 100}]", 15.0), ("        prestress_actions: [{P: 500000.0, ref: T1, y: 50}]", 40.0)):
        r = X.run(X.Y(X.STR_C, "Ap: 700", st)); assert r["resultant"] == {"N_kN": -800.0, "Mx_kNm": mx, "My_kNm": 0.0}
    assert str(X.run(X.Y(X.STR_C, "Ap: 700", "        prestress_actions: [{P_kN: 500.0, ref: T1}]", eps_pe="0.005"))).startswith("refused")


def test_O47_many_demands_are_all_reported():
    X = _q("y13_many_demands")
    out, js, names, d, fs = X.run()
    ds = js["demand_summary.json"]; L = ds if isinstance(ds, list) else ds["demands"]
    assert len(L) == 303 and sorted(r["name"] for r in L if not r["verified"]) == ["D150", "D151", "D152"]
    assert js["verification_statistics.json"]["all_verified"] is False


def test_O48_explicit_datum_equals_auto_and_rheology_switch():
    X = _q("y09_timeline_rest")
    dat, s_auto, s_exp, s_zero = X.explicit_datum()
    assert s_exp == s_auto and s_zero != s_auto
    assert X.load_between_jacks().startswith("refused")


def test_O49_one_dimensional_solver_balances():
    X = _q("y07_true_uniaxial")
    sec, sv, eng, mr = X.case_rc()
    s = sv.solve_equilibrium(-800e3, -0.8 * mr, 0.0); r = sv.integrate(s["eps0"], s["chi_x"], s["chi_y"])
    assert s["converged"] and abs(r[0] + 800e3) < 1.0 and abs(r[1] + 0.8 * mr) < 1e3
    res = {x["name"]: x for x in eng.check_demands([{"name": "in", "N": -800e3, "Mx": -0.8 * mr, "My": 0.0}, {"name": "out", "N": -800e3, "Mx": -1.05 * mr, "My": 0.0}])}
    assert res["in"]["verified"] is True and res["out"]["verified"] is False


def test_O50_contour_outside_the_domain_is_empty_with_a_warning():
    X = _q("v16_exports")
    from gensec.solver import FiberSolver, NMDiagram
    nmg = NMDiagram(FiberSolver(gs.load(X.Y)["section"]))
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always"); r = nmg.generate_mx_my(-4000e3, n_angles=24)
    assert not np.isfinite(np.asarray(r["Mx"], float)).any() and any("converged points" in str(x.message) for x in w)


def test_O51_dump_records_declared_rules_and_emissions():
    X = _q("y14_dump_rest")
    d1, _ = X.build(X.with_rule("{linearity_limit: {value: 25.0, source: 'r', domain: [0, 20000]}}"))
    d2, _ = X.build(X.with_rule("{linearity_limit: {value: 26.0, source: 'r', domain: [0, 20000]}}"))
    assert d1["content_digest"] != d2["content_digest"]
    em = d1["combinations"][0]["emissions"]; first = next(iter(em.values()))
    assert first["1"]["P1"]["emitted"][0]["N"] == -1300000.0


def test_O52_aci_reference_modulus():
    X = _q("y10_codes_and_base"); P30, Y9 = X.P30, X.Y9
    y = P30.Y[:P30.Y.index("    sls:")].replace("code: ec2", "code: aci318-19", 1).replace("gamma_c: 1.5", "gamma_c: 1.0").replace("eps_cu2: -0.0035", "eps_cu2: -0.003")
    tl, res = Y9.resolve(gs.load(y)); dat = res.datums
    key = next(k for k in (dat if isinstance(dat, dict) else range(len(dat))) if dat[k] is not None and np.any(np.asarray(dat[k]) != 0))
    assert float(np.ravel(dat[key])[1]) == pytest.approx(90e6 / (4700 * 45 ** 0.5 * 5.4e9), rel=2e-3)
