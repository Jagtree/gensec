"""Pass 9 (lines never executed by the earlier passes): reproducers of R-47 ... R-49 (fail) and oracles O-37 ... O-43 (pass)."""
import os, sys, warnings, io, contextlib
import numpy as np, pytest
HERE = os.path.dirname(os.path.abspath(__file__))
for d in ("probes", "oracles"):
    sys.path.insert(0, os.path.join(HERE, "..", d))
warnings.simplefilter("ignore")
import gs
pytestmark = pytest.mark.timeout(1800)   # CLI runs: longer than the package default of 60 s


def _quiet(name):
    with contextlib.redirect_stdout(io.StringIO()):
        return __import__(name)


# ---------------------------------------------------------------- reproducers
def test_R47_staged_combination_with_a_NaN_stage_is_not_verified():
    X = _quiet("x12_nan_inputs")
    r, st = X.run(X.CASES["staged, last stage factor NaN"])
    assert not isinstance(r, dict) or r["C"]["verified"] is False, r


def test_R47_empty_envelope_is_not_verified():
    X = _quiet("x02_envelopes")
    out, js, names = X.run(("E_none",))
    e = js["envelope_summary.json"]; e = (e.get("envelopes", e) if isinstance(e, dict) else e)[0]
    assert e["verified"] is not True, e


def test_R48_declared_phi_changes_the_loss():
    X = _quiet("x11_declared_rules_refusals")
    lim = "linearity_limit: {value: 25.0, source: 'r', domain: [0, 20000]}"
    a = X.interval_case("{" + lim + "}"); b = X.interval_case("{" + lim + ", phi: {value: 0.0, source: 'x'}}")
    assert abs(b[0] - a[0]) > 1.0, (a, b)


def test_R48_unknown_declared_quantity_is_refused():
    X = _quiet("x11_declared_rules_refusals")
    with pytest.raises(Exception):
        X.interval_case("{linearity_limit: {value: 25.0, source: 'r', domain: [0, 20000]}, banana: {value: 1.0, source: 'x'}}")


def test_R49_api_polar_plot_renders():
    X = _quiet("x02_envelopes")
    from gensec import api
    y = X.Y("").replace("envelopes:\n", "")
    im = api.render_plot("polar", yaml_text=y, N_kN=-800.0, n_angles=12)
    assert im.mime == "image/png"


# ---------------------------------------------------------------- oracles
def test_O37_transfer_helpers_against_hand():
    X = _quiet("x01_uncalled_physics")
    r, e, sp, emb = X.transfer()
    assert abs(r.eps0 - e) < 1e-9 and abs(float(np.ravel(r.sigma_p)[0]) - sp) < 0.01
    from gensec.solver.section_state import PrestressAction
    a = PrestressAction.from_force_uls(1.0e6, 150.0, 50.0, Ap=1000.0, delta_sigma_p=100.0, x_ref=150.0, y_ref=250.0)
    assert a.N == -1.1e6 and a.Mx == 2.2e8
    S = _quiet("x07_sequential_loss_options")
    g = S.PT.sequential_posttension_loss(S.Ec, S.Es, S.Ep, Ac=S.A, Sc=0.0, Ic=S.I, tendons=S.T)["sigma_p_after"]
    assert np.allclose(g, S.exact(anchored_stiff=False), atol=1e-6)


def test_O38_stepped_and_split_intervals_against_step_by_step_solution():
    X = _quiet("x05_stepped_losses")
    g1, sc0, _ = X.gensec(None); g3, _, n = X.gensec([10, 100, 1000])
    ref = X.reference(sc0, n=300)
    assert n == 4 and abs(g1 / ref - 1) < 0.01 and abs(g3 / ref - 1) < 0.01


def test_O39_envelope_verdicts():
    X = _quiet("x02_envelopes")
    out, js, names = X.run(("E_ok", "E_fail", "E_fact"))
    e = js["envelope_summary.json"]; L = {x["name"]: x for x in (e.get("envelopes", e) if isinstance(e, dict) else e)}
    assert L["E_ok"]["verified"] is True and L["E_ok"]["governing_member"] == "E_ok[1]"
    assert L["E_fail"]["verified"] is False and L["E_fact"]["verified"] is False
    assert L["E_fact"]["members"][0]["N_kN"] == -1600.0 and L["E_fact"]["members"][0]["Mx_kNm"] == -500.0
    assert js["verification_statistics.json"]["all_verified"] is False


def test_O40_sls_tendon_and_transfer_limits():
    X = _quiet("x04_sls_tendon_limit")
    r, ch, st = X.run(1860.0, "grouted"); assert ch[0]["limit_MPa"] == pytest.approx(0.75 * 1860.0) and ch[0]["passed"] is True
    r, ch, st = X.run(1200.0, "grouted"); assert ch[0]["limit_MPa"] == pytest.approx(900.0) and r["verified"] is False
    r, ch, st = X.run(1860.0, "jacked"); assert ch[0].get("skipped") is True


def test_O41_numpy_laws_equal_compiled_laws_and_tension_options():
    X = _quiet("x10_material_rest")
    for name, cls, flag, ds, dt in X.numpy_vs_compiled():
        assert flag is not None and ds < 1e-9 and dt < 1e-9, name
    y = X.V.Y.replace("  conc: {type: concrete, fck: 30.0, gamma_c: 1.5, long_term_reduction_factor: 0.85, n_parabola: 2.0, eps_c2: -0.002, eps_cu2: -0.0035, fctm: 0.0, Ec: 0.0}",
                      "  conc: {type: concrete_ec2_gen1, enable_tension: true, tension_fct: fctm, fck: 40, ls: F, loadtype: slow, TypeConc: R, NA: French, time: 28, fck_age: 28}")
    assert gs.load(y)["materials"]["conc"].fct == pytest.approx(0.30 * 40 ** (2 / 3), abs=1e-3)


def test_O42_staged_analysis_balances_each_stage():
    X = _quiet("x03_analyze_staged")
    out, d = X.analyze(X.V13.Y(2e-3 * (1 - np.sqrt(0.5)), -500.0, 0.0))
    L = [l for l in out.splitlines() if "[ bulk]" in l]
    val = lambda l: float(l.split("N=")[1].split("kN")[0])
    assert [round(val(l), 2) for l in L[:3]] == [-1020.0, -1020.0, 0.0]
    assert abs(val(L[3]) + val(L[4]) + 1520.0) < 0.02


def test_O43_plastic_moduli_with_bars():
    X = _quiet("x13_plastic_bars_en2laws")
    V19 = X.V19
    two = V19.Y("true").replace("    - {name: A1, x: 150, y: 50, As: 2000.0, material: steel, embedded: true}", "    - {name: A1, x: 150, y: 50, As: 1000.0, material: steel, embedded: true}\n    - {name: A2, x: 150, y: 450, As: 1000.0, material: steel, embedded: true}")
    p = X.props(two); assert p.Z_x == pytest.approx(2.10167e7, rel=1e-4) and p.Z_y == pytest.approx(1.125e7, rel=1e-4)
    p = X.props(V19.Y("true").replace("As: 2000.0", "As: 1000.0")); assert p.Z_x == pytest.approx(1.98565e7, rel=1e-4)
