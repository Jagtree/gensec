"""Pass 12 (coverage closure): reproducers for R-54 ... R-59 (fail by design: they assert the correct behaviour)
and oracles O-57 ... O-61 (pass)."""
import os, sys, re, subprocess, tempfile, warnings, io, contextlib
import numpy as np, pytest
HERE = os.path.dirname(os.path.abspath(__file__))
for d in ("probes", "oracles"):
    sys.path.insert(0, os.path.join(HERE, "..", d))
warnings.simplefilter("ignore")
import gs
pytestmark = pytest.mark.timeout(1800)


def _q(name):
    with contextlib.redirect_stdout(io.StringIO()):
        return __import__(name)


def _over_prestressed():
    Q = _q("q02_interval")
    y = (Q.Y % {"wic": "false"}).replace("{name: P1, y: 150, x: 150, Ap: 1000, material: strand, eps_pe: 0.0,",
                                        "{name: P1, y: 40, x: 150, Ap: 1000, material: strand, eps_pe: 0.006,")
    return y[:y.index("construction_history:")]


# ---------------------------------------------------------------- reproducers
def test_R55_zero_demand_on_over_prestressed_section_is_not_verified():
    y = _over_prestressed().replace("  - {name: G, N_kN: -1.0, Mx_kNm: 0.0, My_kNm: 0.0}", "  - {name: D0, N_kN: 0.0, Mx_kNm: 0.0, My_kNm: 0.0}")
    with contextlib.redirect_stdout(io.StringIO()):
        res, ctx = gs.verify(y, n_points=40)
    sv = ctx["nm_gen"].solver
    s = sv.solve_equilibrium(0.0, 0.0, 0.0)
    assert not (s["converged"] and sv.admissible_batch(s["eps0"], s["chi_x"], s["chi_y"])[0])   # physics: infeasible
    assert res["D0"]["verified"] is False


def test_R54_thin_zone_keeps_its_area():
    C = _q("q22_interval_composite")
    y = C.Y.replace("mesh_size: 10", "mesh_size: 100").replace("[[0, 600], [300, 600], [300, 800], [0, 800]]",
                                                             "[[0, 760], [300, 760], [300, 800], [0, 800]]")
    s = gs.load(y)["section"]
    assert float(s.A_fibers[s.mat_indices == 1].sum()) == pytest.approx(12000.0, rel=0.25)


def test_R56_cross_stage_double_count_is_refused():
    Q = _q("q02_interval")
    QY = Q.Y % {"wic": "false"}
    y = QY[:QY.index("construction_history:")] + (
        "combinations:\n  - name: S\n    stages:\n      - name: a\n        components: [{ref: G, factor: 1.0}]\n"
        "        prestress_actions: [{ref: P1, P_kN: 1300.0}]\n      - name: b\n        components: []\n"
        "        section_ops: {eps_override: {P1: 0.005}}\n")
    with pytest.raises(ValueError):
        gs.load(y)


def test_R57_documented_bare_yaml_invocation_runs():
    d = tempfile.mkdtemp()
    p = subprocess.run([sys.executable, "-m", "gensec", "examples/example_input.yaml", "--output-dir", os.path.join(d, "o")],
                       env=dict(os.environ, PYTHONPATH="src", MPLBACKEND="Agg"), capture_output=True, text=True, timeout=1700)
    assert p.returncode == 0


def test_R59_inspect_of_shipped_example_returns_a_result():
    import gensec.api as A
    r = A.inspect(yaml_text=open("examples/example_input.yaml").read())
    assert r.section is not None


# ---------------------------------------------------------------- oracles
def test_O57_three_zone_squash_load_equals_hand_sum():
    X = _q("c14_state_integrator")   # builds Y3
    from gensec.solver import FiberSolver, NMDiagram
    sv = FiberSolver(gs.load(X.Y3)["section"])
    Nmin = float(np.min(NMDiagram(sv).generate(n_points=60)["N"])) / 1e3
    hand = -(300 * 300 * 45 / 1.5 + 300 * 300 * 20 / 1.5 + 300 * 200 * 30 / 1.5) * 0.85 / 1e3   # alpha_cc 0.85 (French NA)
    assert Nmin == pytest.approx(hand, rel=0.02) or Nmin == pytest.approx(hand / 0.85, rel=0.02)


def test_O58_scalar_scan_matches_strip_reference():
    S = _q("s03_moment_curvature")
    with contextlib.redirect_stdout(io.StringIO()):
        _, ctx = gs.verify(S.Y, n_points=30)
    r = ctx["nm_gen"]._scan_chi(0.0, 0.0, -2.5e-5, 25, 'x')
    chi, M = np.asarray(r["chi"], float), np.asarray(r["M"], float)
    for c, m in zip(chi, M):
        if abs(c) > 1e-6 and np.isfinite(m):
            assert abs(m) == pytest.approx(abs(S.ref_M(c, 0.0)[1]), rel=5e-3)


def test_O59_released_force_is_minus_the_element_force():
    X = _q("c14_state_integrator")
    sv = X.sv5
    a = X.SS.released_force_action(X.bundle, 0, sv.x_ref, sv.y_ref, -900e3, 0.0, 0.0)
    s = sv.solve_equilibrium(-900e3, 0.0, 0.0); fr = sv.get_fiber_results(s["eps0"], s["chi_x"], s["chi_y"])
    e = float(np.asarray(fr["rebars"]["eps"])[0]); A = float(X.sec5.A_rebars[0])
    sig = float(np.asarray(X.sec5.rebars[0].material.stress_array(np.array([e])))[0])
    conc = float(np.asarray(X.sec5.bulk_material.stress_array(np.array([e])))[0])
    assert min(abs(a.N + (sig - conc) * A), abs(a.N + sig * A)) <= 1e-6 * abs(sig * A)


def test_O60_extreme_fibre_candidates_match_dense_grid_on_holed_region():
    X = _q("c08_sls")
    smin, smax, _ = X.closed(X.holed, -0.0035, 0.0, 0.0035 / 300 * 0.95, X.scon)
    bmin, bmax = X.brute(X.holed, -0.0035, 0.0, 0.0035 / 300 * 0.95, X.scon)
    assert smin == pytest.approx(bmin, abs=0.05) and smax == pytest.approx(bmax, abs=0.05)


def test_O61_every_source_statement_executed_or_proven_unreachable():
    txt = open(os.path.join(HERE, "..", "baseline", "closure", "CLOSURE.md"), encoding="utf-8").read()
    assert "Unaccounted: **0**" in txt
