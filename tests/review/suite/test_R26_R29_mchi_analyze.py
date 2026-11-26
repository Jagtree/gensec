"""R-26, R-27, R-29: moment-curvature ultimate point, analyze flag and on-demand eta.
Section and reference integration in tests/review/probes/s03_moment_curvature.py (300x500, 4 phi 20 at d = 450,
fcd = 17, fyd = 391.3, eps_su = 10 permil).  Reference values (reviewer's integration):
  N = 0:     chi_y = 7.355e-6, chi_u = 2.939e-5 (M_u = 196.9 kNm), ductility 4.00
  N = -300:  chi_u = 1.825e-5, M_u = 233.1 kNm
  N = -200:  M_Rd = 223.07 kNm"""
import os, sys, warnings
import numpy as np, pytest
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'probes'))
import gs
warnings.simplefilter("ignore")


@pytest.fixture(scope="module")
def nmg():
    import s03_moment_curvature as S
    return gs.verify(S.Y, n_points=60)[1]["nm_gen"]


def test_O17_curve_and_yield_point_match_the_reference(nmg):
    import s03_moment_curvature as S
    mc = nmg.generate_moment_curvature(0.0)
    chi = np.asarray(mc["chi"]); M = np.asarray(mc["M"])
    for i in np.where(chi < -2e-6)[0][::20]:
        assert abs(M[i]) == pytest.approx(abs(S.ref_M(chi[i], 0.0)[1]), rel=1e-3)
    assert abs(mc["yield_chi_neg"]) == pytest.approx(7.355e-6, rel=0.01)


def test_R26_ultimate_curvature_and_ductility_reported_at_N0(nmg):
    mc = nmg.generate_moment_curvature(0.0)
    assert mc["ultimate_chi_neg"] is not None
    assert abs(mc["ultimate_chi_neg"]) == pytest.approx(2.939e-5, rel=0.03)


def test_R29_ultimate_moment_is_the_moment_at_the_strain_limit(nmg):
    mc = nmg.generate_moment_curvature(-300e3)
    assert abs(mc["ultimate_M_neg"]) == pytest.approx(233.1e6, rel=0.02)


def test_O17_analyze_returns_the_reference_plane():
    import s03_moment_curvature as S
    from gensec.solver import FiberSolver
    from gensec.solver.analysis import AnalysisEngine
    a = AnalysisEngine(FiberSolver(gs.load(S.Y)["section"])).analyze(-200e3, -150e6, 0.0)
    assert float(a["strain_state"]["eps0"]) == pytest.approx(1.765948e-4, rel=1e-3)
    assert float(a["strain_state"]["chi_x"]) == pytest.approx(-5.254279e-6, rel=1e-3)


def test_R27_cracked_state_within_strain_limits_is_not_flagged():
    import s03_moment_curvature as S
    from gensec.solver import FiberSolver
    from gensec.solver.analysis import AnalysisEngine
    eng = AnalysisEngine(FiberSolver(gs.load(S.Y)["section"]))
    a = eng.analyze(-200e3, -150e6, 0.0)       # steel 1.23 permil, concrete -1.14 permil
    assert a["strains_ok"] is True


def test_R27_on_demand_eta_of_an_interior_demand():
    import s03_moment_curvature as S
    from gensec.solver import FiberSolver
    from gensec.solver.analysis import AnalysisEngine
    eng = AnalysisEngine(FiberSolver(gs.load(S.Y)["section"]))
    r = eng.compute_eta(-200e3, -0.5 * 223.07e6, 0.0)
    assert r["eta"] < 1.0
