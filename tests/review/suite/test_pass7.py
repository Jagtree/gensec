"""Pass 7: reproducer for the R-34 addendum (fails) and oracles O-30 ... O-32 (pass)."""
import os, sys, warnings
import numpy as np, pytest
HERE = os.path.dirname(os.path.abspath(__file__))
for d in ("probes", "oracles"):
    sys.path.insert(0, os.path.join(HERE, "..", d))
warnings.simplefilter("ignore")
import gs
pytestmark = pytest.mark.timeout(1800)   # CLI runs: longer than the package default of 60 s


def test_R34_dump_shows_the_tendon_stress_after_an_interval():
    import w01_dump_structure as W, q02_interval as Q
    dump = W.build(Q.Y % {"wic": "false"})[0]
    sig = dump["steps"][3]["tendons"]["P1"]["sigma"]
    assert abs(sig - 1112.83) < 2.0, sig                 # 1300 - 187.17 (eq. 5.46 by hand, O-10)


def test_O30_snap_to_isostrain_hand_cases():
    import w03_helpers as H
    for lab, got, exp in H.snap_cases():
        if exp is None:
            assert got is None, lab
        else:
            assert abs(got[0] - exp[0]) < 1e-6 and abs(got[1] - exp[1]) < 1e-6, lab


def test_O31_bonded_admissible_equilibrium_or_refusal():
    import w03_helpers as H
    from gensec.solver.posttension import _solve_bonded_admissible
    sv = H.solver()
    s = _solve_bonded_admissible(sv, (-800e3, -150e6, 0.0), (5e-3, 1e-4, 0.0))
    r = sv.integrate(s["eps0"], s["chi_x"], s["chi_y"])
    assert abs(r[0] + 800e3) < 10.0 and abs(r[1] + 150e6) < 1e4
    with pytest.raises(ValueError):
        _solve_bonded_admissible(sv, (-800e3, -600e6, 0.0), (0.0, 0.0, 0.0))


def test_O32_figures_draw_the_numbers():
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import v16_exports as V
    from gensec.output import plots as P
    from gensec.solver import FiberSolver, NMDiagram
    sec = gs.load(V.Y)["section"]; sv = FiberSolver(sec); nm = NMDiagram(sv).generate(n_points=40)
    fig = P.plot_nm_diagram(nm, demands=[(-800.0, -150.0, "D1")])
    hull = max(fig.axes[0].lines, key=lambda l: len(l.get_xdata()))
    N = np.asarray(nm["N"], float) / 1e3; M = np.asarray(nm.get("M", nm.get("Mx")), float) / 1e6
    assert abs(np.min(hull.get_ydata()) - N.min()) < 1e-6 and abs(np.max(hull.get_xdata()) - M.max()) < 1e-6
    plt.close("all")
    s = sv.solve_equilibrium(-800e3, -150e6, 40e6); fr = sv.get_fiber_results(s["eps0"], s["chi_x"], s["chi_y"])
    fig, ax = plt.subplots(); P._draw_neutral_axis(ax, sec, fr)
    l = ax.lines[0]; x = np.asarray(l.get_xdata(), float); y = np.asarray(l.get_ydata(), float)
    e = s["eps0"] + s["chi_x"] * (y - 250.0) - s["chi_y"] * (x - 150.0)
    assert np.max(np.abs(e)) < 1e-12
    plt.close("all")
