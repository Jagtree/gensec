"""Pass 8: reproducers of R-46 (fail) and oracles O-33 ... O-36 (pass)."""
import os, sys, warnings, io, contextlib
import numpy as np, pytest
HERE = os.path.dirname(os.path.abspath(__file__))
for d in ("probes", "oracles"):
    sys.path.insert(0, os.path.join(HERE, "..", d))
warnings.simplefilter("ignore")
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import gs
pytestmark = pytest.mark.timeout(1800)   # CLI runs: longer than the package default of 60 s


def test_R46_polar_figure_draws_the_computed_curvatures():
    import v16_exports as V
    from gensec.output import plots as P
    from gensec.solver import FiberSolver, NMDiagram
    nmg = NMDiagram(FiberSolver(gs.load(V.Y)["section"]))
    data = np.asarray(nmg.generate_polar_curvature(-800e3, n_angles=12)["chi_u_km"], float)
    fig = P.plot_polar_ductility_refactored(nmg, -800e3, n_angles=12)
    drawn = np.asarray(max(fig.axes[0].lines, key=lambda l: len(l.get_ydata())).get_ydata(), float)[:12]
    plt.close("all")
    assert np.max(np.abs(drawn / data - 1.0)) < 0.02, np.round(drawn / data, 3).tolist()


def test_R46_missing_eta_is_not_a_zero_bar():
    import w07_remaining_figures as W
    names, out = W.heatmap_cases()
    assert all(w != 0.0 for w, c in out["unsolved_None"]), out["unsolved_None"]


def test_O33_section_property_report_L_section():
    import w06_section_report_polydraw as W
    from gensec.output import geometry_plot as G
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        G.print_section_properties(gs.load(W.Y)["section"])
    t = buf.getvalue()
    for s in ("9.0000e+04", "116.6667", "183.3333", "1.6750e+09", "6.7500e+08", "-5.0000e+08", "22.5000", "1.8821e+09", "4.6789e+08", "136.4225", "86.6025"):
        assert s in t, s


def test_O34_plastic_moduli():
    import w11_plastic_moduli as W
    from shapely.geometry import Polygon, box
    zx, zy = W.Z(box(0, 0, 300, 500)); assert abs(zx - 1.875e7) < 10 and abs(zy - 1.125e7) < 10
    zx, zy = W.Z(Polygon([(0, 0), (300, 0), (300, 200), (100, 200), (100, 500), (0, 500)])); assert abs(zx - 9.75e6) < 10 and abs(zy - 6.45e6) < 10


def test_O35_state_export_outside_the_domain_is_the_boundary_state():
    import w08_state_exports as W
    out, js, names, d = W.run()
    assert "fibers_D_in.csv" in names and "fibers_D_far.csv" not in names and "fibers_D_far_boundary.csv" in names
    emin, esmax, N = W.strains(os.path.join(d, "out", "fibers_D_in.csv")); assert abs(N + 800.0) < 0.05
    emin, esmax, N = W.strains(os.path.join(d, "out", "fibers_D_far_boundary.csv"))
    assert emin >= -3.5e-3 - 1e-9 and esmax <= 0.01 and -800.0 < N < -300.0


def test_O36_projections_repeat_the_dump():
    import w09_projections_sls_plots as W
    dump, z, t, s = W.projections()
    row = t.strip().splitlines()[1].split(",")
    assert row[0] == "P1" and float(row[7]) == dump["tendons"][0]["sigma_p0"] and float(row[8]) == dump["tendons"][0]["eps_init"]
    assert len(s.strip().splitlines()) == 1 + len(dump["steps"])
