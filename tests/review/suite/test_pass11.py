"""Pass 11 (direct calls of the last never-executed routines): reproducers for the addenda of R-46 / R-51 (fail) and
oracles O-53 ... O-56 (pass)."""
import os, sys, warnings, io, contextlib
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


# ---------------------------------------------------------------- reproducers
def test_R51_nan_bulk_prestrain_is_refused():
    X = _q("z09_misc_features")
    with pytest.raises(Exception):
        gs.load(X.plain("  prestrain: .nan\n"))


def test_R51_disjoint_outline_is_not_cut_in_silence():
    X = _q("z09_misc_features")
    from shapely.geometry import box, MultiPolygon
    from gensec.geometry.geometry import GenericSection
    conc = gs.load(X.plain(""))["materials"]["conc"]
    try:
        s = GenericSection(polygon=MultiPolygon([box(0, 0, 300, 200), box(0, 300, 300, 400)]), bulk_material=conc, rebars=[], mesh_size=10.0, mesh_method="grid")
    except Exception:
        return
    assert s.polygon.area == pytest.approx(90000.0)


def test_R46_bar_declared_by_area_is_drawn_to_scale():
    X = _q("z10_output_branches")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Circle
    sb = gs.load(X.V19.Y("true").replace("As: 2000.0", "As: 1000.0"))["section"]
    fig = X.G.plot_section_properties(sb)
    r = [p.radius for p in fig.axes[0].patches if isinstance(p, Circle)]
    plt.close("all")
    assert r and abs(r[0] - (1000.0 / np.pi) ** 0.5) < 0.1, r


# ---------------------------------------------------------------- oracles
def test_O53_compiled_kernels_and_batch_template():
    X = _q("z03_materials_direct")
    for name, d, v in X.kernels():
        assert d == 0.0, name
    import gensec.materials.steel as SM
    assert SM._steel_stress_kernel(np.array([0.02]), 200000.0, 434.783, 469.565, 2.173915e-3, 0.05, True)[0] == pytest.approx(447.75, abs=0.01)


def test_O54_sls_modulus_keys_and_member_level_tendon_stress():
    X = _q("z05_sls_library")
    import gensec.solver.sls as SLS
    g = X.capture(); sec, stages = g["section"], g["stages"]
    assert X.stage1(SLS.verify_sls_staged(sec, stages, moduli={("zone", 0): 30000.0})) == (-15.445, [874.61])
    assert X.stage1(SLS.verify_sls_staged(sec, stages, moduli={("zone", "base"): 30000.0, ("tendon", "P1"): 180000.0})) == (-14.737, [811.58])
    st2 = [dict(s) for s in stages]; st2[0]["unbonded_sigma_p"] = {"T_ext": 1500.0}
    assert SLS.verify_sls_staged(sec, st2, moduli={("zone", "base"): 30000.0})["verified"] is False


def test_O55_bulk_prestrain_is_consumed():
    X = _q("z09_misc_features")
    from gensec.solver import FiberSolver
    sv = FiberSolver(gs.load(X.plain("  prestrain: -0.0005\n"))["section"])
    assert sv.integrate(0.0, 0.0, 0.0)[0] / 1e3 == pytest.approx(-1115.625, abs=0.05)
    assert sv.integrate(5e-4, 0.0, 0.0)[0] == pytest.approx(0.0, abs=1.0)


def test_O56_neutral_axis_of_a_one_column_section():
    X = _q("z10_output_branches")
    import matplotlib.pyplot as plt
    sec1, sv1, eng1, mr = X.Y7.case_rc()
    s = sv1.solve_equilibrium(-800e3, -0.8 * mr, 0.0); fr = sv1.get_fiber_results(s["eps0"], s["chi_x"], s["chi_y"])
    fig, ax = plt.subplots(); X.P._draw_neutral_axis(ax, sec1, fr)
    yref = float(getattr(sv1, "y_ref", sec1.y_centroid))
    assert np.asarray(ax.lines[0].get_ydata(), float)[0] == pytest.approx(yref - s["eps0"] / s["chi_x"], abs=1e-6)
    plt.close("all")
