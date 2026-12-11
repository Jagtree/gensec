"""Oracles added in pass 5 (all pass on the reviewed code); every reference is written in the probe named.
O-14 section properties, closed forms              probes/s01_section_properties.py, s02_ideal_properties.py
O-15 fibre-mesh integrals of every primitive       probes/s06_mesh_integrals.py
O-18 bulk prestrain, restrained shrinkage          probes/s08_bulk_prestrain.py
O-19 Mx-My contour and eta_2D, biaxial reference   probes/s12_mxmy_contour.py
O-20 concavity measure on synthetic clouds         probes/s13_convexity.py
O-21 prestressing-steel design diagrams            probes/s15_prestress_classes.py
O-22 split intervals, chi options, relaxation      probes/t01_interval_split.py, t02_interval_chi_twotendons.py
O-23 API verdicts against the CLI sequence         probes/u01_api_parity.py"""
import os, sys, warnings
import numpy as np, pytest
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'probes'))
import gs
warnings.simplefilter("ignore")


def test_O14_section_properties_closed_forms():
    from gensec.geometry import primitives as prim
    from gensec.geometry.properties import compute_section_properties, compute_kern_polygon, HomogenizedRebar
    p = compute_section_properties(prim.rect_poly(300, 500), compute_plastic=True)
    assert (p.area, p.Ix, p.Iy, p.Z_x, p.Z_y) == pytest.approx((150000, 3.125e9, 1.125e9, 1.875e7, 1.125e7), rel=1e-9)
    k = compute_kern_polygon(prim.rect_poly(300, 500), p); k = np.asarray(k.exterior.coords if hasattr(k, "exterior") else k)
    assert k[:, 0].max() - p.xg == pytest.approx(50.0) and k[:, 1].max() - p.yg == pytest.approx(500 / 6)
    p = compute_section_properties(prim.tee_poly(600, 100, 200, 400), compute_plastic=True)
    assert (p.area, p.yg, p.Ix, p.Z_x) == pytest.approx((140000, 307.142857, 3.259524e9, 1.85e7), rel=1e-6)
    L = prim.custom_poly([[0, 0], [200, 0], [200, 20], [20, 20], [20, 200], [0, 200]])
    p = compute_section_properties(L)
    assert (p.Ix, p.Ixy, p.I_xi, p.I_eta) == pytest.approx((2.880070e7, -1.705263e7, 4.585333e7, 1.174807e7), rel=1e-6)
    n = 200000 / 30000; As = np.pi * 100
    p = compute_section_properties(prim.rect_poly(300, 500), rebars=[HomogenizedRebar(x=x, y=50.0, area=As, E=200000.0) for x in (50, 117, 183, 250)], E_bulk=30000.0, E_ref=30000.0)
    assert p.area == pytest.approx(150000 + (n - 1) * 4 * As, rel=1e-9)


@pytest.mark.parametrize("shape,params", [("circle", "{D: 400, segments_per_quadrant: 16}"), ("tee", "{bf: 600, hf: 100, bw: 200, hw: 400}"),
                                           ("box", "{B: 400, H: 600, tw: 50, tf_top: 80}"), ("double_tee", "{b_top: 2400, h_top: 60, bw: 150, hw: 440, stem_spacing: 1200}")])
@pytest.mark.parametrize("method", ["grid", "triangle"])
def test_O15_mesh_integrals(shape, params, method):
    from gensec.geometry.properties import compute_section_properties
    y = f"""
code: ec2
output:
  domain_resolution:
    n_points: 50
    n_angles: 36
    n_angles_mx_my: 144
materials:
  conc: {{type: concrete, fck: 30.0, gamma_c: 1.5, long_term_reduction_factor: 0.85, n_parabola: 2.0, eps_c2: -0.002, eps_cu2: -0.0035, fctm: 0.0, Ec: 0.0}}
section:
  shape: {shape}
  params: {params}
  bulk_material: conc
  mesh_size: 10
  mesh_method: {method}
demands:
  - {{name: D, N_kN: -10.0, Mx_kNm: 0.0, My_kNm: 0.0}}
"""
    sec = gs.load(y)["section"]; p = compute_section_properties(sec.polygon)
    x = np.asarray(sec.x_fibers, float); yy = np.asarray(sec.y_fibers, float); dA = np.asarray(sec.A_fibers, float)
    assert dA.sum() == pytest.approx(p.area, rel=1e-9)
    assert (dA * yy).sum() / dA.sum() == pytest.approx(p.yg, abs=1e-6)
    assert (dA * (yy - p.yg) ** 2).sum() == pytest.approx(p.Ix, rel=2e-3)


def test_O18_bulk_prestrain_restrained_shrinkage():
    import s08_bulk_prestrain as B
    e0, cmax, cmin, ss = B.run(0.0003)
    assert e0 == pytest.approx(-2.6940e-4, rel=1e-3) and ss == pytest.approx(-53.88, rel=1e-3) and cmax == pytest.approx(0.918, rel=2e-3)


def test_O20_concavity_measure():
    from gensec.solver import convexity as C
    rng = np.random.default_rng(0); p = rng.uniform(-1, 1, (200000, 2))
    disc = p[(p ** 2).sum(1) <= 1]
    assert not C.measure_concavity(disc[:, 0], disc[:, 1]).flagged
    q = p[~((np.abs(p[:, 0]) < 0.3) & (p[:, 1] > 1 - 0.05 * (1 - np.abs(p[:, 0]) / 0.3)))]
    r = C.measure_concavity(q[:, 0], q[:, 1])
    assert r.flagged and r.max_excess_frac == pytest.approx(0.05, abs=0.005)


def test_O21_prestressing_steel_design_diagram_all_classes():
    from gensec.materials.prestress_properties import PrestressClassData, fbpren
    for cls, d in PrestressClassData.items():
        m = fbpren(f_p01k=d.f_p01k, f_pk=d.f_pk, eps_uk=d.eps_uk, Ep=d.Ep, ls="F", NA="EC2", eps_ud_factor=0.9)
        fpd = d.f_p01k / 1.15
        assert m.f_p01d == pytest.approx(fpd, rel=1e-9) and m.eps_ud == pytest.approx(0.9 * d.eps_uk)


def test_O22_split_interval_relaxation_and_total():
    import t01_interval_split as T
    a = T.gensec([10000]); b = T.gensec([100, 9900])
    assert sum(-t.d_sigma_pr["P1"] for t in b) == pytest.approx(-a[0].d_sigma_pr["P1"], rel=1e-3)
    ref = 185.89                      # step-by-step superposition, reviewer's solver (T.stepwise())
    assert 1300.0 - a[-1].sigma_p["P1"] == pytest.approx(ref, rel=0.01)
    assert 1300.0 - b[-1].sigma_p["P1"] == pytest.approx(ref, rel=0.03)


def test_O23_api_status_agrees_with_cli_and_statics():
    import u01_api_parity as U
    for nm, N, Mx, My in U.dem:
        assert (U.rows[nm].status != "fail") == bool(U.res[nm].get("verified"))
    assert U.rows["squash_x3"].status == "fail" and U.rows["tension_x2"].status == "fail" and U.rows["inside"].status == "ok"
