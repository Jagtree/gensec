"""Pass 6: reproducers R-37 ... R-45 (fail on the reviewed code) and oracles O-24 ... O-29 (pass)."""
import os, sys, subprocess, warnings, csv
import numpy as np, pytest
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
for d in ("probes", "oracles"):
    sys.path.insert(0, os.path.join(HERE, "..", d))
warnings.simplefilter("ignore")
import gs
pytestmark = pytest.mark.timeout(1800)   # CLI runs: longer than the package default of 60 s


# ---------------------------------------------------------------- reproducers
def test_R37_banded_slice_is_not_outside_the_reference_contour():
    import s12_mxmy_contour as C
    from ref_rc import RectRCBiax, Conc, Steel
    from gensec.solver import FiberSolver, NMDiagram
    ref = RectRCBiax(C.B, C.H, Conc(0.85 * 25 / 1.5), [(x, y, C.As, Steel(450 / 1.15, eps_ud=0.01)) for x, y in C.bars_xy], nx=90, ny=150)
    N = -2400e3; rp = ref.contour(N, n_theta=36, n_k=120)
    nm3 = NMDiagram(FiberSolver(gs.load(C.yaml_(None))["section"])).generate_biaxial(n_angles=36, n_points_per_angle=80)
    sl = NMDiagram.slice_mx_my_at_N(nm3, N / 1e3, n_angles=36)
    g = np.column_stack([np.asarray(sl["Mx"], float), np.asarray(sl["My"], float)])
    r = max(C.radius(g, t) / C.radius(rp, t) for t in np.linspace(0, 2 * np.pi, 12, endpoint=False))
    assert r <= 1.03, f"slice radius / reference = {r:.3f}"


def test_R38_analyze_applies_the_history_of_an_anchored_combination():
    p = subprocess.run([sys.executable, "-m", "gensec", "analyze", "examples/example_staged_cracking.yaml"], cwd=ROOT,
                       env=dict(os.environ, PYTHONPATH="src", MPLBACKEND="Agg"), capture_output=True, text=True)
    try: os.remove(os.path.join(ROOT, "analysis_results.json"))      # written by the command in the working directory
    except OSError: pass
    line = next(l for l in p.stdout.splitlines() if l.strip().startswith("ULS_composite  ("))
    assert "N=-405.0 kN" in line, line.strip()          # 1.35*(-300) ; Mx = 1.35*(-220-180) + 1.5*(-260) = -930 kNm


def test_R39_removing_loaded_bars_does_not_unload_the_section():
    import v06_deactivation_uls as V
    r, st = V.run(4.0)
    assert abs(r["resultant"]["N_kN"] + 2100.0) < 1.0, r["resultant"]
    assert r["verified"] is False                        # 2100 kN > 22.67*(90000-1256.6) = 2011.5 kN


def test_R40_unsolved_anchor_point_is_not_verified():
    from gensec.solver.timeline import governing_point
    g = governing_point({"transfer": {"eta_governing": float("nan"), "inside": False}, "service": {"eta_governing": 0.6, "inside": True}})
    assert g["verified"] is False


def test_R41_unloaded_section_has_zero_utilisation():
    res, ctx = gs.verify(gs.rect_yaml(300, 500, [(50, 1256.6, [50, 117, 183, 250]), (450, 1256.6, [50, 117, 183, 250])], esu=0.01, demands=[("Z", 0.0, 0.0, 0.0)]), n_points=80)
    r = res["Z"] if isinstance(res, dict) else res[0]
    assert r["eta_norm"] < 0.05, r["eta_norm"]


def test_R42_gamma_P_keyword_needs_a_declared_code():
    from gensec.solver.timeline import _resolve_gamma_P
    with pytest.raises(Exception):
        _resolve_gamma_P("unfavourable", None)


def test_R43_ideal_area_includes_non_embedded_reinforcement():
    import v19_ideal_props_external as V
    p = gs.load(V.Y("false"))["section"].ideal_gross_properties
    assert abs(V.get(p, "area") - 163333.3) < 1.0


def test_R45_n_my_file_is_labelled_My():
    import v16_exports as V
    y = V.Y.replace("generate_mx_my: true", "generate_mx_my: false").replace("generate_3d_surface: true", "generate_3d_surface: false").replace("generate_moment_curvature: true", "generate_moment_curvature: false")
    out, js, names, d = gs.run_cli(y, extra=("--n-points", "30"))
    with open(os.path.join(d, "out", "n_my_domain.csv")) as f:
        hdr = next(csv.reader(f))
    assert "My_kNm" in [h.strip() for h in hdr], hdr


# ---------------------------------------------------------------- oracles
def test_O24_ageing_coefficient_from_compliance():
    import v09_aging_coefficient as V
    c, R, phi = V.chi_ref(28.0, 10000.0, n=300); g, gphi = V.gensec_chi(28, 10000)
    assert abs(g - c) < 5e-3 and abs(gphi - phi) < 1e-3


def test_O25_declared_compression_pivot():
    import v12_custom_pivot as V
    N = lambda code, pv: np.asarray(gs.verify(V.Y(code, pv), n_points=120)[1]["nm"]["N"], float).min() / 1e3
    assert abs(N("custom", ", compression_pivot: none") + 3600.0) < 5.0
    assert abs(N("custom", ", compression_pivot: {eps_c: -0.002, eps_cu: -0.0035}") + 3512.6) < 5.0
    with pytest.raises(Exception):
        gs.verify(V.Y("custom", ""), n_points=40)


def test_O26_en_5_46_closed_form():
    from gensec.solver.losses import ec2_5106_closed_form
    # hand: num = 195000*3e-4 + 0.8*40 + (195000/35000)*2.0*8.0 = 58.5 + 32 + 89.143 = 179.643
    #       den = 1 + 5.5714*(1000/200000)*(1 + 200000/6.6667e9*150^2)*(1 + 0.8*2) = 1 + 5.5714*0.005*1.675*2.6 = 1.12132
    got = ec2_5106_closed_form(Ep=195000.0, Ec=35000.0, Ap=1000.0, Ac=200000.0, Ic=6.6667e9, z_cp=150.0, sigma_c0=8.0, eps_sh=3e-4, d_sigma_pr=40.0, phi=2.0)
    assert abs(got - 179.643 / 1.12132) < 0.05


def test_O27_tabulated_compliance_nodes_and_range():
    import v10_tabulated_rheology as V
    from gensec.materials.rheology import TabulatedRheologicalModel
    m = TabulatedRheologicalModel(V.tp, V.t, V.tab.T)
    assert abs(float(m.J(365.0, 28.0)) - V.f(365.0, 28.0)) < 1e-12
    with pytest.raises(ValueError):
        m.J(50000.0, 28.0)


def test_O28_tolerances_refuse_bad_input():
    from gensec.tolerances import Tolerances
    for bad in ({"prestress": {"grout_readback_rell": 1e-6}}, {"prestress": {"grout_readback_rel": 0.0}}, {"equilibrium": {"max_iter": 0}}, {"equilibrium": {"force_rel": float("nan")}}):
        with pytest.raises(Exception):
            Tolerances.from_mapping(bad)


def test_O29_topping_cast_stress_free_changes_nothing():
    import v13_activate_bulk as V
    e = 2e-3 * (1 - np.sqrt(0.5))
    out, js, names, d = gs.run_cli(V.Y(e, -500.0, 0.0), extra=("--n-points", "60"))
    r = js["combination_summary.json"]["combinations"][0]
    cast = next(s for s in r["stages"] if s["name"] == "cast")
    assert abs(cast["cumulative"]["N_kN"] + 1020.0) < 0.01 and cast["eta_norm_beta"] < 1.0 and r["verified"] is True
