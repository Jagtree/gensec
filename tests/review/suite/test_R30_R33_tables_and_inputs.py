"""R-30 (EN 10025-2 Table 7), R-31 (impossible geometry accepted), R-32 (jacking order), R-33 (mesh default),
and oracle O-21 (other tabulated values)."""
import os, sys, warnings
import numpy as np, pytest
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'probes'))
import gs
warnings.simplefilter("ignore")
from gensec.materials.en10025_properties import Steel_EN10025_2


def test_O21_en10025_S275_S355_yield_by_thickness():
    T = [10, 20, 50, 70, 90, 120]
    assert [Steel_EN10025_2("S275", t, young=200000.0).f_yk for t in T] == [275, 265, 255, 245, 235, 225]
    assert [Steel_EN10025_2("S355", t, young=200000.0).f_yk for t in T] == [355, 345, 335, 325, 315, 295]


def test_O21_sls_limits_k1_k2_k3_k5():
    from gensec.materials import verification_limits as V
    L = V.ec2_stress_limits("characteristic", fyk=500.0, fpk=1860.0)
    assert (L.k_c, L.sigma_s_tens, L.sigma_p_max) == (0.6, 400.0, 1395.0)
    assert V.ec2_stress_limits("quasi_permanent", fyk=500.0, fpk=1860.0).k_c == 0.45


def test_R30_S235_between_16_and_40_mm():
    assert Steel_EN10025_2("S235", 20, young=200000.0).f_yk == 225


def test_R30_tensile_strength_at_3_mm():
    assert Steel_EN10025_2("S355", 3.0, young=200000.0).f_uk == 470


def test_R31_bar_outside_the_section_is_refused():
    import s03_moment_curvature as S
    y = S.Y.replace("{name: A1, x: 50,  y: 50, diameter: 20,", "{name: A1, x: 50,  y: 900, diameter: 20,", 1)
    with pytest.raises(Exception):
        gs.load(y)


def test_R31_negative_width_is_refused():
    import s03_moment_curvature as S
    with pytest.raises(Exception):
        gs.load(S.Y.replace("  B: 300\n", "  B: -300\n", 1))


def test_R33_generic_shape_without_mesh_size_is_refused():
    y = """
code: ec2
output:
  domain_resolution:
    n_points: 50
    n_angles: 36
    n_angles_mx_my: 144
materials:
  conc: {type: concrete, fck: 30.0, gamma_c: 1.5, long_term_reduction_factor: 0.85, n_parabola: 2.0, eps_c2: -0.002, eps_cu2: -0.0035, fctm: 0.0, Ec: 0.0}
section:
  shape: tee
  params: {bf: 600, hf: 100, bw: 200, hw: 400}
  bulk_material: conc
  mesh_method: grid
demands:
  - {name: D, N_kN: -10.0, Mx_kNm: 0.0, My_kNm: 0.0}
"""
    with pytest.raises(Exception):
        gs.load(y)
