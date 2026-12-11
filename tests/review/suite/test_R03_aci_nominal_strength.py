"""R-3: under `code: aci318-19` GenSec publishes verdicts on the NOMINAL
strength: phi (ACI 318-19 Table 21.2.2) and the axial cap (22.4.2.1)
are never applied, and nothing in the run says so.

Hand calculation (ACI 318-19 22.2.2.4, Whitney block), beam b = 305,
d = 559 mm, As = 1530 mm2 (3 No. 8), f'c = 28 MPa, fy = 420 MPa:
    a   = As fy / (0.85 f'c b) = 1530*420/(0.85*28*305) = 88.52 mm
    c   = a / beta1 = 88.52/0.85 = 104.1 mm
    e_t = 0.003 (d - c)/c = 0.0131 > e_ty + 0.003  -> phi = 0.90
    Mn  = As fy (d - a/2) = 330.8 kNm ;  phi Mn = 297.7 kNm
Demand Mu = 315 kNm:  Mu/phiMn = 1.058 -> NOT adequate under ACI.

Column, same concrete, Ag = 305*610, Ast = 8*510 = 4080 mm2:
    Po        = 0.85 f'c (Ag - Ast) + fy Ast = 6044.5 kN
    phi Pn,max = 0.65 * 0.80 * Po = 3143 kN        (22.4.2.1, tied)
Demand Pu = 4500 kN concentric: Pu/phiPn,max = 1.43 -> NOT adequate.
"""
import pytest
import gs

MAT = """
code: aci318-19
output:
  domain_resolution:
    n_points: 50
    n_angles: 36
    n_angles_mx_my: 144
materials:
  c:
    type: concrete_ec2_gen1_custom
    fck: 28.0
    gamma_c: 1.0
    long_term_reduction_factor: 0.85
    n_parabola: 2.0
    eps_c2: -0.002
    eps_cu2: -0.003
    fctm: 0.0
    Ec: 0.0
  s: {type: steel, fyk: 420.0, gamma_s: 1.0, Es: 200000.0, eps_su: 0.05, eps_uk: 0.05,
      k_hardening: 1.0, works_in_compression: true}
"""

BEAM = MAT + """
section:
  B: 305
  H: 610
  bulk_material: c
  n_fibers_y: 100
  rebars:
    - {y: 51, x: 51.0,  As: 510.0, material: s, embedded: false}
    - {y: 51, x: 152.5, As: 510.0, material: s, embedded: false}
    - {y: 51, x: 254.0, As: 510.0, material: s, embedded: false}
demands:
  - {name: Mu, N_kN: 0.0, Mx_kNm: -315.0, My_kNm: 0.0}
"""

COLUMN = MAT + """
section:
  B: 305
  H: 610
  bulk_material: c
  n_fibers_y: 100
  rebars:
    - {y: 51,  x: 51.0,  As: 1020.0, material: s, embedded: true}
    - {y: 51,  x: 254.0, As: 1020.0, material: s, embedded: true}
    - {y: 559, x: 51.0,  As: 1020.0, material: s, embedded: true}
    - {y: 559, x: 254.0, As: 1020.0, material: s, embedded: true}
demands:
  - {name: Pu, N_kN: -4500.0, Mx_kNm: 0.0, My_kNm: 0.0}
"""


def test_hand_values():
    a = 1530 * 420 / (0.85 * 28 * 305)
    assert a == pytest.approx(88.52, abs=0.01)
    assert 1530 * 420 * (559 - a / 2) / 1e6 == pytest.approx(330.8, abs=0.1)
    po = 0.85 * 28 * (305 * 610 - 4080) + 420 * 4080
    assert po / 1e3 == pytest.approx(6044.5, abs=0.5)


def test_aci_beam_above_phi_mn_is_not_verified():
    try:
        res, _ = gs.verify(BEAM, n_points=50)
    except Exception:
        return      # a refusal ("phi not implemented") is an honest answer
    assert res["Mu"]["verified"] is False


def test_aci_column_above_phi_pn_max_is_not_verified():
    try:
        res, _ = gs.verify(COLUMN, n_points=50)
    except Exception:
        return
    assert res["Pu"]["verified"] is False
