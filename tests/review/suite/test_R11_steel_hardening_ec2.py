"""R-11: EN 1992-1-1 3.2.7(2)a, Fig. 3.8: the inclined top branch runs
from (fyd/Es, fyd) to (eps_uk, k fyk/gamma_s) and is cut at
eps_ud = 0.9 eps_uk.  For class C (k = 1.15, eps_uk = 7.5 %, B450C):
    sigma(eps_ud) = fyd [1 + (k-1)(eps_ud - eps_yd)/(eps_uk - eps_yd)]
                  = 391.30 * [1 + 0.15*(0.0675-0.0019565)/(0.075-0.0019565)]
                  = 391.30 * 1.13460 = 443.97 MPa
A `type: steel` declared with k_hardening = 1.15 (documented as the
f_t/f_y ratio) and eps_su = 0.0675 under `code: ec2` must not exceed it."""
import pytest
import gs


def test_inclined_branch_stress_at_eps_ud():
    y = gs.rect_yaml(300.0, 500.0, [(40, 600.0, [150])], k=1.15, esu=0.0675,
                     euk=0.075)   # eps_uk of class C, as the docstring states
    steel = gs.load(y)["section"].rebars[0].material
    fyd = 450 / 1.15
    eyd = fyd / 200000.0
    expected = fyd * (1 + 0.15 * (0.0675 - eyd) / (0.075 - eyd))
    assert expected == pytest.approx(443.97, abs=0.01)
    assert float(steel.stress(0.0675)) <= expected * (1 + 1e-6)
