"""Oracle suite O-1: published worked examples (5 cases).

[P1-P4] European Concrete Platform, "Eurocode 2 Worked Examples"
(Brussels, May 2008), Example 6.1: rectangular section b = 500,
h = 1000, d' = 50 mm, As = A's = 5000 mm2, C30/37 (fcd = 0.85*30/1.5 =
17 MPa), steel B450C (fyd = 391.3 MPa).  Published M_Rd for
N_Ed = 600 / 2000 / 5000 / 10000 kN: 2031 / 2524 / 2606 / 1000 kNm.
Table read in this session from the GeoStru RC-SEC manual, "Uniaxial
Bending Check" (https://help.geostru.eu/rcsec/en/esempio_1.htm), which
reproduces the example and reports 2035 / 2519 / 2582 / 986 with its
own fibre solver.  The published values come from the simplified
(beta-factor) method, hence the 1.2 % tolerance.

[P5] Mosley, Bungey, Hulse, "Reinforced Concrete Design to Eurocode 2",
6th ed., Example 4.2 (singly reinforced rectangular section):
published M_Rd = 284 kNm (value read in this session from the SkyCiv
EN 1992 verification page, https://skyciv.com/docs/skyciv-rc-design/
code-verification/eurocode-2/).  Input data b = 300, d = 520 mm,
As = 1470 mm2, fck = 25, fyk = 500 are the reviewer's recollection of
the book; they reproduce the published figure with the book's own
formula: s = 0.87 fyk As/(0.567 fck b) = 150.4 mm,
M = 0.87 fyk As (d - s/2) = 284.4 kNm.  The parabola-rectangle value is
0.5 % lower (283.0 kNm, closed form with 17/21 and 99/238).

Bars are declared `embedded: false`: the published calculations do not
deduct the concrete displaced by the bars.
"""
import numpy as np
import pytest
import gs
from ref_rc import Conc, Steel, RectRC
from gensec.solver import FiberSolver, NMDiagram


@pytest.fixture(scope="module")
def ecp61():
    y = gs.rect_yaml(500.0, 1000.0,
                     [(50, 5000.0, [50, 150, 250, 350, 450]),
                      (950, 5000.0, [50, 150, 250, 350, 450])],
                     fck=30.0, nfy=100, embedded=False)
    nm = NMDiagram(FiberSolver(gs.load(y)["section"]))
    ref = RectRC(500.0, 1000.0, Conc(17.0),
                 [(50, 5000.0, Steel(450 / 1.15, eps_ud=0.0675)),
                  (950, 5000.0, Steel(450 / 1.15, eps_ud=0.0675))],
                 embedded=False)
    return nm.generate(n_points=200), ref


@pytest.mark.parametrize("n_ed,m_pub", [(600, 2031), (2000, 2524),
                                        (5000, 2606), (10000, 1000)])
def test_ecp_example_6_1(ecp61, n_ed, m_pub):
    out, ref = ecp61
    _lo, hi = gs.hull_m_at_n(out["N"], out["M"], -n_ed * 1e3)
    assert hi / 1e6 == pytest.approx(m_pub, rel=0.012)
    m_ref, _ = ref.m_rd(-n_ed * 1e3, n_scan=3000)
    assert hi == pytest.approx(m_ref, rel=0.003)
    assert hi <= m_ref * 1.001          # the hull never overstates


def test_mosley_example_4_2():
    b, d, As, h = 300.0, 520.0, 1470.0, 570.0
    assert 0.87 * 500 * As * (d - 0.87 * 500 * As / (0.567 * 25 * b) / 2) \
        / 1e6 == pytest.approx(284.0, abs=0.6)
    fcd, fyd = 0.85 * 25 / 1.5, 500 / 1.15
    x = As * fyd / (17 / 21 * b * fcd)
    m_pr = As * fyd * (d - 99 / 238 * x)          # parabola-rectangle
    y = gs.rect_yaml(b, h, [(h - d, As, [60, 150, 240])], fyk=500.0,
                     nfy=114, embedded=False)
    out = NMDiagram(FiberSolver(gs.load(y)["section"])).generate(n_points=200)
    lo, hi = gs.hull_m_at_n(out["N"], out["M"], 0.0)
    m = max(-lo, hi)
    assert m / 1e6 == pytest.approx(284.0, rel=0.01)
    assert m == pytest.approx(m_pr, rel=0.002)
