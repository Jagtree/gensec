"""Oracle suite O-2: hand calculations on a doubly reinforced rectangle
and on a high-strength singly reinforced one.

Section A: b = 300, h = 500, As = A's = 3 phi16 = 603.19 mm2 at
y = 40 / 460, fcd = 0.85*25/1.5 = 14.167, fyd = 450/1.15 = 391.30 MPa,
Es = 200 GPa, eps_c2 = 2.0, eps_cu2 = 3.5 per mille, bars embedded
(displaced concrete deducted).

(a) Pure compression (EN 1992-1-1 6.1(5), pivot C: uniform 2.0 per
    mille; eps_yd = 1.957 per mille < 2.0 -> steel yields):
    N = -[fcd b h + (fyd - fcd) 2 As] = -(2125.0 + 454.97) = -2579.97 kN
(b) Pure tension: N = 2 As fyd = 472.06 kN
(c) Balanced point (top fibre at eps_cu2, bottom steel at eps_yd):
    x = 460 * 3.5/(3.5 + 1.9565) = 295.06 mm
    C = (17/21) fcd b x = 1015.2 kN acting at 99/238 x from the top
    top steel strain 3.5 (x-40)/x = 3.026 per mille -> yields, net
    stress fyd - fcd;  bottom steel: +fyd
    N = -1015.15 - 227.49 + 236.03 = -1006.6 kN
    M about mid-height = 1015.15*(250 - 122.74) + (227.49 + 236.03)*210
                       = 129.19 + 97.34 = 226.5 kNm
(d) Pure bending N = 0: no closed form with compression steel elastic;
    the reference is the independent quadrature oracle (102.44 kNm),
    bracketed by hand: > As fyd (d - 0.416 x0) with x0 the singly
    reinforced depth is not applicable; bracket check only.

Section B (fck > 50): b = 300, d = 450, h = 500, As = 1200 mm2,
C70/85: eps_c2 = 2.4, eps_cu2 = 2.7 per mille, n = 1.45 (Table 3.1),
fcd = 0.85*70/1.5 = 39.667.  With k = eps_c2/eps_cu2 the block
coefficients of (3.17) are
    alpha = 1 - k/(n+1),  beta = 1 - [1/2 - k^2/((n+1)(n+2))]/alpha
    x = As fyd/(alpha b fcd),  M = As fyd (d - beta x).
"""
import numpy as np
import pytest
import gs
from ref_rc import Conc, Steel, RectRC
from gensec.solver import FiberSolver, NMDiagram

B, H = 300.0, 500.0
AS = 3 * np.pi / 4 * 16 ** 2
FCD, FYD = 0.85 * 25 / 1.5, 450 / 1.15


@pytest.fixture(scope="module")
def sec_a():
    y = gs.rect_yaml(B, H, [(40, AS, [40, 150, 260]), (460, AS, [40, 150, 260])],
                     nfy=200)
    nm = NMDiagram(FiberSolver(gs.load(y)["section"]))
    return nm, nm.generate(n_points=200)


def test_pure_compression(sec_a):
    n_hand = -(FCD * B * H + (FYD - FCD) * 2 * AS)
    assert n_hand / 1e3 == pytest.approx(-2579.97, abs=0.05)
    assert sec_a[1]["N"].min() == pytest.approx(n_hand, rel=1e-4)


def test_pure_tension(sec_a):
    assert sec_a[1]["N"].max() == pytest.approx(2 * AS * FYD, rel=1e-4)


def test_balanced_point(sec_a):
    x = 460 * 3.5 / (3.5 + FYD / 200000 * 1e3)
    C = 17 / 21 * FCD * B * x
    n_bal = -C - AS * (FYD - FCD) + AS * FYD
    m_bal = C * (250 - 99 / 238 * x) + (AS * (FYD - FCD) + AS * FYD) * 210
    assert n_bal / 1e3 == pytest.approx(-1006.6, abs=0.5)
    assert m_bal / 1e6 == pytest.approx(226.5, abs=0.2)
    lo, hi = gs.hull_m_at_n(sec_a[1]["N"], sec_a[1]["M"], n_bal)
    assert hi == pytest.approx(m_bal, rel=0.007)       # hull chord, n=200
    assert hi <= m_bal * 1.0005                        # and never above
    att = sec_a[0].attained_moment(n_bal, 'x', 1)
    assert att == pytest.approx(m_bal, rel=0.001)


def test_pure_bending_against_quadrature_oracle(sec_a):
    ref = RectRC(B, H, Conc(FCD), [(40, AS, Steel(FYD, eps_ud=0.0675)),
                                   (460, AS, Steel(FYD, eps_ud=0.0675))])
    m_ref, _ = ref.m_rd(0.0, n_scan=4000)
    assert m_ref / 1e6 == pytest.approx(102.44, abs=0.05)
    lo, hi = gs.hull_m_at_n(sec_a[1]["N"], sec_a[1]["M"], 0.0)
    assert hi == pytest.approx(m_ref, rel=0.002)
    assert -lo == pytest.approx(hi, rel=1e-6)          # symmetric section


def test_high_strength_c70_block_coefficients():
    n, ec2, ecu = 1.45, 2.4e-3, 2.7e-3
    k = ec2 / ecu
    alpha = 1 - k / (n + 1)
    beta = 1 - (0.5 - k ** 2 / ((n + 1) * (n + 2))) / alpha
    fcd, fyd, b, d, As = 0.85 * 70 / 1.5, 450 / 1.15, 300.0, 450.0, 1200.0
    x = As * fyd / (alpha * b * fcd)
    m_hand = As * fyd * (d - beta * x)
    assert 2.7e-3 * (d - x) / x > fyd / 200000          # steel yields
    y = gs.rect_yaml(b, 500.0, [(50, As, [60, 150, 240])], fck=70.0, n=n,
                     ec2=-ec2, ecu=-ecu, nfy=200, embedded=False)
    out = NMDiagram(FiberSolver(gs.load(y)["section"])).generate(n_points=200)
    lo, hi = gs.hull_m_at_n(out["N"], out["M"], 0.0)
    assert max(-lo, hi) == pytest.approx(m_hand, rel=0.002)
