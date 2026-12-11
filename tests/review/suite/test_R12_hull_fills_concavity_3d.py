"""R-12: on a 3-D (biaxial-mesh) domain the convex hull is the verdict,
with no check that an admissible state attains the demand.

Reference: examples/example_strand_only_slab.yaml (1200x200, bonded
strand Ap = 700 mm2 at y = 40, eps_pe = 0.006).  Independent oracle
(ref_rc.RectRC with the EN 1992-1-1 3.3.6(7) inclined diagram):
largest sagging moment an admissible plane attains at N = +400 kN is
126.66 kNm (stable between n_scan = 2500 and 12000; GenSec's own
attained_moment gives 126.54).  A demand of 1.004 x 126.66 = 127.16 kNm
is not attainable."""
import warnings
import pytest
import gs
from ref_rc import Conc, Steel, RectRC


def test_demand_above_attained_moment_is_not_verified():
    tend = Steel(1600 / 1.15, Es=195000.0, eps_ud=0.9 * 0.035,
                 k=1860 / 1600, eps_uk=0.035, compression=False)
    ref = RectRC(1200.0, 200.0, Conc(30.0), [(40.0, 700.0, tend, 0.006)])
    m_rd = max(ref.m_rd(400e3, n_scan=n)[0] for n in (2500, 12000)) / 1e6
    assert m_rd == pytest.approx(126.66, abs=0.03)
    src = open("examples/example_strand_only_slab.yaml").read()
    y = (src[:src.index("demands:")] + "demands:\n"
         f"  - {{name: D, N_kN: 400, Mx_kNm: {-1.004 * m_rd:.4f}, My_kNm: 0.0}}\n"
         # Phase 46 E-7: the block is declared; gs.verify uses n_points
         # and 36 angles as before.
         "output:\n  domain_resolution: {n_points: 200, n_angles: 36, "
         "n_angles_mx_my: 144}\n")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        res, ctx = gs.verify(y, n_points=200)
    assert ctx["engine"].domain.ndim == 3
    assert res["D"]["verified"] is False
