"""R-7: eta_2D casts its ray from (Mx, My) = (0, 0); when the origin is
not inside the Mx-My contour at the demand's N the ratio is meaningless
in both directions.

Reference (ref_rc.RectRC, section 300x500 with As = 3000 mm2 at y = 40
only, fcd = 14.17, fyd = 391.3, eps_ud = 0.01): at N = 0.90 N_min =
-2930.8 kN the admissible moments are Mx in [170.4, 295.7] kNm
(GenSec sign).  Mx = 85.2 kNm is OUTSIDE; Mx = 233.1 kNm is INSIDE."""
import warnings
import pytest
import gs
from ref_rc import Conc, Steel, RectRC

B, H, AS = 300.0, 500.0, 3000.0


def _run(flags):
    fcd, fyd = 0.85 * 25 / 1.5, 450 / 1.15
    ref = RectRC(B, H, Conc(fcd), [(40, AS, Steel(fyd, eps_ud=0.01))])
    refm = RectRC(B, H, Conc(fcd), [(460, AS, Steel(fyd, eps_ud=0.01))])
    n = 0.90 * ref.n_limits()[0]
    lo = -ref.m_rd(n, n_scan=3000)[0] / 1e6
    hi = refm.m_rd(n, n_scan=3000)[0] / 1e6
    assert lo == pytest.approx(170.4, abs=0.5)
    assert hi == pytest.approx(295.7, abs=0.5)
    dem = [("OUT", round(n / 1e3, 2), round(0.5 * lo, 3), 0.0),
           ("IN", round(n / 1e3, 2), round(0.5 * (lo + hi), 3), 0.0)]
    y = gs.rect_yaml(B, H, [(40, AS, [60, 150, 240])], nfy=50, nfx=30,
                     esu=0.01, demands=dem)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return gs.verify(y, n_points=50, flags=flags)[0]


def test_outside_demand_not_verified_when_eta_2d_is_the_only_metric():
    res = _run({"eta_norm": False, "eta_norm_beta": False, "eta_2D": True})
    assert res["OUT"]["verified"] is False


def test_inside_demand_has_eta_2d_below_one():
    res = _run({"eta_2D": True})
    assert res["IN"]["eta_2D"] <= 1.0
