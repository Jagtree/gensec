"""R-2: outside the domain a utilisation ratio must grow with the
exceedance.  Demands at 1.05, 1.2, 1.5, 2.0 x M_Rd(N) (oracle
ref_rc.RectRC.m_rd, see test_R01) at N = -1500 kN."""
import numpy as np
import gs
from ref_rc import Conc, Steel, RectRC


def test_exterior_eta_is_monotone_in_the_exceedance():
    B, H = 300.0, 500.0
    As = 3 * np.pi / 4 * 16 ** 2
    ref = RectRC(B, H, Conc(0.85 * 25 / 1.5),
                 [(40, As, Steel(450 / 1.15, eps_ud=0.0675)),
                  (460, As, Steel(450 / 1.15, eps_ud=0.0675))])
    m_rd, _ = ref.m_rd(-1500e3, n_scan=4000)
    fs = (1.05, 1.2, 1.5, 2.0)
    dem = [(f"D{i}", -1500.0, round(f * m_rd / 1e6, 3), 0.0)
           for i, f in enumerate(fs)]
    y = gs.rect_yaml(B, H, [(40, As, [40, 150, 260]),
                            (460, As, [40, 150, 260])],
                     nfy=50, nfx=1, demands=dem)
    res, _ = gs.verify(y, n_points=50)
    for key in ("eta_norm", "eta_norm_beta"):
        e = [res[f"D{i}"][key] for i in range(len(fs))]
        assert all(b > a for a, b in zip(e[:-1], e[1:])), (key, e)
        assert e[-1] > 1.3, (key, e)      # demand at twice the capacity
