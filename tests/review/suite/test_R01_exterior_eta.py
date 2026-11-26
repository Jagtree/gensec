"""R-1 / R-2: a demand outside the resistance domain must never be
reported with eta <= 1, nor be counted as verified by an envelope or by
the summary statistics.

Reference (independent of GenSec): M_Rd(N) of a doubly reinforced
rectangle 300x500, 3phi16 at y=40 and y=460, EN 1992-1-1 parabola-
rectangle (fcd = 0.85*25/1.5), bilinear steel fyd = 450/1.15, computed
by `oracles/ref_rc.py` (Gauss quadrature of the law over the strain
plane, maximised over the admissible planes of EN 1992-1-1 Fig. 6.1).
Oracle self-check against the closed form As*fyd*(d - 99/238*x):
probes/p00_oracle_selfcheck.py (ratio 1.000000).
"""
import numpy as np
import pytest
import gs
from ref_rc import Conc, Steel, RectRC

B, H = 300.0, 500.0
AS = 3 * np.pi / 4 * 16 ** 2
FCD, FYD = 0.85 * 25 / 1.5, 450 / 1.15
N_KN = -1500.0
FACTOR = 1.2          # demand moment = 1.2 x M_Rd(N): 20 % outside


def _case():
    ref = RectRC(B, H, Conc(FCD),
                 [(40, AS, Steel(FYD, eps_ud=0.0675)),
                  (460, AS, Steel(FYD, eps_ud=0.0675))], embedded=True)
    m_rd, _ = ref.m_rd(N_KN * 1e3, n_scan=4000)
    assert m_rd / 1e6 == pytest.approx(180.73, abs=0.05)   # hand value
    m_dem = round(FACTOR * m_rd / 1e6, 3)
    y = gs.rect_yaml(B, H, [(40, AS, [40, 150, 260]),
                            (460, AS, [40, 150, 260])],
                     nfy=50, nfx=1, demands=[("OUT", N_KN, m_dem, 0.0)])
    y += "\nenvelopes:\n  - name: ENV\n    members:\n      - {ref: OUT}\n"
    return gs.verify(y, n_points=50)      # 50 = CLI default --n-points


def test_exterior_demand_reports_eta_above_one():
    res, _ = _case()
    r = res["OUT"]
    assert r["inside"] is False
    # 20 % beyond capacity along M: any utilisation ratio must say > 1.
    assert max(r["eta_norm"], r["eta_norm_beta"]) > 1.0


def test_envelope_of_an_exterior_member_is_not_verified():
    res, ctx = _case()
    data, eng = ctx["data"], ctx["engine"]
    env = eng.check_envelope(data["envelopes"][0],
                             {d["name"]: d for d in data["demands"]})
    assert env["verified"] is False


def test_summary_statistics_count_the_exterior_demand_as_failed():
    from gensec.output.summary import compute_summary_stats
    res, _ = _case()
    st = compute_summary_stats(list(res.values()), "demand")
    assert st["n_fail"] == 1 and st["all_verified"] is False


def test_staged_combination_of_an_exterior_demand_is_not_verified():
    ref = RectRC(B, H, Conc(FCD),
                 [(40, AS, Steel(FYD, eps_ud=0.0675)),
                  (460, AS, Steel(FYD, eps_ud=0.0675))], embedded=True)
    m_dem = round(FACTOR * ref.m_rd(N_KN * 1e3, n_scan=4000)[0] / 1e6, 3)
    y = gs.rect_yaml(B, H, [(40, AS, [40, 150, 260]),
                            (460, AS, [40, 150, 260])],
                     nfy=50, nfx=1, demands=[("OUT", N_KN, m_dem, 0.0)])
    y += ("\ncombinations:\n  - name: STAGED\n    stages:\n      - name: s1\n"
          "        components: [{ref: OUT, factor: 1.0}]\n")
    res, ctx = gs.verify(y, n_points=50)
    data, eng = ctx["data"], ctx["engine"]
    r = eng.check_combination(data["combinations"][0],
                              {d["name"]: d for d in data["demands"]})
    assert r["inside"] is False
    assert r["verified"] is False
