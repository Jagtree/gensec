"""Oracles added in pass 4 (all pass on the reviewed code).

O-08 decompression by statics            tests/review/probes/q27_decompression.py
O-09 demand-side prestress action        tests/review/probes/q28_prestress_action.py
O-10 biaxial history + rotation          tests/review/probes/q29_biaxial_history.py
O-11 staged ULS domain, reinforced       tests/review/probes/q33_staged_uls_reinforced.py
O-12 interval loss, eccentric tendon     tests/review/probes/q20_interval_eccentric.py
O-13 two-zone interval, AAEM by hand     tests/review/probes/q23_interval_composite_hand.py
Every reference is written out in the docstring of its probe."""
import os, sys, warnings
import numpy as np, pytest
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'probes'))
warnings.simplefilter("ignore")


def test_O08_decompression_axial_and_bending():
    import q27_decompression as D
    # N_dec = +975 kN ; M_dec = 276 kNm
    assert D.run(970.0, 0.0)[1][0]["passed"] is True
    assert D.run(980.0, 0.0)[1][0]["passed"] is False
    assert D.run(0.0, -270.0)[1][0]["passed"] is True
    assert D.run(0.0, -282.0)[1][0]["passed"] is False


def test_O09_prestress_action_statics_and_reference_point():
    import q28_prestress_action as A
    st, y, s = A.run(A.yaml_(A.SQ, "        components: []\n        prestress_actions:\n          - {P_kN: 1000, x: 150, y: 50}"))
    hand = lambda yy: -1001e3 / 90000 + 1000e3 * 100 * (yy - 150) / 6.75e8
    assert s[np.isclose(y, 5)].mean() == pytest.approx(hand(5.0), rel=2e-3)
    assert s[np.isclose(y, 295)].mean() == pytest.approx(hand(295.0), rel=3e-3)
    st, y, s = A.run(A.yaml_(A.TEE, "        components: []\n        prestress_actions:\n          - {P_kN: 1400, x: 300, y: 307.142857}"))
    assert s.min() == pytest.approx(-1401e3 / 140000, rel=1e-4)
    assert s.max() == pytest.approx(-1401e3 / 140000, rel=1e-4)


def test_O10_biaxial_history_statics_and_rotation():
    import q29_biaxial_history as B
    P = 1000e3
    hand = lambda x, y: -(P + 1e3) / 180000 - P * (-150) * (y - 300) / 5.4e9 - P * (-75) * (x - 150) / 1.35e9
    e, st, x, y, s = B.run(300, 600, 75, 150)
    for (xx, yy) in ((5.0, 5.0), (295.0, 595.0)):
        i = np.argmin((x - xx) ** 2 + (y - yy) ** 2)
        assert s[i] == pytest.approx(hand(x[i], y[i]), rel=2e-3)
    assert e == pytest.approx(5.5228e-3, rel=2e-3)
    e2, st2, x2, y2, s2 = B.run(600, 300, 450, 75)
    assert e2 == pytest.approx(e, rel=1e-9)
    assert (s2.min(), s2.max()) == pytest.approx((s.min(), s.max()), rel=1e-9)


def test_O12_interval_loss_with_eccentric_tendon():
    import q20_interval_eccentric as E
    d, tl, res, ddb = E.resolve(); tr = res.losses_trace[3][0]
    assert tr.phi[0] == pytest.approx(E.HAND["phi"], rel=1e-6)
    assert -tr.d_sigma_p["P1"] == pytest.approx(E.HAND["d_sigma"], rel=0.003)


def test_O13_two_zone_interval_matches_the_age_adjusted_hand_solution():
    import q22_interval_composite as C, q23_interval_composite_hand as H
    d, tl, res, ddb = C.resolve(); tr = res.losses_trace[2][0]
    cs1 = -tr.eps_imp_zone[0][0] - tr.phi[0] * abs(tr.sigma_zone0[0][0]) / H.E1
    cs2 = -tr.eps_imp_zone[1][0]
    s0 = lambda yy: tr.sigma_zone0[0][0] + tr.sigma_zone0[0][1] * (yy - 400.0)
    h = H.aaem(tr.phi[0], tr.phi[1], cs1, cs2, s0=s0)
    gz = lambda i, yy: tr.d_sigma_zone[i][0] + tr.d_sigma_zone[i][1] * (yy - 400.0)
    assert tr.u[0] == pytest.approx(h["a"], rel=1e-3)
    assert gz(0, 600.0) == pytest.approx(h["precast_top"], rel=2e-3)
    assert gz(1, 800.0) == pytest.approx(h["topping_top"], rel=2e-3)
    # topping: Annex B with the zone's own geometry (h0 = 120 mm)
    p = H.annexb(200.0, 120.0)
    assert tr.phi[1] == pytest.approx(p[1] * H.bcc(7.0) ** 0.3, rel=1e-4)
    assert cs2 == pytest.approx(p[3], rel=1e-3)


def test_O11_staged_uls_domain_with_reinforcement():
    """Reference values from the reviewer's brute-force staged domain
    (q33, 1201 x 801 planes): N = -2500 kN: M in [-411.5, 561.4] kNm (without the
    datum: -404.5); N = -3600 kN: [-137.9, 437.4] (without the datum: 429.4)."""
    import q33_staged_uls_reinforced as R, gs
    from gensec.solver.timeline import ConstructionTimeline
    from gensec.solver.section_state import StagedDomainManager
    d = gs.load(R.Y); sec = d["section"]
    ddb = {x['name']: {'N': x.get('N', 0.0), 'Mx': x.get('Mx', 0.0), 'My': x.get('My', 0.0)} for x in d['demands']}
    tl = ConstructionTimeline.from_block(d['construction_history']); res = tl.resolve(sec, ddb)
    mgr = StagedDomainManager(sec, biaxial=False, gen_kwargs={"n_points": 200})
    (point, stages, inactive), = tl.compile_combination(d["combinations"][0], res, sec, ddb)
    states, hashes, bundles, deact = mgr.resolve_stages(stages)
    cl = bundles[-1].cloud; g = np.column_stack([np.asarray(cl["N"], float), np.asarray(cl["M"], float)])
    lo, hi = R.Q.m_at(g, -2500e3)
    assert lo == pytest.approx(-411.5e6, rel=0.005) and hi == pytest.approx(561.4e6, rel=0.005)
    lo, hi = R.Q.m_at(g, -3600e3)
    assert hi == pytest.approx(437.4e6, rel=0.005) and lo == pytest.approx(-137.9e6, rel=0.02)
