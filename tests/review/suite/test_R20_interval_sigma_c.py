"""R-20 and oracle O-06: interval losses on the simplest history, by hand with
EN 1992-1-1 eq. (5.46).  Full hand calculation in tests/review/probes/q04_interval_hand.py
(300x300 C40, centred tendon 1000 mm2 at 1300 MPa, grouted, 10000 days):
    phi = 1.5941, eps_cs = 245.5e-6, relaxation 0.8*42.77 = 34.21 MPa,
    sigma_c,QP = -(1300e3 + 1e3)/(90000 - 1000) = -14.618 MPa (statics),
    d_sigma_p = 184.93 MPa."""
import os, sys, warnings
import pytest
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'probes'))


@pytest.fixture(scope="module")
def trace():
    import q02_interval as Q
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        d, tl, res, ddb = Q.resolve()
    return res.losses_trace[3][0]


def test_O06_creep_coefficient_and_relaxation(trace):
    from q04_interval_hand import HAND
    assert trace.phi[0] == pytest.approx(HAND["phi"], rel=1e-6)
    assert -trace.d_sigma_pr["P1"] == pytest.approx(0.8 * HAND["d_pr"], rel=1e-4)


def test_O06_increments_are_in_equilibrium(trace):
    assert trace.d_sigma_zone[0][0] * 89000.0 == pytest.approx(
        -trace.d_sigma_p["P1"] * 1000.0, rel=1e-6)


def test_creep_inducing_stress_is_the_statical_one(trace):
    assert trace.sigma_c_tendon["P1"] == pytest.approx(-14.618, rel=0.005)


def test_loss_matches_eq_5_46(trace):
    from q04_interval_hand import HAND
    assert -trace.d_sigma_p["P1"] == pytest.approx(HAND["d_sigma_net"], rel=0.005)
