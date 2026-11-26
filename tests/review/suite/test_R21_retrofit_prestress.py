"""R-21: a tendon declared pre-existing at sigma_pe in a `retrofit` event carries
that stress in the states the checks read.  Hand calculation in
tests/review/probes/q06_retrofit.py: existing state concrete -11.24 MPa, P1 1000 MPa;
after jacking P2 (1000 kN) against the section with P1 bonded: concrete
-21.8 MPa, P1 941.4 MPa."""
import os, sys, warnings
import pytest
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'probes'))


@pytest.fixture(scope="module")
def points():
    import q06_retrofit as Q
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return Q.run(-1000e3 / (22000 * 4.8 ** 0.3 * 89000.0))


def _p1(pt):
    return [e for e in pt["stages"][-1]["elements"] if e["union_index"] == 0][0]["sigma_MPa"]


def test_existing_tendon_reads_its_declared_stress(points):
    assert _p1(points["existing"]) == pytest.approx(1000.0, rel=0.01)


def test_existing_concrete_stress(points):
    c = points["existing"]["stages"][-1]["concrete"]
    assert c["sigma_min_MPa"] == pytest.approx(-11.24, rel=0.02)


def test_state_after_new_jack(points):
    c = points["jacked"]["stages"][-1]["concrete"]
    assert c["sigma_min_MPa"] == pytest.approx(-21.8, rel=0.02)
    assert _p1(points["jacked"]) == pytest.approx(941.4, rel=0.01)
