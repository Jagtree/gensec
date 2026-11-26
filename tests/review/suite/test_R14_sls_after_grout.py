"""R-14: grouting changes no stress.

Square 300x300, linear concrete E = 30000 MPa (declared SLS modulus), one
tendon Ap = 1000 mm2 at the centroid jacked to 1000 MPa (P = 1000 kN), then
grouted; external demand N = -1 kN.  Closed form, before and after grouting:
    concrete = -(1000e3 + 1e3)/90000 = -11.122 MPa (gross; -11.247 net of duct)
    tendon   = 1000 MPa
Input in tests/review/probes/p28_concentric_tendon.py."""
import os, sys, warnings
import pytest
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'probes'))
import gs
from gensec.solver.timeline_run import run_sls


@pytest.fixture(scope="module")
def points():
    import p28_concentric_tendon as P
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        rec = run_sls(gs.load(P.Y), n_points=30, biaxial=False)["combinations"][0]
    return rec["points"]


def test_concrete_stress_before_grouting_matches_closed_form(points):
    c = points["jacked"]["stages"][-1]["concrete"]
    assert c["sigma_min_MPa"] == pytest.approx(-11.122, rel=0.02)


def test_concrete_keeps_its_precompression_after_grouting(points):
    c = points["grouted"]["stages"][-1]["concrete"]
    assert c["sigma_min_MPa"] == pytest.approx(-11.122, rel=0.02)


def test_tendon_stress_unchanged_by_grouting(points):
    el = [e for e in points["grouted"]["stages"][-1]["elements"] if e["kind"] == "tendon"]
    assert el[0]["sigma_MPa"] == pytest.approx(1000.0, rel=0.002)
