"""R-22 and oracle O-07: service state of a reinforced rectangle past cracking.
b = 300, h = 500, 4 phi 20 at d = 450, C30, N = 0, M = 100 kNm (Mcr = 36 kNm).
Reference: reviewer's integration of EN 1992-1-1 (3.14) with a brittle tension
branch (tests/review/probes/q09_cracked_sls.py): sigma_c = -12.57 MPa, sigma_s = 193.6 MPa.
Classical linear cracked section: 12.8 / 195.4 MPa."""
import os, sys, warnings
import pytest
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'probes'))
import gs
from gensec.solver.timeline_run import run_sls


def _run(inject_law):
    import q09_cracked_sls as Q
    d = gs.load(Q.Y % {"moduli": "moduli: {base: %r}" % Q.Ecm})
    if inject_law:
        from gensec.materials.service_concrete import ServiceConcrete
        d["combinations"][0]["sls"]["moduli"]["base"] = ServiceConcrete(
            fcm=Q.fcm, Ecm=Q.Ecm, eps_c1=Q.ec1, eps_cu1=0.0035,
            fct_eff=Q.fctm, reference_age=28.0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        rec = run_sls(d, n_points=30, biaxial=False)["combinations"][0]
    r = next(iter(rec["points"].values())) if "points" in rec else rec
    st = r["stages"][-1]
    return r, st["concrete"]["sigma_min_MPa"], max(e["sigma_MPa"] for e in st["elements"])


def test_O07_cracked_state_with_the_cracking_law():
    r, sc, ss = _run(True)
    assert sc == pytest.approx(-12.57, rel=0.005)
    assert ss == pytest.approx(193.6, rel=0.005)


def test_yaml_route_does_not_report_an_uncracked_state_as_verified():
    r, sc, ss = _run(False)
    # either the cracked steel stress, or a refusal/flag: not 35 MPa and "verified"
    assert ss == pytest.approx(193.6, rel=0.10) or r["verified"] is False
