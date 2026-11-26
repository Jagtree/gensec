"""O-05: bonded pre-tensioned strand, statics + compatibility
(tests/review/probes/q01_pretension_sls.py): concrete -10.22 MPa, tendon 908.6 MPa."""
import os, sys, warnings
import pytest
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'probes'))
import gs
from gensec.solver.timeline_run import run_sls


def test_pretensioned_strand_closed_form():
    import q01_pretension_sls as Q
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        rec = run_sls(gs.load(Q.Y), n_points=30, biaxial=False)["combinations"][0]
    r = rec.get("result", rec)
    st = (r["stages"] if "stages" in r else next(iter(r["points"].values()))["stages"])[-1]
    assert st["concrete"]["sigma_min_MPa"] == pytest.approx(-10.22, rel=0.002)
    assert st["elements"][0]["sigma_MPa"] == pytest.approx(908.6, rel=0.002)
