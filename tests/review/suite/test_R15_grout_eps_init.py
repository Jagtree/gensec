"""R-15: locked-in strain of tendons grouted after an earlier tendon.

examples/example_staged_injection.yaml: P1, P2, P3 (1500 mm2 at y = 150, 200,
250) are jacked to 1300 MPa and grouted one at a time on a 400x1200 section
(Ecm = 22000*(48/10)^0.3 = 35220 MPa, EN 1992-1-1 Table 3.1; 628 mm2 bars at
y = 1140) under G1 (N = -420 kN, Mx = -640 kNm).  Linear staged hand
calculation on the transformed section (tests/review/probes/p26_grout_hypotheses.py):
    eps_init = sigma_p0/Ep - eps_c(y_tendon) at its own grout
             = 6.860 / 7.113 / 7.306 permil
and the last-jacked tendon reads 1300 MPa in the bonded section under G1."""
import os, sys, warnings
import numpy as np, pytest
from gensec.io_yaml import load_yaml
from gensec.solver.timeline import ConstructionTimeline

HAND = {"P1": 6.860e-3, "P2": 7.113e-3, "P3": 7.306e-3}


@pytest.fixture(scope="module")
def eps_init():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        d = load_yaml("examples/example_staged_injection.yaml")
        ddb = {x['name']: {'N': x.get('N', 0.0), 'Mx': x.get('Mx', 0.0),
                           'My': x.get('My', 0.0)} for x in d['demands']}
        res = ConstructionTimeline.from_block(
            d['construction_history']).resolve(d['section'], ddb)
    return res.grout_eps_init


def test_first_tendon_matches_hand(eps_init):
    assert eps_init["P1"] == pytest.approx(HAND["P1"], rel=2e-3)


@pytest.mark.parametrize("name", ["P2", "P3"])
def test_later_tendons_match_hand(eps_init, name):
    # 1 % of eps_init is 14 MPa of tendon stress
    assert eps_init[name] == pytest.approx(HAND[name], rel=0.01)
