"""R-19: bonding an earlier tendon stiffens the section a later jack pulls
against, so its elastic-shortening loss cannot exceed the all-unbonded one.
example_staged_injection.yaml, linear transformed-section hand values
(tests/review/probes/p35_step_losses.py, p36_driver_hypothesis.py):
    all unbonded (lower bound) : P1 1191.95, P2 1251.33 MPa
    earlier tendons bonded     : P1 1197.45, P2 1254.54 MPa"""
import warnings
import numpy as np, pytest
import gensec.solver.posttension as pt
from gensec.io_yaml import load_yaml
from gensec.solver.timeline import ConstructionTimeline


@pytest.fixture(scope="module")
def driver_final():
    seen = []
    orig = pt.grout_selfconsistent

    def wrap(section, result, indices, **kw):
        seen.append(np.asarray(result.eps_pe_eff, float) * 195000.0)
        return orig(section, result, indices, **kw)
    pt.grout_selfconsistent = wrap
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            d = load_yaml("examples/example_staged_injection.yaml")
            ddb = {x['name']: {'N': x.get('N', 0.0), 'Mx': x.get('Mx', 0.0),
                               'My': x.get('My', 0.0)} for x in d['demands']}
            ConstructionTimeline.from_block(
                d['construction_history']).resolve(d['section'], ddb)
    finally:
        pt.grout_selfconsistent = orig
    return seen[-1]


def test_loss_of_bonded_tendon_not_above_unbonded_loss(driver_final):
    assert driver_final[0] >= 1191.95 - 0.05
    assert driver_final[1] >= 1251.33 - 0.05


def test_driver_matches_hand_with_bonded_stiffness(driver_final):
    assert driver_final[0] == pytest.approx(1197.45, abs=0.5)
    assert driver_final[1] == pytest.approx(1254.54, abs=0.5)
