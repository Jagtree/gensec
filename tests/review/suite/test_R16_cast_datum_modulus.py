"""R-16 and oracle O-04: two-stage composite section, linear, by hand.
Full hand calculation in the docstring of tests/review/probes/p30_two_stage_composite.py
(precast 300x600 loaded by Mx = -90 kNm, topping 300x200 cast stress-free,
then Mx = -120 kNm on the composite; E2/E1 = 2/3).
Hand: topping top fibre row (y = 795) -3.137 MPa, precast bottom row (y = 5)
+9.014 MPa, for ANY E1 (only the ratio enters).  The reported stress field
must also balance the external demand (N = 0, Mx = -210 kNm)."""
import os, sys, warnings
import numpy as np, pytest
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'probes'))
import gs
from gensec.solver.timeline_run import run_sls

ECM45 = 22000 * 5.3 ** 0.3


def field(E1):
    import p30_two_stage_composite as P
    y_ = P.Y.replace("base: 30000.0, topping: 20000.0",
                     f"base: {E1!r}, topping: {E1 * 2 / 3!r}")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = run_sls(gs.load(y_), n_points=30, biaxial=False)
    b = r["combinations"][0]["points"]["service"]["stages"][-1]["fiber_field"]["bulk"]
    return np.asarray(b["y"]), np.asarray(b["sigma"]), np.asarray(b["dA"])


def test_O04_two_stage_composite_with_code_modulus():
    y, s, dA = field(ECM45)
    assert s[np.isclose(y, 795.0)].mean() == pytest.approx(-3.1367, rel=2e-3)
    assert s[np.isclose(y, 5.0)].mean() == pytest.approx(9.0140, rel=2e-3)
    assert s[np.isclose(y, 605.0)].mean() == pytest.approx(-1.7254, rel=2e-3)


@pytest.mark.parametrize("E1", [30000.0, 45000.0])
def test_topping_stress_with_declared_modulus(E1):
    y, s, dA = field(E1)
    assert s[np.isclose(y, 795.0)].mean() == pytest.approx(-3.1367, rel=0.01)


@pytest.mark.parametrize("E1", [30000.0, 45000.0])
def test_reported_field_balances_the_external_demand(E1):
    y, s, dA = field(E1)
    assert abs(np.sum(s * dA)) < 1e3                      # N = 0 within 1 kN
    assert np.sum(s * dA * (y - 400.0)) == pytest.approx(-210e6, rel=0.005)
