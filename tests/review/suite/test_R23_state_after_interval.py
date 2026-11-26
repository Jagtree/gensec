"""R-23: the stage state stored after an interval reproduces the loss the interval computed.
Concentric case (tests/review/probes/q02_interval.py, q21_interval_state.py): GenSec's loss trace
gives the tendon at 1300 - 187.17 = 1112.83 MPa (eq. 5.46, age-adjusted).  The stored state
(tendon eps_override + imposed concrete strain), solved in a linear view under the external
demand, must return that stress."""
import io, contextlib, runpy, warnings, re
import pytest


def test_tendon_stress_in_the_stored_state_equals_the_loss_trace():
    buf = io.StringIO()
    with warnings.catch_warnings(), contextlib.redirect_stdout(buf):
        warnings.simplefilter("ignore")
        runpy.run_path("tests/review/probes/q21_interval_state.py", run_name="__main__")
    lines = [l for l in buf.getvalue().splitlines() if "read-back" in l]
    t0 = float(re.search(r"= ([\d.]+) MPa", lines[0]).group(1))
    t1 = float(re.search(r"= ([\d.]+) MPa", lines[1]).group(1))
    trace = float(re.search(r"loss trace: ([\d.]+) MPa", lines[1]).group(1))
    assert t0 == pytest.approx(1300.0, abs=0.05)          # before the interval: consistent
    assert t1 == pytest.approx(trace, abs=2.0)
