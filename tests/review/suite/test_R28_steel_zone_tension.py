"""R-28 and oracle O-16: steel in the resistance domain.
All-steel sections (closed-form plastic resistance, tests/review/probes/s10_steel_section.py) and a steel
plate as a material zone of a concrete block (tests/review/probes/s09_steel_zone.py: T = 355*1500 = 532.5 kN,
M_Rd = 85.9 kNm)."""
import os, sys, warnings
import numpy as np, pytest
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'probes'))
import gs
warnings.simplefilter("ignore")


def test_O16_all_steel_plate_and_I_section():
    import s10_steel_section as T
    res, ctx = gs.verify(T.Y("rect", "{B: 150, H: 10}", 0.5), n_points=100)
    N = np.asarray(ctx["nm"]["N"])
    assert N.max() == pytest.approx(532.5e3, rel=1e-3) and N.min() == pytest.approx(-532.5e3, rel=1e-3)
    res, ctx = gs.verify(T.Y("h", "{bf: 200, hf_top: 15, hf_bot: 15, bw: 9, hw: 270}", 3), n_points=100)
    a = ctx["nm_gen"].attained_moment(0.0, direction='x', side=1)
    a = a[0] if isinstance(a, (tuple, list)) else a
    assert a == pytest.approx(1.019025e6 * 355.0, rel=2e-3)


@pytest.fixture(scope="module")
def zone():
    import s09_steel_zone as Z
    return gs.verify(Z.Y, n_points=100)


def test_steel_zone_tension_capacity(zone):
    N = np.asarray(zone[1]["nm"]["N"])
    assert N.max() == pytest.approx(532.5e3, rel=0.01)


def test_steel_zone_bending_capacity(zone):
    a = zone[1]["nm_gen"].attained_moment(0.0, direction='x', side=-1)
    a = a[0] if isinstance(a, (tuple, list)) else a
    assert abs(a) == pytest.approx(85.9e6, rel=0.02)
