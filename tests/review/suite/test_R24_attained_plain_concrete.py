"""R-24: attained moment of an unreinforced no-tension section, by statics.
300x800, fcd = 17 MPa, parabola-rectangle: block 0.8095*fcd*b*x at 0.416*x from the face.
N = -500 kN: x = 121.1 mm, M = 500e3*(400 - 50.4) = 174.8 kNm."""
import os, sys, warnings
import pytest
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'probes'))
import gs


def test_attained_moment_reaches_the_ultimate_state():
    import q30_staged_uls as Q
    i = Q.Y.index("construction_history:")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        res0, ctx = gs.verify(Q.Y[:i].replace("schema_version: 1\n", ""), n_points=60)
        a = ctx["nm_gen"].attained_moment(-500e3, direction='x', side=1)
    a = a[0] if isinstance(a, (tuple, list)) else a
    assert a == pytest.approx(174.8e6, rel=0.02)
