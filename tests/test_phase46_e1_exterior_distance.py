r"""Phase 46 E-1 (REVIEW_02 R-1, R-2): exterior eta from the exact distance.

Outside the domain ``eta_norm = 1 + d/D_max`` and ``eta_norm_beta =
F/(F - d)`` with ``d`` the exact euclidean distance from the polytope (the
nearest facet plane under-reads it near edges and vertices); interior
values unchanged; ``F <= d`` is not computable, never ``inf``.  Closed
cases: the unit cube, the ellipsoid of the review probe ``v01``.
"""
import numpy as np
import pytest
from scipy.spatial import ConvexHull

from gensec.solver.check import (DomainChecker, NotComputable,
                                 VerificationEngine, hull_distance)


def _cube():
    return ConvexHull(np.array([[x, y, z] for x in (0, 1) for y in (0, 1)
                                for z in (0, 1)], float))


@pytest.mark.parametrize("p, d", [
    ((2, .5, .5), 1.0),                 # facing a face
    ((2, 2, .5), np.sqrt(2)),           # facing an edge
    ((2, 2, 2), np.sqrt(3)),            # facing a vertex
    ((.5, .5, -3), 3.0),
    ((.9, .5, .5), .1),                 # inside: distance to the boundary
])
def test_cube_distance(p, d):
    assert hull_distance(_cube(), p) == pytest.approx(d, abs=1e-12)


def test_nearest_plane_underreads_outside_an_edge():
    # The pre-E-1 metric at (2, 2, .5): min |plane distance| = 0.5, from
    # the z = 0 / z = 1 planes the point does not face; the true one is
    # sqrt 2.
    h = _cube()
    signed = h.equations[:, :-1] @ (2, 2, .5) + h.equations[:, -1]
    assert np.min(np.abs(signed)) == pytest.approx(0.5)
    assert hull_distance(h, (2, 2, .5)) == pytest.approx(np.sqrt(2))


def _ellipsoid():
    N0, a, b, c = -1000e3, 2000e3, 300e6, 150e6
    rng = np.random.default_rng(1)
    u = rng.normal(size=(20000, 3))
    u /= np.linalg.norm(u, axis=1)[:, None]
    return DomainChecker({"N": N0 + a * u[:, 0], "Mx": b * u[:, 1],
                          "My": c * u[:, 2]})


#: Normalised space: u_x = 600e6 / 4000e3 = 150, v_y = 600e6 / 300e6 = 2,
#: so the ellipsoid is the sphere of radius 300e6 centred at N = -150e6
#: and D_max = 300e6.  (4000 kN, 0, 0) -> 600e6: d = 450e6, F = 600e6:
#: eta_norm = 1 + 1.5 = 2.5, eta_norm_beta = 600/150 = 4.
#: (-9000 kN, 0, 0) -> -1350e6: d = 900e6, F = 1350e6: 4.0 and 3.0.
#: Tolerance: the hull of 20 000 surface points is inscribed in the sphere
#: (relative chord sag ~ 1e-3).
@pytest.mark.parametrize("N, en, enb", [(4000e3, 2.5, 4.0),
                                        (-9000e3, 4.0, 3.0)])
def test_ellipsoid_exterior_metrics_match_the_hand_values(N, en, enb):
    ck = _ellipsoid()
    assert ck.eta_norm(N, 0.0, 0.0) == pytest.approx(en, abs=5e-3)
    assert ck.eta_norm_beta(N, 0.0, 0.0) == pytest.approx(enb, abs=5e-3)


def test_interior_metrics_are_the_nearest_plane_ones():
    ck = _ellipsoid()
    p = ck._to_norm(np.array([-1500e3, 100e6, 20e6]))
    signed = ck._equations[:, :-1] @ p + ck._equations[:, -1]
    d = float(np.min(np.abs(signed)))
    assert ck.eta_norm(-1500e3, 100e6, 20e6) == 1.0 - d / ck._D_max
    F = float(np.linalg.norm(p))
    assert ck.eta_norm_beta(-1500e3, 100e6, 20e6) == F / (F + d)


def test_exterior_metrics_grow_with_the_exceedance():
    ck = _ellipsoid()
    e = [(ck.eta_norm(-1000e3, f * 300e6, 0.0),
          ck.eta_norm_beta(-1000e3, f * 300e6, 0.0))
         for f in (1.05, 1.2, 1.5, 2.0)]
    for i in (0, 1):
        s = [x[i] for x in e]
        assert all(b > a for a, b in zip(s, s[1:])), s
        assert s[0] > 1.0


def _square_nm():
    # N-M square [1000, 2000] x [1000, 2000] (u_x = 1): the origin is
    # outside, the centroid is (1500, 1500).
    n = np.array([1000., 2000., 2000., 1000.])
    m = np.array([1000., 1000., 2000., 2000.])
    return {"N": n, "M": m, "direction": "x"}


def test_metric_not_computable_reaches_the_verdict(monkeypatch):
    eng = VerificationEngine(_square_nm(), None,
                             {"eta_norm": True, "eta_norm_beta": True},
                             n_points=10)

    def boom(*a):
        raise NotComputable("forced")
    monkeypatch.setattr(eng.domain, "eta_norm_beta", boom)
    r = eng.check_demand({"name": "D", "N": 1500, "Mx": 1500, "My": 0.0})
    assert r["eta_norm_beta"] is None
    assert r["eta_norm_beta_not_computable"] == "forced"
    assert r["verified"] is False
