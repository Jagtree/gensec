r"""Phase 46 E-2 (REVIEW_02 R-7): the reference of the origin metrics.

With the origin outside, ``eta_norm_ray``, ``eta_norm_beta`` and ``eta_2D``
measure from the area / volume centroid (``eta_reference``
``'domain_centroid'``); a path metric from a base outside is not computable
(``base_outside``) and fails the verdict.  Closed cases: translated square,
triangle, translated circle, the ellipsoid of the review probe ``v01``.
"""
import numpy as np
import pytest
from scipy.spatial import ConvexHull

from gensec.solver.check import (DomainChecker, MxMyContour, NotComputable,
                                 VerificationEngine, hull_centroid,
                                 hull_distance, ray_eta)


# The domains of test_phase46_e1_exterior_distance.py.
def _cube():
    return ConvexHull(np.array([[x, y, z] for x in (0, 1) for y in (0, 1)
                                for z in (0, 1)], float))


def _ellipsoid():
    N0, a, b, c = -1000e3, 2000e3, 300e6, 150e6
    rng = np.random.default_rng(1)
    u = rng.normal(size=(20000, 3))
    u /= np.linalg.norm(u, axis=1)[:, None]
    return DomainChecker({"N": N0 + a * u[:, 0], "Mx": b * u[:, 1],
                          "My": c * u[:, 2]})


def _square_nm():
    # N-M square [1000, 2000] x [1000, 2000] (u_x = 1): the origin is
    # outside, the centroid is (1500, 1500).
    n = np.array([1000., 2000., 2000., 1000.])
    m = np.array([1000., 1000., 2000., 2000.])
    return {"N": n, "M": m, "direction": "x"}


def test_centroids_are_area_and_volume_ones():
    assert hull_centroid(_cube()) == pytest.approx([.5, .5, .5])
    tri = ConvexHull(np.array([[0, 0], [3, 0], [0, 3]], float))
    assert hull_centroid(tri) == pytest.approx([1, 1])
    # Uneven sampling: 50 points on one edge move the vertex mean, not the
    # area centroid.
    sq = [[3, 3], [4, 3], [4, 4], [3, 4]] + [[3 + t, 3] for t in
                                             np.linspace(.01, .99, 50)]
    h = ConvexHull(np.array(sq, float))
    assert hull_centroid(h) == pytest.approx([3.5, 3.5])


def test_ray_exit_from_the_centroid_of_a_translated_square():
    h = ConvexHull(np.array([[3, 3], [4, 3], [4, 4], [3, 4]], float))
    g = hull_centroid(h)
    # exit at Mx = 4: |T - G| / |R - G| = 1.5 / 0.5
    assert ray_eta(h.equations, g, np.array([5.0, 3.5]), 1e-12) == \
        pytest.approx(3.0)
    assert hull_distance(h, (5, 5)) == pytest.approx(np.sqrt(2))


def test_f_not_above_d_is_not_computable():
    ck = _ellipsoid()
    assert ck.eta_reference == "origin"
    # A reference outside (forced): F < d, no ratio exists.
    ck._ref = ck._to_norm(np.array([3900e3, 0.0, 0.0]))
    with pytest.raises(NotComputable):
        ck.eta_norm_beta(4000e3, 0.0, 0.0)


def test_v01_paths_from_an_exterior_base_are_not_computable():
    ck = _ellipsoid()
    for m in (ck.eta_path_norm_ray, ck.eta_path_norm_beta):
        with pytest.raises(NotComputable) as exc:
            m(1500e3, 0, 0, -1000e3, 0, 0)
        assert exc.value.reason == "base_outside"
    # From an interior base nothing changes (exit ratio by hand 0.9413).
    assert ck.eta_path_norm_ray(-1500e3, 100e6, 20e6,
                                -500e3, 250e6, 60e6) == \
        pytest.approx(0.9413, abs=1e-3)


def test_square_domain_measures_from_its_centroid():
    ck = DomainChecker(_square_nm())
    assert ck.eta_reference == "domain_centroid"
    assert ck._ref == pytest.approx([1500, 1500])
    assert ck.eta_norm_ray(1750, 1500) == pytest.approx(0.5)
    assert ck.eta_norm_ray(2500, 1500) == pytest.approx(2.0)
    # outside: F = 1000, d = 500 -> 2;  inside: F = 250, d = 250 -> 0.5
    assert ck.eta_norm_beta(2500, 1500) == pytest.approx(2.0)
    assert ck.eta_norm_beta(1750, 1500) == pytest.approx(0.5)


def test_translated_circle_eta_2d_from_its_centroid():
    t = np.linspace(0, 2 * np.pi, 721)[:-1]
    c = MxMyContour({"Mx": 300e6 + 100e6 * np.cos(t),
                     "My": 100e6 * np.sin(t)})
    assert c.eta_reference == "domain_centroid"
    assert c._ref == pytest.approx([300e6, 0], abs=1e-3 * 1e6)
    assert c.eta_2D(350e6, 0) == pytest.approx(0.5, abs=1e-4)
    assert c.eta_2D(500e6, 0) == pytest.approx(2.0, abs=1e-4)
    with pytest.raises(NotComputable):
        c.eta_path_2D(0.0, 0.0, 350e6, 0.0)          # base (0, 0) outside


def test_engine_writes_reason_and_fails_the_verdict():
    eng = VerificationEngine(_square_nm(), None,
                             {"eta_norm": True, "eta_norm_beta": True,
                              "eta_norm_ray": True,
                              "eta_path_norm_ray": True,
                              "eta_path_norm_beta": True},
                             n_points=10)
    r = eng.check_demand({"name": "IN", "N": 1600, "Mx": 1500, "My": 0.0})
    assert r["eta_reference"] == "domain_centroid" and r["verified"]
    # Stage 1 lands outside (N = 2500), stage 2 comes back inside: its
    # path metrics start from an exterior base.
    db = {"A": {"N": 2500.0, "Mx": 1500.0, "My": 0.0},
          "B": {"N": -900.0, "Mx": 0.0, "My": 0.0}}
    res = eng.check_combination(
        {"name": "S", "stages": [
            {"name": "s1", "components": [{"ref": "A", "factor": 1.0}]},
            {"name": "s2", "components": [{"ref": "B", "factor": 1.0}]}]},
        db)
    s2 = res["stages"][1]
    assert s2["inside"] is True
    for k in ("eta_path_norm_ray", "eta_path_norm_beta"):
        assert s2[k] is None and s2[f"{k}_not_computable"] == "base_outside"
    assert s2["verified"] is False and res["verified"] is False
