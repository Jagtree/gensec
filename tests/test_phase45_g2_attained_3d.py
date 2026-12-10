# ---------------------------------------------------------------------------
# GenSec — Copyright (c) 2026 Andrea Albero
# This file is part of GenSec.  AGPL-3.0-or-later.
# ---------------------------------------------------------------------------
"""Phase 45 G-2 (REVIEW_02 R-12): the attained check on 3-D domains.

The 3-D domain is read as a stack of N slices (D0-3 (c)): a demand inside
the 3-D convex hull is verified only if the Mx-My contour of the
admissible states at its own N carries it.  The cases are the Phase 40
concavity cases (tests/data/audit02), here on their 3-D domain:

* D2_brittle_tension (AUD-D-2): uniaxial hull at N = 50 kN 39.931 kNm,
  attained about 16 % less (test_phase40_physics.TestD2MeasuredConcavity);
  a demand at 0.98 x hull lies in the filled-in region.
* D1_plastic_rho4: convex; demands at 0.995 x hull stay verified.
"""
import os
import warnings

import pytest

DATA = os.path.join(os.path.dirname(__file__), "data", "audit02")


def _biaxial(case):
    from gensec.io_yaml import load_yaml
    from gensec.solver.capacity import NMDiagram
    from gensec.solver.check import VerificationEngine
    from gensec.solver.integrator import FiberSolver
    sec = load_yaml(os.path.join(DATA, case))["section"]
    nm = NMDiagram(FiberSolver(sec))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = nm.generate_biaxial(n_angles=36, n_points_per_angle=200)
    eng = VerificationEngine(r, nm, {"eta_norm": True}, n_points=200)
    assert eng.domain.ndim == 3
    return nm, eng


def _hull_mx(nm, Nq_kN, n_points=800):
    """The uniaxial hull moment at N (as test_phase40_physics._hull_M)."""
    import numpy as np
    from scipy.spatial import ConvexHull
    r = nm.generate(n_points=n_points, direction="x")
    P = np.column_stack([r["N_kN"], r["M_kNm"]])
    best = None
    for a, b in ConvexHull(P).simplices:
        (n1, m1), (n2, m2) = P[a], P[b]
        if (n1 - Nq_kN) * (n2 - Nq_kN) <= 0 and n1 != n2:
            m = m1 + (Nq_kN - n1) / (n2 - n1) * (m2 - m1)
            best = m if best is None else max(best, m)
    return best


@pytest.fixture(scope="module")
def brittle():
    return _biaxial("D2_brittle_tension.yaml")


def test_the_filled_in_point_is_not_verified_on_the_3d_domain(brittle):
    nm, eng = brittle
    hm = _hull_mx(nm, 50.0)
    assert hm == pytest.approx(39.931, abs=1e-3)
    res = eng.check_demand({"name": "d", "N": 50e3,
                            "Mx": 0.98 * hm * 1e6, "My": 0.0})
    assert res["inside"] is True
    assert res["verified"] is False
    assert "domain not convex at N = 50.000 kN" in res["convexity_verdict"]


def test_a_point_the_section_carries_is_verified_on_the_3d_domain(brittle):
    nm, eng = brittle
    hm = _hull_mx(nm, 200.0)
    res = eng.check_demand({"name": "d", "N": 200e3,
                            "Mx": 0.98 * hm * 1e6, "My": 0.0})
    assert res["verified"] is True
    assert "convexity_verdict" not in res


def test_a_convex_3d_domain_near_its_boundary_is_untouched():
    nm, eng = _biaxial("D1_plastic_rho4.yaml")
    for Nq in (-3000.0, -1000.0, 0.0, 1000.0):
        hm = _hull_mx(nm, Nq, n_points=200)
        res = eng.check_demand({"name": "d", "N": Nq * 1e3,
                                "Mx": 0.995 * hm * 1e6, "My": 0.0})
        assert "convexity_verdict" not in res, (Nq, res)


def test_a_demand_well_inside_is_settled_by_the_cloud(brittle, monkeypatch):
    """The curvatures of the cloud near N, solved again at N, carry a
    demand well inside: the Mx-My contour is not generated for it."""
    nm, eng = brittle
    hm = _hull_mx(nm, 200.0)

    def _no_sweep(*a, **k):
        raise AssertionError("contour generated for an interior demand")
    monkeypatch.setattr(nm, "generate_mx_my", _no_sweep)
    res = eng.check_demand({"name": "d", "N": 200e3,
                            "Mx": 0.5 * hm * 1e6, "My": 0.0})
    assert res["verified"] is True
