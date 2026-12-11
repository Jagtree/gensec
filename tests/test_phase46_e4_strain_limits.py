# ---------------------------------------------------------------------------
# GenSec — Copyright (c) 2026 Andrea Albero
# This file is part of GenSec.  AGPL-3.0-or-later.
# ---------------------------------------------------------------------------
"""Phase 46 E-4 (R-27): strains_within_limits is admissible_batch.

A crack in a concrete without tensile strength is not a violation; the
limits are read from one place (the predicate the domain is built on).
``analyze`` and its ``compute_eta`` run on that base: the eta of an
interior demand is the ray ratio of the resistance domain (it was ~1e8).
"""
import os
import sys

import numpy as np
import pytest
from scipy.spatial import ConvexHull

HERE = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(HERE, "review", "probes"))
sys.path.insert(0, os.path.join(HERE, "review", "oracles"))


@pytest.fixture(scope="module")
def solver():
    import gs
    import s03_moment_curvature as S
    from gensec.solver import FiberSolver
    return FiberSolver(gs.load(S.Y)["section"])


def test_a_cracked_state_is_within_limits(solver):
    from gensec.solver.analysis import AnalysisEngine
    a = AnalysisEngine(solver).analyze(-200e3, -150e6, 0.0)
    assert a["strains_ok"] is True


def test_compute_eta_is_the_ray_ratio_of_the_domain(solver):
    from gensec.solver import NMDiagram
    from gensec.solver.analysis import AnalysisEngine
    N, M = -200e3, -150e6
    r = AnalysisEngine(solver).compute_eta(N, M, 0.0)
    # Reference: exit of the ray origin -> (N, M) from the hull of the
    # N-M domain at a fine resolution (the hull is inscribed: its ratio
    # is an upper bound, close to the boundary at 400 points).
    d = NMDiagram(solver).generate(n_points=400)
    eq = ConvexHull(np.column_stack([d["N"], d["M"]])).equations
    den = eq[:, :2] @ np.array([N, M])
    t = np.min(-eq[den > 0, 2] / den[den > 0])
    assert r["converged"] and r["demand_inside"]
    assert r["eta"] == pytest.approx(1.0 / t, rel=5e-3)
    assert 0.6 < r["eta"] < 0.75          # review: about 0.67


def test_same_predicate_on_a_grid_of_planes(solver):
    rng = np.random.default_rng(46)
    e0 = rng.uniform(-4e-3, 1.2e-2, 300)
    cx = rng.uniform(-6e-5, 6e-5, 300)
    batch = solver.admissible_batch(e0, cx, np.zeros_like(e0),
                                    solver.compression_pivots())
    one = [solver.strains_within_limits(a, b) for a, b in zip(e0, cx)]
    assert np.array_equal(batch, np.array(one))
    assert 0 < batch.sum() < batch.size      # both outcomes are sampled
