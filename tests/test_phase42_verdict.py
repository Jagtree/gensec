"""Phase 42, S-1: one verdict (REVIEW_02 D1-i; R-1, R-40, R-47).

``verified = solved and finite and inside and attained``, issued by
:mod:`gensec.solver.verdict` for demands, simple and staged combinations,
envelopes, anchored combinations and the summary statistics.  The reviewer's
reproducers (tests/review) pin the cases of the findings; this file pins the
invariant over two sections and every aggregate.
"""
import math

import numpy as np
import pytest

from gensec.geometry import RebarLayer, RectSection
from gensec.materials import Concrete, Steel
from gensec.output.summary import compute_summary_stats
from gensec.solver import FiberSolver, NMDiagram, VerificationEngine
from gensec.solver.timeline import governing_point
from gensec.solver.verdict import all_verified, issue_verdict


# ------------------------------------------------------------------
#  The function itself
# ------------------------------------------------------------------

@pytest.mark.parametrize("inside, etas, failure, expected", [
    (True, [0.5, 0.9], None, True),
    (True, [], None, True),                 # no metric enabled: membership
    (False, [0.5], None, False),            # exterior: never verified
    (False, [1.0], None, False),            # exterior eta rounding to 1
    (True, [0.5, 1.0000001], None, False),
    (True, [0.5, None], None, False),       # asked for, not computable
    (True, [0.5, math.nan], None, False),
    (True, [math.inf], None, False),
    (True, [0.5], "domain not convex", False),
    (None, [0.5], None, False),             # membership unknown
])
def test_issue_verdict(inside, etas, failure, expected):
    assert issue_verdict(inside=inside, etas=etas,
                         attained_failure=failure) is expected


def test_all_verified_needs_a_part_and_every_part():
    assert all_verified([]) is False
    assert all_verified([{"verified": True}]) is True
    assert all_verified([{"verified": True}, {"verified": False}]) is False
    assert all_verified([{"verified": True}, {}]) is False
    assert all_verified([{"verified": 1}]) is False     # only True counts


# ------------------------------------------------------------------
#  The invariant on real domains
# ------------------------------------------------------------------

def _materials():
    c = Concrete(fck=25.0, gamma_c=1.5, long_term_reduction_factor=0.85,
                 n_parabola=2.0, eps_c2=-0.002, eps_cu2=-0.0035, fct=0.0,
                 Ec=0.0)
    s = Steel(fyk=450.0, gamma_s=1.15, Es=200000.0, k_hardening=1.0,
              eps_su=0.01, works_in_compression=True, eps_uk=0.01)
    return c, s


def _biaxial():
    c, s = _materials()
    As = np.pi / 4 * 16 ** 2
    rb = [RebarLayer(y=45, x=45, As=As, material=s, embedded=True),
          RebarLayer(y=45, x=255, As=As, material=s, embedded=True),
          RebarLayer(y=455, x=45, As=As, material=s, embedded=True),
          RebarLayer(y=455, x=255, As=As, material=s, embedded=True)]
    sec = RectSection(B=300, H=500, bulk_material=c, rebars=rb,
                      n_fibers_y=30, n_fibers_x=15)
    nm = NMDiagram(FiberSolver(sec))
    return nm, nm.generate_biaxial(n_angles=24, n_points_per_angle=60)


def _uniaxial():
    c, s = _materials()
    rb = [RebarLayer(y=40, As=942.5, material=s, embedded=True),
          RebarLayer(y=560, As=942.5, material=s, embedded=True)]
    sec = RectSection(B=300, H=600, bulk_material=c, rebars=rb,
                      n_fibers_y=120, n_fibers_x=1)
    nm = NMDiagram(FiberSolver(sec))
    return nm, nm.generate(200)


@pytest.fixture(scope="module", params=["biaxial", "uniaxial"])
def engine(request):
    nm, dom = _biaxial() if request.param == "biaxial" else _uniaxial()
    flags = {"eta_norm": True, "eta_norm_beta": True, "eta_norm_ray": True,
             "eta_2D": False, "eta_path": True, "eta_path_2D": False}
    return VerificationEngine(dom, nm, flags, n_points=80), request.param


def _demands(kind):
    """Demands along rays, from deep inside to twice beyond the boundary."""
    out = []
    for N in (-1500e3, -500e3, 0.0, 200e3):
        for ang in np.linspace(0.0, 2 * np.pi, 8, endpoint=False):
            for r in (50e6, 150e6, 300e6, 600e6):
                Mx = r * np.cos(ang)
                My = r * np.sin(ang) if kind == "biaxial" else 0.0
                out.append({"name": f"d{len(out)}", "N": N, "Mx": Mx,
                            "My": My})
    return out


def test_verified_implies_inside_and_the_converse(engine):
    eng, kind = engine
    seen = {True: 0, False: 0}
    for d in _demands(kind):
        r = eng.check_demand(d)
        etas = [r[k] for k in ("eta_norm", "eta_norm_beta", "eta_norm_ray")]
        if r["verified"]:
            assert r["inside"] is True, r
            assert all(e <= 1.0 for e in etas), r
        if (r["inside"] and all(e < 1.0 for e in etas)
                and "convexity_verdict" not in r):
            assert r["verified"] is True, r
        seen[r["verified"]] += 1
    assert seen[True] > 0 and seen[False] > 0      # both sides exercised


# ------------------------------------------------------------------
#  Aggregates
# ------------------------------------------------------------------

def test_staged_combination_with_an_exterior_stage_is_not_verified(engine):
    eng, kind = engine
    db = {"G": {"N": -300e3, "Mx": 20e6, "My": 0.0},
          "OUT": {"N": 0.0, "Mx": 5000e6, "My": 0.0}}
    staged = {"name": "S", "stages": [
        {"name": "s1", "components": [{"ref": "G", "factor": 1.0}]},
        {"name": "s2", "components": [{"ref": "OUT", "factor": 1.0}]},
        {"name": "s3", "components": [{"ref": "OUT", "factor": -1.0}]}]}
    r = eng.check_combination(staged, db)
    # s3 is back inside, but its path starts from an exterior base: that
    # metric is REVIEW_02 R-7 (Phase 46), so s3 is not pinned here.
    assert [s["verified"] for s in r["stages"][:2]] == [True, False]
    assert r["verified"] is False                   # an exterior stage fails


def test_staged_combination_with_a_nan_stage_is_not_verified(engine):
    eng, _ = engine
    db = {"G": {"N": -300e3, "Mx": 20e6, "My": 0.0}}
    staged = {"name": "S", "stages": [
        {"name": "s1", "components": [{"ref": "G", "factor": 1.0}]},
        {"name": "s2", "components": [{"ref": "G", "factor": float("nan")}]}]}
    assert eng.check_combination(staged, db)["verified"] is False


def test_envelope_verdicts(engine):
    eng, _ = engine
    db = {"IN": {"N": -300e3, "Mx": 20e6, "My": 0.0},
          "OUT": {"N": 0.0, "Mx": 5000e6, "My": 0.0}}
    ok = eng.check_envelope({"name": "E", "members": [{"ref": "IN"}]}, db)
    bad = eng.check_envelope({"name": "E", "members": [{"ref": "IN"},
                                                       {"ref": "OUT"}]}, db)
    empty = eng.check_envelope({"name": "E", "members": []}, db)
    assert (ok["verified"], bad["verified"], empty["verified"]) == \
        (True, False, False)


def test_governing_point_needs_every_point_verified():
    ok = {"verified": True, "eta_governing": 0.6}
    assert governing_point({"a": ok, "b": ok})["verified"] is True
    g = governing_point({"a": ok, "b": {"eta_governing": float("nan")}})
    assert g["verified"] is False and g["not_verified_points"] == ["b"]
    g = governing_point({"a": ok, "b": {"verified": False,
                                        "eta_governing": 1.0}})
    assert g["verified"] is False
    assert governing_point({})["verified"] is False


def test_summary_counts_verdicts_not_eta():
    rows = [{"name": "a", "eta_norm": 0.5, "verified": True},
            {"name": "b", "eta_norm": 1.0, "verified": False},   # exterior
            {"name": "c", "eta_norm": 0.7}]                      # no verdict
    st = compute_summary_stats(rows, "demand")
    assert (st["n_verified"], st["n_fail"], st["all_verified"]) == \
        (1, 2, False)
