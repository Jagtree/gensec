"""Phase 42, S-5 (REVIEW_02 R-5): My is refused on a 2-D domain, not dropped.

A section classified uniaxial (triangle mesh, single fibre column) gets an
N-Mx domain; DomainChecker._make_point used to build (N, Mx) and drop My,
so a demand at 3.8 times the biaxial capacity was verified.  Phase 45 G-1
gave triangle meshes their 3-D domain; on a section that is truly one
column (or one row) of points the demand is still refused.
"""
import pytest

from gensec.geometry import RebarLayer, RectSection
from gensec.materials import Concrete, Steel
from gensec.solver import FiberSolver, NMDiagram, VerificationEngine


@pytest.fixture(scope="module")
def engine_2d():
    c = Concrete(fck=25.0, gamma_c=1.5, long_term_reduction_factor=0.85,
                 n_parabola=2.0, eps_c2=-0.002, eps_cu2=-0.0035, fct=0.0,
                 Ec=0.0)
    s = Steel(fyk=450.0, gamma_s=1.15, Es=200000.0, k_hardening=1.0,
              eps_su=0.01, works_in_compression=True, eps_uk=0.01)
    sec = RectSection(B=300, H=600, bulk_material=c,
                      rebars=[RebarLayer(y=40, As=942.5, material=s, embedded=True),
                              RebarLayer(y=560, As=942.5, material=s, embedded=True)],
                      n_fibers_y=120, n_fibers_x=1)
    nm = NMDiagram(FiberSolver(sec))
    dom = nm.generate(200)
    flags = {"eta_norm": True, "eta_2D": False, "eta_path": True,
             "eta_path_2D": False}
    eng = VerificationEngine(dom, nm, flags, n_points=80)
    assert eng.domain.ndim == 2
    return eng


def test_a_demand_with_my_is_refused_and_named(engine_2d):
    with pytest.raises(ValueError, match="'D'.*My = 50 kNm.*two-dimensional"):
        engine_2d.check_demand({"name": "D", "N": -500e3, "Mx": 50e6,
                                "My": 50e6})


def test_a_demand_without_my_is_checked(engine_2d):
    r = engine_2d.check_demand({"name": "D", "N": -500e3, "Mx": 50e6,
                                "My": 0.0})
    assert r["verified"] is True


@pytest.mark.parametrize("kind", ["simple", "staged", "envelope"])
def test_my_reaching_the_domain_through_an_aggregate_is_refused(engine_2d,
                                                                kind):
    db = {"G": {"N": -500e3, "Mx": 50e6, "My": 0.0},
          "W": {"N": 0.0, "Mx": 0.0, "My": 30e6}}
    with pytest.raises(ValueError, match="two-dimensional"):
        if kind == "simple":
            engine_2d.check_combination(
                {"name": "C", "components": [{"ref": "G", "factor": 1.0},
                                             {"ref": "W", "factor": 1.0}]},
                db)
        elif kind == "staged":
            engine_2d.check_combination(
                {"name": "C", "stages": [
                    {"name": "s1", "components": [{"ref": "G",
                                                   "factor": 1.0}]},
                    {"name": "s2", "components": [{"ref": "W",
                                                   "factor": 1.0}]}]},
                db)
        else:
            engine_2d.check_envelope(
                {"name": "E", "members": [{"ref": "G"}, {"ref": "W"}]}, db)
