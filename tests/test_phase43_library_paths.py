# ---------------------------------------------------------------------------
# GenSec — Copyright (c) 2026 Andrea Albero
# This file is part of GenSec.  AGPL-3.0-or-later.
# ---------------------------------------------------------------------------
"""Phase 43, I-10 (R-58): library paths refuse or flag, never a silent value.

#1 unknown EN 10025-2 grade; #2 non-positive f_ck in EC2ReferenceModulus
(test_phase43_norm_slots); #3 tabulated rheology without shrinkage or
relaxation; #4 a release whose pre-removal state did not converge
(fault injection, the roadmap's way to settle the [Likely]); #5 polar
curvature without a reached limit (flag); #6 moment-curvature on a
degenerate projection.
"""
import textwrap

import numpy as np
import pytest

from gensec.io_yaml import load_yaml


# --- #1 -------------------------------------------------------------------

def test_unknown_steel_grade_is_refused():
    from gensec.materials.en10025_properties import Steel_EN10025_2
    assert Steel_EN10025_2("S355", t=20, young=200000.0).f_yk == 345
    with pytest.raises(ValueError, match="unknown grade 'S335'"):
        Steel_EN10025_2("S335", t=20, young=200000.0)


# --- #3 -------------------------------------------------------------------

def _tabulated(**kw):
    from gensec.materials.rheology import TabulatedRheologicalModel
    tp = np.array([7.0, 28.0])
    t = np.array([7.0, 28.0, 365.0])
    J = np.full((3, 2), 1.0 / 30000.0)    # rows: t, columns: t_prime
    return TabulatedRheologicalModel(tp, t, J, **kw)


def test_tabulated_without_shrinkage_or_relaxation_is_refused():
    m = _tabulated()
    with pytest.raises(NotImplementedError, match="no shrinkage"):
        m.eps_imposed(100.0, 7.0)
    with pytest.raises(NotImplementedError, match="no relaxation"):
        m.relaxation(100.0, 0.7)
    z = _tabulated(shrinkage=lambda t, ts: 0.0,
                   relaxation=lambda t, mu: 0.0)     # declared zeros
    assert z.eps_imposed(100.0, 7.0) == 0.0 and z.relaxation(100.0, 0.7) == 0.0


# --- #4 -------------------------------------------------------------------

_COLUMN = textwrap.dedent("""\
    code: ec2
    output:
      domain_resolution:
        n_points: 50
        n_angles: 36
        n_angles_mx_my: 144
    materials:
      conc: {type: concrete_ec2_gen1_custom, fck: 30.0, gamma_c: 1.5,
             long_term_reduction_factor: 0.85, n_parabola: 2.0,
             eps_c2: -0.002, eps_cu2: -0.0035, fctm: 0.0, Ec: 0.0}
      steel: {type: steel, fyk: 450, gamma_s: 1.15, Es: 200000,
              k_hardening: 1.0, eps_su: 0.01, eps_uk: 0.01, works_in_compression: true}
    section:
      B: 300
      H: 300
      bulk_material: conc
      n_fibers_y: 30
      n_fibers_x: 10
      rebars:
        - {name: B1, x: 50, y: 50, As: 314, material: steel, embedded: true}
        - {name: B2, x: 250, y: 250, As: 314, material: steel, embedded: true}
    demands:
      - {name: G, N_kN: -900.0, Mx_kNm: 0.0, My_kNm: 0.0}
      - {name: Q, N_kN: -300.0, Mx_kNm: 0.0, My_kNm: 0.0}
    combinations:
      - name: S
        stages:
          - name: g
            components: [{ref: G, factor: 1.0}]
          - name: cut
            components: []
            section_ops: {deactivate: [B1, B2], release: false}
          - name: q
            components: [{ref: Q, factor: 1.0}]
    """)


def _staged_result(tmp_path, monkeypatch=None):
    from gensec.solver import FiberSolver, NMDiagram, VerificationEngine
    from gensec.solver.section_state import StagedDomainManager
    p = tmp_path / "col.yaml"
    p.write_text(_COLUMN, encoding="utf-8")
    d = load_yaml(str(p))
    sec = d["section"]
    gen = {"n_angles": 12, "n_points_per_angle": 30}
    nmg = NMDiagram(FiberSolver(sec))
    dom = nmg.generate_biaxial(**gen)
    mgr = StagedDomainManager(sec, biaxial=True, gen_kwargs=gen)
    eng = VerificationEngine(dom, nmg, {}, n_points=30, staged_manager=mgr)
    ddb = {x["name"]: x for x in d["demands"]}
    return eng.check_combination(d["combinations"][0], ddb)


def test_unconverged_release_makes_the_stage_not_computable(
        tmp_path, monkeypatch):
    from gensec.solver.section_state import (PrestressAction,
                                             StagedDomainManager)
    clean = _staged_result(tmp_path)
    assert clean["verified"] is True            # control: the column holds

    def broken(self, prev_bundle, union_indices, cum, release=True):
        # Fault injection: the pre-removal solve "did not converge".
        return [PrestressAction(0.0, 0.0, 0.0,
                                origin="release_unconverged")]

    monkeypatch.setattr(StagedDomainManager, "deactivation_actions", broken)
    res = _staged_result(tmp_path)
    cut = [s for s in res["stages"] if s["name"] == "cut"][0]
    assert cut["verified"] is False and "did not converge" in cut[
        "not_computable"]
    assert res["verified"] is False
    # The [Likely] of R-58 #4 is false here: the stages before the
    # removal stay verified, so without the tag being consumed the
    # combination would have been reported verified.
    assert [s for s in res["stages"] if s["name"] == "g"][0]["verified"]


# --- #5 / #6 --------------------------------------------------------------

def _solver(tmp_path):
    from gensec.solver import FiberSolver, NMDiagram
    p = tmp_path / "col.yaml"
    p.write_text(_COLUMN, encoding="utf-8")
    return NMDiagram(FiberSolver(load_yaml(str(p))["section"]))


def test_polar_curvature_flags_the_directions_without_a_limit(tmp_path):
    polar = _solver(tmp_path).generate_polar_curvature(-900e3, n_angles=8,
                                                       n_chi=20)
    assert polar["limit_reached"].dtype == bool
    assert polar["limit_reached"].shape == polar["chi_u"].shape


def test_moment_curvature_on_a_degenerate_projection_is_refused(
        tmp_path, monkeypatch):
    nmg = _solver(tmp_path)
    monkeypatch.setattr(type(nmg), "_chi_max_for_direction",
                        lambda self, c, s, lx, ly: (float("nan"), 0.0, None))
    with pytest.raises(ValueError, match="no extent"):
        nmg.generate_moment_curvature(-900e3, n_chi=10)
