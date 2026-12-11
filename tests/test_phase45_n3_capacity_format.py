# ---------------------------------------------------------------------------
# GenSec — Copyright (c) 2026 Andrea Albero
# This file is part of GenSec.  AGPL-3.0-or-later.
# ---------------------------------------------------------------------------
"""Phase 45 N-3 (REVIEW_02 R-3, D8): the capacity format reaches every
verdict path.

A fictitious code reducing at the capacity -- factor 0.8 on every state,
axial cap at 0.8 of the factored concentric resistance -- is put on the
materials of an ordinary section; the nominal generator is the same
section under no capacity code.  Every verdict path must see the reduced
domain:

* the N-M and N-Mx-My domains: points scaled by 0.8 and cut at the cap;
* the Mx-My contour at N: 0.8 x the nominal contour at N / 0.8;
* the attained moment at N: 0.8 x the nominal one at N / 0.8;
* the stage domains (StagedDomainManager) and, through the same class,
  the timeline;
* the verdict: a demand between the reduced and the nominal capacity is
  not verified.

A state-dependent factor is solved by fixed point.  A code whose slots
give no value (ACI 318-19 in this build) is stopped (S-3), with
"valore non letto dalla fonte".
"""
import warnings

import numpy as np
import pytest
import yaml

from gensec.io_yaml import load_yaml
from gensec.materials.codes import (CapacityFactor, DesignReduction,
                                    NormativeCode, resolve_code)
from gensec.solver import FiberSolver, NMDiagram, VerificationEngine
from gensec.solver.check import MxMyContour
from gensec.solver.verdict import capacity_format_defects

PHI = 0.8
A1 = np.pi / 4 * 20 ** 2
XY = [(50, 50), (200, 50), (350, 50), (50, 300), (350, 300),
      (50, 550), (200, 550), (350, 550)]


class _Cap(NormativeCode):
    key = "fictitious-capacity"
    title = "Fictitious Capacity Code 2099"

    def reference_modulus(self, material):
        raise NotImplementedError

    def design_reduction(self, material):
        return DesignReduction(where="capacity", source="FCC 2099 §1")

    def capacity_factor(self, state):
        return CapacityFactor(PHI, "FCC 2099 §2", "constant")

    def axial_cap(self, P_o, confinement=None):
        return PHI * P_o


class _CapState(_Cap):
    """0.9 when the net tension strain reaches 5 per mille, 0.65 with
    none or below 2 per mille, linear between."""

    def capacity_factor(self, state):
        e = state.eps_t
        if e is None or e <= 0.002:
            return CapacityFactor(0.65, "FCC §3", "compression")
        if e >= 0.005:
            return CapacityFactor(0.9, "FCC §3", "tension")
        return CapacityFactor(0.65 + 0.25 * (e - 0.002) / 0.003,
                              "FCC §3", "transition")


def _section(tmp_path, code=None):
    doc = {
        "code": "ec2",
        "output": {"domain_resolution": {"n_points": 50, "n_angles": 36, "n_angles_mx_my": 144}},
        "materials": {
            "c": {"type": "concrete", "fck": 30.0, "gamma_c": 1.5,
                  "long_term_reduction_factor": 0.85, "n_parabola": 2.0,
                  "eps_c2": -0.002, "eps_cu2": -0.0035, "fctm": 0.0,
                  "Ec": 0.0},
            "s": {"type": "steel", "fyk": 450.0, "gamma_s": 1.15,
                  "Es": 200000.0, "k_hardening": 1.0, "eps_su": 0.01,
                  "eps_uk": 0.01, "works_in_compression": True}},
        "section": {
            "B": 400.0, "H": 600.0, "bulk_material": "c",
            "n_fibers_y": 30, "n_fibers_x": 20,
            "rebars": [{"x": float(x), "y": float(y), "As": float(A1),
                        "material": "s", "embedded": True}
                       for x, y in XY]},
    }
    p = tmp_path / "c.yaml"
    p.write_text(yaml.safe_dump(doc), encoding="utf-8")
    sec = load_yaml(str(p))["section"]
    if code is not None:
        for m in NMDiagram._section_materials(sec):
            m.code = code
    return sec


@pytest.fixture(scope="module")
def pair(tmp_path_factory):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        nom = NMDiagram(FiberSolver(_section(tmp_path_factory.mktemp("a"))))
        red = NMDiagram(FiberSolver(
            _section(tmp_path_factory.mktemp("b"), _Cap())))
    assert nom._cap is None and red._cap is not None
    return nom, red


def test_the_n_m_domain_is_factored_and_cut(pair):
    nom, red = pair
    dn, dr = nom.generate(n_points=60), red.generate(n_points=60)
    P_o = PHI * float(dn["N"].min())
    assert float(dr["N"].min()) == pytest.approx(PHI * P_o, rel=1e-9)
    assert dr["N_cap"] == pytest.approx(PHI * P_o, rel=1e-9)
    assert float(dr["N"].max()) == pytest.approx(PHI * float(dn["N"].max()))
    assert float(np.abs(dr["M"]).max()) == pytest.approx(
        PHI * float(np.abs(dn["M"]).max()), rel=1e-9)


def test_the_biaxial_domain_is_factored_and_cut(pair):
    nom, red = pair
    dn = nom.generate_biaxial(n_angles=12, n_points_per_angle=30)
    dr = red.generate_biaxial(n_angles=12, n_points_per_angle=30)
    assert float(dr["N"].min()) == pytest.approx(
        PHI * PHI * float(dn["N"].min()), rel=1e-9)
    assert float(np.abs(dr["Mx"]).max()) == pytest.approx(
        PHI * float(np.abs(dn["Mx"]).max()), rel=1e-9)


@pytest.mark.parametrize("N", [-1500e3, 0.0])
def test_the_contour_at_n_is_the_reduced_one(pair, N):
    nom, red = pair
    cr = MxMyContour(red.generate_mx_my(N, n_angles=36))
    cn = MxMyContour(nom.generate_mx_my(N / PHI, n_angles=36))
    for t in np.linspace(0, 2 * np.pi, 8, endpoint=False):
        u = (np.cos(t) * 1e6, np.sin(t) * 1e6)
        # sampled contours: the two solves run at different feasibility
        # tolerances (_feas_tol of N and of N / PHI); measured 5e-4
        assert 1 / cr.eta_2D(*u) == pytest.approx(PHI / cn.eta_2D(*u),
                                                  rel=2e-3)


def test_the_attained_moment_is_the_reduced_one(pair):
    nom, red = pair
    a = red.attained_moment(-1500e3, 'x', 1)
    b = nom.attained_moment(-1500e3 / PHI, 'x', 1)
    assert a == pytest.approx(PHI * b, rel=1e-6)


def test_beyond_the_cap_there_is_no_contour_and_no_attained_state(pair):
    _nom, red = pair
    red.generate(n_points=60)
    N = 1.01 * red._cap_N
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = red.generate_mx_my(N, n_angles=36)
    assert "beyond the axial cap" in r["reason"]
    assert red.attained_moment(N, 'x', 1) is None


def test_the_verdict_reads_the_reduced_domain(pair):
    nom, red = pair
    M = 0.9 * nom.attained_moment(-1500e3, 'x', 1)   # > 0.8 x nominal
    dem = {"name": "d", "N": -1500e3, "Mx": M, "My": 0.0}
    for nm, ok in ((nom, True), (red, False)):
        dom = nm.generate_biaxial(n_angles=36, n_points_per_angle=80)
        r = VerificationEngine(dom, nm, {"eta_2D": True},
                               n_points=80).check_demand(dem)
        assert r["verified"] is ok, (nm._cap, r)


def test_the_stage_domains_are_the_reduced_ones(tmp_path):
    from gensec.solver.section_state import StagedDomainManager
    out = {}
    for name, code in (("nom", None), ("red", _Cap())):
        sec = _section(tmp_path / name if (tmp_path / name).mkdir() is None
                       else tmp_path, code)
        mgr = StagedDomainManager(sec, biaxial=False,
                                  gen_kwargs={"n_points": 60})
        _h, bundle, _b = mgr.get_bundle(mgr.initial_state())
        out[name] = bundle
    assert out["red"].nm_gen._cap is not None
    assert float(np.abs(out["red"].cloud["M"]).max()) == pytest.approx(
        PHI * float(np.abs(out["nom"].cloud["M"]).max()), rel=1e-9)


def test_a_state_dependent_factor_is_solved_by_fixed_point(tmp_path):
    red = NMDiagram(FiberSolver(_section(tmp_path, _CapState())))
    cx = np.linspace(1e-7, 2e-5, 20)
    cy = np.zeros_like(cx)
    e0, Nd, _mx, _my = red._solve_N_design(-800e3, cx, cy, tol=1e3)
    ok = np.abs(Nd + 800e3) <= 1e3
    assert ok.sum() >= 15
    phi = red._phi(e0, cx, cy)
    assert np.all((phi >= 0.65) & (phi <= 0.9))


def test_a_code_whose_slots_give_no_value_is_stopped():
    aci = resolve_code(material_spec={}, model_code="aci318-19")

    class _M:
        code = aci
    d = capacity_format_defects([_M()])
    assert len(d) == 1 and "valore non letto dalla fonte" in d[0]
    assert "no verdict is issued under ACI 318-19" in d[0]

    class _F:
        code = _Cap()
    assert capacity_format_defects([_F()]) == []
