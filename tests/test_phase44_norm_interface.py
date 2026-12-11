# ---------------------------------------------------------------------------
# GenSec — Copyright (c) 2026 Andrea Albero
# This file is part of GenSec.  AGPL-3.0-or-later.
# ---------------------------------------------------------------------------
"""Phase 44, L-3 (REVIEW_02 R-3, decision D8): the code module is an
interface of generic slots, and a fictitious code that fills every slot
is served without any change to the kernel.

Slots exercised here, each through the consumer that reads it:
``laws`` and ``national_annexes`` (admission at load), ``law_factors``
(the law's own factors at load), ``compression_pivot`` (the domain
sweep), ``reference_modulus``, ``design_reduction`` (where the safety
format lives), ``capacity_factor`` through ``capacity_envelope`` (one
factor per point, from the point's strain state, before the envelope),
``axial_cap`` (a cut of the domain), ``gamma_P_values`` (the prestress
keyword), ``rheological_model`` (a declined slot names its code).

Reference values, by construction of the fictitious code: phi = 0.90
where eps_t >= 0.005, 0.65 where eps_t <= eps_y or no element is in
tension, linear in between; cap
= 0.80 of the factored concentric resistance for a tied member.
"""
import io
import contextlib

import numpy as np
import pytest

from gensec.io_yaml import load_yaml
from gensec.materials import codes
from gensec.materials.base import NormativeChoiceNotDeclared, ReferenceModulus
from gensec.solver import FiberSolver, NMDiagram
from gensec.solver.capacity_format import (capacity_code, cut_axial,
                                           factor_domain)
from gensec.solver.timeline_run import _document_gamma_P_provider
from gensec.solver.verdict import capacity_format_defects


def _phi(state):
    et, ey = state.eps_t, state.eps_yield
    if et is None:                       # no element in tension
        return 0.65
    if et >= 0.005:
        return 0.90
    if et <= ey:
        return 0.65
    return 0.65 + 0.25 * (et - ey) / (0.005 - ey)


class Fictitious(codes.NormativeCode):
    key = "fake_p44_iface"
    title = "fictitious code (Phase 44 L-3)"
    laws = codes.NormativeCode.laws | {"concrete_ec2_gen1_custom"}
    national_annexes = frozenset()
    gamma_P_values = {"favourable": 0.95, "unfavourable": 1.15}

    def law_factors(self, law_type, ls):
        return None                      # the declared law carries them

    def reference_modulus(self, material):
        return ReferenceModulus(value=31000.0, reference_age=28.0,
                                source="fictitious")

    def design_reduction(self, material):
        return codes.DesignReduction(where="capacity",
                                     source="fictitious: phi on capacity")

    def capacity_factor(self, state):
        return codes.CapacityFactor(value=_phi(state), source="fictitious",
                                    governed_by="eps_t")

    def axial_cap(self, P_o, confinement="tied"):
        if confinement == "tied":
            return 0.80 * P_o
        raise NormativeChoiceNotDeclared(
            f"fictitious: no cap stated for {confinement!r}",
            subject="axial cap")

    def compression_pivot(self, material):
        return codes.CompressionPivot(eps_c=-0.002, eps_cu=-0.003,
                                      source="fictitious pivot")


DOC = """
code: fake_p44_iface
output:
  domain_resolution:
    n_points: 50
    n_angles: 36
    n_angles_mx_my: 144
materials:
  c: {type: concrete_ec2_gen1_custom, fck: 28.0, gamma_c: 1.0,
      long_term_reduction_factor: 0.85, n_parabola: 2.0, eps_c2: -0.002,
      eps_cu2: -0.003, fctm: 0.0, Ec: 0.0}
  s: {type: steel, fyk: 420.0, gamma_s: 1.0, Es: 200000.0, k_hardening: 1.0,
      eps_su: 0.05, eps_uk: 0.05, works_in_compression: true}
section:
  B: 305
  H: 610
  bulk_material: c
  n_fibers_y: 120
  rebars:
    - {y: 51, x: 152.5, As: 1530.0, material: s, embedded: true}
    - {y: 559, x: 152.5, As: 400.0, material: s, embedded: true}
demands:
  - {name: D, N_kN: 0.0, Mx_kNm: 100.0, My_kNm: 0.0}
"""


@pytest.fixture()
def model(monkeypatch, tmp_path):
    monkeypatch.setitem(codes._REGISTRY, Fictitious.key, Fictitious())
    p = tmp_path / "doc.yaml"
    p.write_text(DOC, encoding="utf-8")
    with contextlib.redirect_stdout(io.StringIO()):
        data = load_yaml(str(p))
    return data


def test_load_reads_the_admission_slots(model):
    m = model["materials"]["c"]
    assert m.code.key == Fictitious.key
    assert m.code.reference_modulus(m).value == 31000.0


def test_the_sweep_reads_the_pivot_slot(model):
    nm = NMDiagram(FiberSolver(model["section"]))
    assert set(nm._pivots.values()) == {(-0.002, -0.003)}


def test_phi_is_applied_per_point_before_the_envelope(model):
    sec = model["section"]
    solver = FiberSolver(sec)
    # Phase 45 N-3: NMDiagram applies the capacity format itself; the
    # nominal domain this test factors by hand is asked for by name.
    nominal = NMDiagram(solver, capacity_format=False).generate(n_points=80)
    code = capacity_code(model["materials"].values())
    assert isinstance(code, Fictitious)
    fac = factor_domain(code, solver, nominal, confinement="tied")
    phi = fac["factor"]
    # every point scaled by the factor of its own state
    np.testing.assert_allclose(fac["N"], phi * nominal["N"], rtol=1e-12)
    np.testing.assert_allclose(fac["M"], phi * nominal["M"], rtol=1e-12)
    # both branches and the transition are present
    assert phi.max() == pytest.approx(0.90) and phi.min() == pytest.approx(0.65)
    assert np.any((phi > 0.66) & (phi < 0.89))
    # each phi is the rule evaluated on the point's own plane
    i = int(np.argmax(np.asarray(nominal["M"])))
    st = solver.sectional_state(nominal["eps0"][i], nominal["chi"][i], 0.0)
    assert phi[i] == pytest.approx(_phi(st))


def test_the_axial_cap_cuts_the_factored_domain(model):
    sec = model["section"]
    solver = FiberSolver(sec)
    fac = factor_domain(Fictitious(), solver,
                        NMDiagram(solver, capacity_format=False
                                  ).generate(n_points=80),  # N-3
                        confinement="tied")
    P = np.column_stack([fac["N"], fac["M"]])
    cut = cut_axial(Fictitious(), P, "tied")
    assert cut[:, 0].min() == pytest.approx(0.80 * P[:, 0].min(), rel=1e-12)
    # the cut keeps the tension side untouched
    assert cut[:, 0].max() == pytest.approx(P[:, 0].max())
    with pytest.raises(NormativeChoiceNotDeclared, match="fictitious"):
        cut_axial(Fictitious(), P, "spiral")


def test_gamma_P_keyword_reads_the_slot(model):
    p = _document_gamma_P_provider({"code": Fictitious.key})
    assert (p("favourable"), p("unfavourable")) == (0.95, 1.15)


def test_a_declined_slot_names_its_code(model):
    m = model["materials"]["c"]
    with pytest.raises(NormativeChoiceNotDeclared, match="fictitious"):
        m.code.rheological_model(m)


def test_the_verdict_boundary_still_stops_a_capacity_format(model):
    assert capacity_format_defects(model["materials"].values())


def test_solver_code_names_no_code():
    # D8: no string or name in the CODE of solver/ (docstrings and
    # comments excepted) names a code.  The one exception is the
    # re-export of the (5.46) closed form the review imports from
    # solver.losses (an alias with no behaviour, Phase 43).
    import ast
    import glob
    import re
    pat = re.compile(r"ec2|\baci|ntc|en ?1992|eurocode", re.I)
    allowed = {("losses.py", "ec2_5106_closed_form")}
    hits = []
    for p in sorted(glob.glob("src/gensec/solver/*.py")):
        tree = ast.parse(open(p, encoding="utf-8").read())
        docs = {id(n.body[0].value) for n in ast.walk(tree)
                if isinstance(n, (ast.Module, ast.FunctionDef,
                                  ast.AsyncFunctionDef, ast.ClassDef))
                and n.body and isinstance(n.body[0], ast.Expr)
                and isinstance(n.body[0].value, ast.Constant)}
        for n in ast.walk(tree):
            if isinstance(n, ast.Constant) and isinstance(n.value, str) \
                    and id(n) not in docs:
                s = n.value
            elif isinstance(n, ast.Name):
                s = n.id
            elif isinstance(n, ast.Attribute):
                s = n.attr
            elif isinstance(n, ast.alias):
                s = n.name
            else:
                continue
            name = p.replace("\\", "/").split("/")[-1]
            if pat.search(s) and (name, s) not in allowed:
                hits.append((name, getattr(n, "lineno", 0), s[:60]))
    assert hits == []
