# ---------------------------------------------------------------------------
# GenSec — Copyright (c) 2026 Andrea Albero
# This file is part of GenSec.  AGPL-3.0-or-later.
# ---------------------------------------------------------------------------
"""Phase 44, L-1 (REVIEW_02 R-55, decision D6): one closed strain limit.

Admissibility and every law that ruptures read the same band
(gensec.tolerances.limit_upper / limit_lower): a strain *at* the limit
(inside the band) is admissible and carries the law's value; a strain
beyond the band is inadmissible and the law returns zero.  Until Phase 44
a plane rounded one ulp past a bar's or strand's limit was admissible and
integrated with the element at sigma = 0.
"""
import numpy as np
import pytest

from gensec import tolerances as T
from gensec.io_yaml import load_yaml
from gensec.materials.steel import PrestressingSteel, Steel
from gensec.materials.tabulated import TabulatedMaterial
from gensec.solver.integrator import FiberSolver

STEEL = Steel(fyk=450.0, gamma_s=1.15, Es=200000.0, k_hardening=1.08,
              eps_su=0.01, works_in_compression=True, eps_uk=0.01)
STRAND = PrestressingSteel(f_p01d=1391.3, Ep=195000.0, eps_ud=0.0315,
                           sigma_ud=1488.0, works_in_compression=False)
TAB = TabulatedMaterial([-0.01, 0.0, 0.01], [-300.0, 0.0, 300.0])


def _conc():
    return load_yaml("examples/example_input.yaml")["materials"]["concrete_1"]


def test_the_band_lives_in_one_place():
    assert FiberSolver.ADMISSIBILITY_REL == T.LIMIT_REL
    assert T.limit_upper(0.01) == 0.01 + T.LIMIT_REL * 0.01 + T.LIMIT_ABS
    assert T.limit_lower(-0.0035) == -0.0035 - T.LIMIT_REL * 0.0035 \
        - T.LIMIT_ABS


@pytest.mark.parametrize("mat, lim", [
    (STEEL, STEEL.eps_su), (STRAND, STRAND.eps_ud), (TAB, 0.01)])
def test_upper_limit_is_closed_in_the_law(mat, lim):
    at = lim * (1.0 + 1e-12)                 # rounding of a pivot plane
    beyond = T.limit_upper(lim) * (1.0 + 1e-9)
    ref = mat.stress(lim)
    assert ref > 0.0
    assert mat.stress(at) == pytest.approx(ref, rel=1e-9)
    assert mat.stress(beyond) == 0.0
    arr = mat.stress_array(np.array([lim, at, beyond]))
    assert arr[0] == pytest.approx(ref, rel=1e-12)
    assert arr[1] == pytest.approx(ref, rel=1e-9)
    assert arr[2] == 0.0


def test_lower_limit_is_closed_in_the_concrete_law():
    c = _conc()
    lim = c.eps_cu2
    assert c.stress(lim * (1.0 + 1e-12)) == pytest.approx(-c.fcd)
    assert c.stress(T.limit_lower(lim) * (1.0 + 1e-9)) == 0.0
    arr = c.stress_array(np.array([lim * (1.0 + 1e-12),
                                   T.limit_lower(lim) * (1.0 + 1e-9)]))
    assert arr[0] == pytest.approx(-c.fcd) and arr[1] == 0.0


def test_admissibility_and_law_agree_at_a_bar():
    # A plane that puts a bar just past eps_su (within the band) is
    # admissible AND the bar carries stress; one past the band is
    # neither.
    sec = load_yaml("examples/example_input.yaml")["section"]
    sv = FiberSolver(sec)
    m, _b, idx = sv._rebar_groups[0]
    y0 = float(sv._ly_rebar[idx][0])
    chi = 1e-6
    for scale, ok in ((1.0 + 1e-12, True), (1.0 + 2e-9, False)):
        target = float(m.eps_max) * scale
        e0 = target - chi * y0                       # strain at that bar
        es = e0 + chi * sv._ly_rebar[idx]
        top = es.max()
        e0 += target - top                            # most strained bar at target
        adm = bool(sv.admissible_batch(np.array([e0]), np.array([chi]),
                                       np.array([0.0]))[0])
        sig = m.stress(target)
        if ok:
            assert adm and sig > 0.0
        else:
            assert not adm and sig == 0.0
