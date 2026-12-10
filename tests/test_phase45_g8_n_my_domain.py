# ---------------------------------------------------------------------------
# GenSec — Copyright (c) 2026 Andrea Albero
# This file is part of GenSec.  AGPL-3.0-or-later.
# ---------------------------------------------------------------------------
"""Phase 45 G-8: the N-My dict of generate(direction='y') is a 2-D domain.

It carries "M" and its alias "My" and no "Mx"; DomainChecker read the
"My" key as the mark of a 3-D domain and failed with KeyError 'Mx'.
"""
import importlib.util
import os

import pytest

_spec = importlib.util.spec_from_file_location(
    "g7", os.path.join(os.path.dirname(__file__),
                       "test_phase45_g7_not_computable.py"))
_g7 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_g7)


@pytest.fixture(scope="module")
def nm(tmp_path_factory):
    from gensec.io_yaml import load_yaml
    from gensec.solver import FiberSolver, NMDiagram
    p = tmp_path_factory.mktemp("g8") / "s.yaml"
    p.write_text(_g7.Y, encoding="utf-8")
    return NMDiagram(FiberSolver(load_yaml(str(p))["section"]))


def test_the_n_my_domain_is_two_dimensional_along_y(nm):
    from gensec.solver.check import DomainChecker, VerificationEngine
    r = nm.generate(n_points=100, direction="y")
    dom = DomainChecker(r)
    assert dom.ndim == 2 and dom.direction == "y"
    res = VerificationEngine(r, nm, {"eta_norm": True}).check_demand(
        {"name": "d", "N": -800e3, "Mx": 0.0, "My": 50e6})
    assert res["inside"] is True


def test_the_n_mx_domain_is_unchanged(nm):
    from gensec.solver.check import DomainChecker
    dom = DomainChecker(nm.generate(n_points=100, direction="x"))
    assert dom.ndim == 2 and dom.direction == "x"
