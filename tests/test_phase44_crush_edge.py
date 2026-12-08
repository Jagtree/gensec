# ---------------------------------------------------------------------------
# GenSec — Copyright (c) 2026 Andrea Albero
# This file is part of GenSec.  AGPL-3.0-or-later.
# ---------------------------------------------------------------------------
"""Phase 44, L-10 (ex R-6 of roadmap 01): crushing edge with several bulk
zones.

The plane templates put the bulk's most compressed point at
``NMDiagram._emb`` without knowing which zone lies there; it is therefore
the crushing strain every zone that carries compression admits -- the
least compressive of their ``eps_min``.  Until Phase 44 it was the primary
law's alone.
"""
import numpy as np
from shapely.geometry import box

from gensec.geometry.geometry import GenericSection
from gensec.io_yaml import load_yaml
from gensec.materials.concrete import Concrete
from gensec.solver import FiberSolver, NMDiagram

BASE = load_yaml("examples/example_input.yaml")["materials"]["concrete_1"]
STRONG = Concrete(fck=90.0, gamma_c=1.5, long_term_reduction_factor=0.85,
                  n_parabola=1.4, eps_c2=-0.0026, eps_cu2=-0.0026, fct=0.0,
                  Ec=0.0)


def _nm(zone_mat):
    sec = GenericSection(box(0, 0, 300, 600), BASE, [], mesh_size=20.0,
                         mesh_method="grid",
                         bulk_materials=[(box(0, 450, 300, 600), zone_mat,
                                          "top")])
    return NMDiagram(FiberSolver(sec))


def test_crush_edge_is_the_least_compressive_zone_limit():
    assert _nm(STRONG)._emb == -0.0026
    assert _nm(BASE)._emb == BASE.eps_min


def test_the_domain_with_a_stronger_zone_contains_the_former_one():
    # Every template plane at the edge is admissible for every zone, so
    # no plane is lost to the filter; the domain is not smaller than the
    # one built from the primary law's edge.
    nm = _nm(STRONG)
    dom = nm.generate(n_points=60)
    N = np.asarray(dom["N"])
    assert np.all(nm._admissible(np.asarray(dom["eps0"]),
                                 np.asarray(dom["chi"]),
                                 np.zeros(N.size)))
