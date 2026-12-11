# ---------------------------------------------------------------------------
# GenSec — Copyright (c) 2026 Andrea Albero
# This file is part of GenSec.  AGPL-3.0-or-later.
# ---------------------------------------------------------------------------
"""Phase 44, L-6 (REVIEW_02 R-28): the strain range of the domain sweep
reads every material, material zones included.

Concrete 300 x 220 (f_cd = 17 MPa, no tension) with a steel plate
150 x 10 at the bottom as a material zone (f_y = 355 MPa, gamma = 1.0,
eps_su = 5 %).  By hand: N_Rd,t = 355 x 1500 = 532.5 kN.  Until Phase 44
the sweep stopped at the concrete's tensile limit and the domain ended
at N = 0.
"""
import io
import contextlib

import numpy as np
import pytest

from gensec.io_yaml import load_yaml
from gensec.solver import FiberSolver, NMDiagram

DOC = """
code: ec2
output:
  domain_resolution:
    n_points: 50
    n_angles: 36
    n_angles_mx_my: 144
materials:
  conc: {type: concrete, fck: 30.0, gamma_c: 1.5, long_term_reduction_factor: 0.85, n_parabola: 2.0, eps_c2: -0.002, eps_cu2: -0.0035, fctm: 0.0, Ec: 0.0}
  plate: {type: steel, fyk: 355.0, gamma_s: 1.0, Es: 210000.0, k_hardening: 1.0, eps_su: 0.05, eps_uk: 0.05, works_in_compression: true}
section:
  shape: rect
  params: {B: 300, H: 220}
  bulk_material: conc
  mesh_size: 5
  mesh_method: grid
  material_zones:
    - shape: custom
      name: plate
      material: plate
      params:
        exterior: [[75, 0], [225, 0], [225, 10], [75, 10]]
demands:
  - {name: D, N_kN: 0.0, Mx_kNm: 0.0, My_kNm: 0.0}
"""


def test_steel_zone_reaches_its_tensile_resistance(tmp_path):
    p = tmp_path / "doc.yaml"
    p.write_text(DOC, encoding="utf-8")
    with contextlib.redirect_stdout(io.StringIO()):
        sec = load_yaml(str(p))["section"]
    nm = NMDiagram(FiberSolver(sec))
    assert nm._exg == pytest.approx(0.05)                 # the plate's limit
    N = np.asarray(nm.generate(n_points=60)["N"])
    assert N.max() == pytest.approx(355.0 * 1500.0, rel=1e-6)
