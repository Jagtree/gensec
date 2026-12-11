# ---------------------------------------------------------------------------
# GenSec — Copyright (c) 2026 Andrea Albero
# This file is part of GenSec.  AGPL-3.0-or-later.
# ---------------------------------------------------------------------------
"""Phase 45 G-1 (REVIEW_02 R-5): biaxiality is decided by the geometry of
the section's elements, not by n_fibers_x / n_fibers_y.

Reference (statics, review test_R05 docstring): rectangle 400 x 600,
8 phi 20, f_cd = 0.85 x 30 / 1.5 = 17 MPa, f_yd = 450 / 1.15.  Upper bound
of |My| at ANY axial force: concrete couple <= f_cd B H (B/4) = 408 kNm,
steel couple <= 6 x 314.16 x 391.3 x 150 = 110.6 kNm -> 519 kNm.
A demand My = 2000 kNm is outside the domain by a factor > 3.8.
"""
import glob
import re

import numpy as np
import pytest
import yaml

from gensec.geometry.geometry import GenericSection
from gensec.io_yaml import load_yaml
from gensec.solver import FiberSolver, NMDiagram, VerificationEngine

B, H = 400.0, 600.0
A1 = np.pi / 4 * 20 ** 2
XY = [(50, 50), (200, 50), (350, 50), (50, 300), (350, 300),
      (50, 550), (200, 550), (350, 550)]


def _doc(method):
    return {
        "code": "ec2",
        "output": {"domain_resolution": {"n_points": 50, "n_angles": 36, "n_angles_mx_my": 144}},
        "materials": {
            "c": {"type": "concrete_ec2_gen1", "class": "C30/37", "ls": "F",
                  "loadtype": "slow", "TypeConc": "R", "NA": "EC2",
                  "time": 28, "fck_age": 28, "enable_tension": False},
            "s": {"type": "steel", "fyk": 450.0, "gamma_s": 1.15,
                  "Es": 200000.0, "k_hardening": 1.0, "eps_su": 0.01,
                  "eps_uk": 0.01, "works_in_compression": True}},
        "section": {
            "shape": "custom",
            "params": {"exterior": [[0, 0], [B, 0], [B, H], [0, H]]},
            "bulk_material": "c", "mesh_size": 25.0, "mesh_method": method,
            "rebars": [{"x": float(x), "y": float(y), "As": float(A1),
                        "material": "s", "embedded": True}
                       for x, y in XY]},
        "demands": [{"name": "D", "N_kN": -1000.0, "Mx_kNm": 0.0,
                     "My_kNm": 0.0}],
    }


def _section(tmp_path, method):
    p = tmp_path / f"{method}.yaml"
    p.write_text(yaml.safe_dump(_doc(method)), encoding="utf-8")
    return load_yaml(str(p))["section"]


def test_statics_bound():
    fcd, fyd = 0.85 * 30 / 1.5, 450 / 1.15
    assert (fcd * B * H * B / 4 + 6 * A1 * fyd * 150) / 1e6 < 520.0


@pytest.mark.parametrize("method", ["triangle", "grid"])
def test_a_meshed_rectangle_is_biaxial_whatever_the_mesher(tmp_path,
                                                           method):
    sec = _section(tmp_path, method)
    assert sec.is_biaxial
    if method == "triangle":
        assert sec.n_fibers_x == -1          # the counter that misled


def test_triangle_my_beyond_the_statics_bound_is_not_verified(tmp_path):
    sec = _section(tmp_path, "triangle")
    nm = NMDiagram(FiberSolver(sec))
    dom = nm.generate_biaxial(n_angles=36, n_points_per_angle=40)
    eng = VerificationEngine(dom, nm, {}, n_points=40)
    assert eng.domain.ndim == 3
    r = eng.check_demand({"name": "D", "N": -1000e3, "Mx": 0.0,
                          "My": 2000e6})
    assert r["verified"] is False and r["inside"] is False


def test_a_true_column_of_points_stays_uniaxial_and_refuses_my(tmp_path):
    grid = _section(tmp_path, "grid")
    col = GenericSection(
        polygon=grid.polygon, bulk_material=grid.bulk_material,
        rebars=[r.__class__(**{**r.__dict__, "x": B / 2})
                for r in grid.rebars],
        mesh_size=H / 60, mesh_method="grid", n_grid_x=1, n_grid_y=60)
    assert not col.is_biaxial
    nm = NMDiagram(FiberSolver(col))
    eng = VerificationEngine(nm.generate(80), nm, {}, n_points=80)
    with pytest.raises(ValueError, match="My = 40 kNm.*no lever"):
        eng.check_demand({"name": "D", "N": -800e3, "Mx": 0.0,
                          "My": 40e6})


def test_no_biaxiality_decision_reads_the_mesh_counters():
    pat = re.compile(r"n_fibers_[xy]\)?\s*>\s*1")
    # geometry/ builds the mesh from the counters; nobody else reads them
    hits = [p for p in glob.glob("src/gensec/**/*.py", recursive=True)
            if "geometry" not in p.replace("\\", "/").split("/")
            and pat.search(open(p, encoding="utf-8").read())]
    assert hits == []
