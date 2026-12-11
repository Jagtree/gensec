# ---------------------------------------------------------------------------
# GenSec — Copyright (c) 2026 Andrea Albero
# This file is part of GenSec.  AGPL-3.0-or-later.
# ---------------------------------------------------------------------------
"""Phase 45 G-3 (REVIEW_02 R-37): ``slice_mx_my_at_N`` is the exact section
of the 3-D hull at N, not the hull of the cloud points within a band of
N (5 % of the N range): on a column near its compression limit the band
takes in points of lower |N|, whose moments are larger, and the slice
overstated the contour by 22 % at N = -2400 kN (review s12 / test_R37).

Reference: the Mx-My contour of the admissible states at that same N
(:meth:`NMDiagram.generate_mx_my`, G-4), and the hull's own facets.
"""
import warnings

import numpy as np
import pytest
import yaml

from gensec.io_yaml import load_yaml
from gensec.solver import FiberSolver, NMDiagram
from gensec.solver.check import MxMyContour

A1 = np.pi / 4 * 20 ** 2
XY = [(50, 50), (200, 50), (350, 50), (50, 300), (350, 300),
      (50, 550), (200, 550), (350, 550)]


@pytest.fixture(scope="module")
def column(tmp_path_factory):
    doc = {
        "code": "ec2",
        "output": {"domain_resolution": {"n_points": 50, "n_angles": 36, "n_angles_mx_my": 144}},
        "materials": {
            "c": {"type": "concrete", "fck": 25.0, "gamma_c": 1.5,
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
    p = tmp_path_factory.mktemp("g3") / "c.yaml"
    p.write_text(yaml.safe_dump(doc), encoding="utf-8")
    nm = NMDiagram(FiberSolver(load_yaml(str(p))["section"]))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        nm3 = nm.generate_biaxial(n_angles=36, n_points_per_angle=80)
    return nm, nm3


def _radius(c, theta):
    e = c.eta_2D(np.cos(theta) * 1e6, np.sin(theta) * 1e6)
    return 1e6 / e


@pytest.mark.parametrize("N_kN", [-2400.0, -1000.0, 0.0])
def test_the_slice_is_the_contour_at_its_own_n(column, N_kN):
    nm, nm3 = column
    sl = NMDiagram.slice_mx_my_at_N(nm3, N_kN, n_angles=72)
    assert sl is not None
    ref = MxMyContour(nm.generate_mx_my(N_kN * 1e3, n_angles=72))
    got = MxMyContour(sl)
    r = [_radius(got, t) / _radius(ref, t)
         for t in np.linspace(0, 2 * np.pi, 12, endpoint=False)]
    assert max(r) <= 1.02, r
    assert min(r) >= 0.98, r


def test_the_slice_lies_on_the_hull_at_exactly_n(column):
    from scipy.spatial import ConvexHull
    _nm, nm3 = column
    N_kN = -2400.0
    sl = NMDiagram.slice_mx_my_at_N(nm3, N_kN, n_angles=72)
    P = np.column_stack([nm3["Mx_kNm"], nm3["My_kNm"], nm3["N_kN"]])
    h = ConvexHull(P)
    Q = np.column_stack([sl["hull_Mx"] / 1e6, sl["hull_My"] / 1e6,
                         np.full(len(sl["hull_Mx"]), N_kN)])
    d = (h.equations[:, :3] @ Q.T + h.equations[:, 3:4]).max(axis=0)
    assert np.abs(d).max() <= 1e-6 * np.abs(P).max()
