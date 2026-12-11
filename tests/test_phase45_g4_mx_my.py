# ---------------------------------------------------------------------------
# GenSec — Copyright (c) 2026 Andrea Albero
# This file is part of GenSec.  AGPL-3.0-or-later.
# ---------------------------------------------------------------------------
"""Phase 45 G-4 (REVIEW_02 R-6): the Mx-My contour at fixed N samples the
curvature from zero, and an empty contour is "not computable" with its
reason, not a silent ``None``.

Reference (review test_R06 docstring): column 400 x 600, 8 phi 20,
f_cd = 0.85 x 30 / 1.5 = 17 MPa, f_yd = 450 / 1.15, eps_su = 0.0675.
Mx capacity at N = -1500 kN: 463.5 kNm (the reviewer's independent
biaxial fibre reference, ref_rc.RectRCBiax).  Mx = 100 kNm ->
eta_2D = 100 / 463.5 = 0.2157.
"""
import warnings

import numpy as np
import pytest
import yaml

from gensec.io_yaml import load_yaml
from gensec.solver import FiberSolver, NMDiagram, VerificationEngine

A1 = np.pi / 4 * 20 ** 2
XY = [(50, 50), (200, 50), (350, 50), (50, 300), (350, 300),
      (50, 550), (200, 550), (350, 550)]
M_REF = 463.5e6


@pytest.fixture(scope="module")
def engine(tmp_path_factory):
    doc = {
        "code": "ec2",
        "output": {"domain_resolution": {"n_points": 50, "n_angles": 36, "n_angles_mx_my": 144}},
        "materials": {
            "c": {"type": "concrete", "fck": 30.0, "gamma_c": 1.5,
                  "long_term_reduction_factor": 0.85, "n_parabola": 2.0,
                  "eps_c2": -0.002, "eps_cu2": -0.0035, "fctm": 0.0,
                  "Ec": 0.0},
            "s": {"type": "steel", "fyk": 450.0, "gamma_s": 1.15,
                  "Es": 200000.0, "k_hardening": 1.0, "eps_su": 0.0675,
                  "eps_uk": 0.075, "works_in_compression": True}},
        "section": {
            "B": 400.0, "H": 600.0, "bulk_material": "c",
            "n_fibers_y": 30, "n_fibers_x": 20,
            "rebars": [{"x": float(x), "y": float(y), "As": float(A1),
                        "material": "s", "embedded": True}
                       for x, y in XY]},
        "demands": [{"name": "D", "N_kN": -1500.0, "Mx_kNm": 100.0,
                     "My_kNm": 0.0}],
    }
    p = tmp_path_factory.mktemp("g4") / "c.yaml"
    p.write_text(yaml.safe_dump(doc), encoding="utf-8")
    sec = load_yaml(str(p))["section"]
    nm = NMDiagram(FiberSolver(sec))
    dom = nm.generate_biaxial(n_angles=36, n_points_per_angle=50)
    return VerificationEngine(dom, nm, {"eta_2D": True}, n_points=50), nm


def test_contour_exists_under_ordinary_compression(engine):
    _eng, nm = engine
    with warnings.catch_warnings():
        warnings.simplefilter("error")      # no "only 0 converged points"
        r = nm.generate_mx_my(-1500e3, n_angles=72, n_chi=14)
    mx = np.abs(np.asarray(r["Mx"]))
    assert np.isfinite(mx).all()
    # sampled, so from below; within 1 % of the reference
    assert 0.99 * M_REF <= mx.max() <= 1.002 * M_REF


def test_eta_2d_at_n_minus_1500(engine):
    eng, _nm = engine
    r = eng.check_demand({"name": "D", "N": -1500e3, "Mx": 100e6,
                          "My": 0.0})
    assert r["eta_2D"] == pytest.approx(100e6 / M_REF, rel=0.01)
    assert "eta_2D_not_computable" not in r


def test_no_contour_is_not_computable_with_its_reason(engine):
    eng, _nm = engine
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = eng.check_demand({"name": "D", "N": -7000e3, "Mx": 1e6,
                              "My": 0.0})
    assert r["eta_2D"] is None
    assert "converged points" in r["eta_2D_not_computable"]
    assert r["verified"] is False
