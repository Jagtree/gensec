# ---------------------------------------------------------------------------
# GenSec — Copyright (c) 2026 Andrea Albero
# This file is part of GenSec.  AGPL-3.0-or-later.
# ---------------------------------------------------------------------------
"""Phase 45 G-7 (REVIEW_02 R-52): outside the domain in N, not computable.

RC 300x500, 4+2 phi 20, EC2 design laws: N_min = -3337.6 kN.  At
-4000 kN no state of the section exists: eta_demand used to return
eta = 0 for a pure axial demand (its moment short-circuit came before the
contour), and the polar curvature read limits on rows that did not
carry N.
"""
import warnings

import numpy as np
import pytest

Y = """
code: ec2
output:
  domain_resolution:
    n_points: 50
    n_angles: 36
    n_angles_mx_my: 144
materials:
  conc: {type: concrete, fck: 30.0, gamma_c: 1.5, long_term_reduction_factor: 0.85, n_parabola: 2.0, eps_c2: -0.002, eps_cu2: -0.0035, fctm: 0.0, Ec: 0.0}
  steel: {type: steel, fyk: 500.0, gamma_s: 1.15, Es: 200000.0, k_hardening: 1.0, eps_su: 0.01, eps_uk: 0.01, works_in_compression: true}
section:
  B: 300
  H: 500
  bulk_material: conc
  n_fibers_y: 50
  n_fibers_x: 30
  rebars:
    - {name: A1, x: 50,  y: 50, diameter: 20, material: steel, embedded: true}
    - {name: A2, x: 117, y: 50, diameter: 20, material: steel, embedded: true}
    - {name: A3, x: 183, y: 50, diameter: 20, material: steel, embedded: true}
    - {name: A4, x: 250, y: 50, diameter: 20, material: steel, embedded: true}
    - {name: B1, x: 50,  y: 450, diameter: 20, material: steel, embedded: true}
    - {name: B2, x: 250, y: 450, diameter: 20, material: steel, embedded: true}
demands:
  - {name: D1, N_kN: -800.0, Mx_kNm: -150.0, My_kNm: 0.0}
"""


@pytest.fixture(scope="module")
def nm(tmp_path_factory):
    from gensec.io_yaml import load_yaml
    from gensec.solver import FiberSolver, NMDiagram
    p = tmp_path_factory.mktemp("g7") / "s.yaml"
    p.write_text(Y, encoding="utf-8")
    return NMDiagram(FiberSolver(load_yaml(str(p))["section"]))


def test_a_pure_axial_overload_is_not_computable(nm):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = nm.eta_demand(-4000e3, 0.0, 0.0, n_angles=24)
    assert r["eta"] == float("inf")
    assert r["not_computable"] is True and r["reason"]


def test_a_pure_axial_demand_inside_is_still_zero(nm):
    r = nm.eta_demand(-800e3, 0.0, 0.0, n_angles=24)
    assert r["eta"] == 0.0 and "not_computable" not in r


def test_the_polar_curvature_beyond_the_domain_is_not_computable(nm):
    r = nm.generate_polar_curvature(-4000e3, n_angles=12, n_chi=20)
    assert r["not_computable"] is True and r["reason"]
    assert np.isnan(r["chi_u"]).all() and not r["limit_reached"].any()


def test_the_polar_curvature_inside_reaches_its_limits(nm):
    r = nm.generate_polar_curvature(-800e3, n_angles=12, n_chi=40)
    assert "not_computable" not in r
    assert np.isfinite(r["chi_u"]).all() and r["limit_reached"].all()


def test_the_polar_figure_says_it(nm):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from gensec.output.plots import plot_polar_ductility_refactored
    fig = plot_polar_ductility_refactored(nm, -4000e3, n_angles=12,
                                          n_chi=20)
    assert "not computable" in fig.axes[0].get_title()
    plt.close(fig)
