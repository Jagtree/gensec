# ---------------------------------------------------------------------------
# GenSec — Copyright (c) 2026 Andrea Albero
# This file is part of GenSec.  AGPL-3.0-or-later.
# ---------------------------------------------------------------------------
"""Phase 45 G-5 (REVIEW_02 R-24, R-26) and G-6 (R-29).

G-5: the curvature sweeps reach the ultimate state.  The envelope
quotient ``(eps_max_global - eps_min_bulk) / span`` is not an upper bound
of the ultimate curvature: a no-tension concrete has no tensile limit,
and the cover below the last rebar is not held to the steel limit.

G-6: the ultimate (and yield) point of the moment-curvature scan is the
state AT the limit, not the first sample past it.

References, by statics (parabola-rectangle block 0.8095 f_cd b x at
0.416 x from the compressed face, f_cd = 0.85 x 30 / 1.5 = 17 MPa):

* plain 300 x 800, N = -500 kN: x = 500e3 / (0.8095 x 17 x 300) =
  121.1 mm, M = 500e3 x (400 - 0.416 x 121.1) = 174.8 kNm;
* 300 x 500, 4 phi 20 at d = 450, f_yd = 450 / 1.15, eps_su = 10 permil,
  N = 0: T = 491.7 kN, x = 119.1 mm, chi_u = 3.5e-3 / 119.1 = 2.939e-5
  1/mm, M_u = 491.7e3 x (450 - 0.416 x 119.1) = 196.9 kNm.  The limit is
  read at the top fibre's centroid, 1 mm below the face (250 fibres over
  500 mm): chi_u = 3.5e-3 / 118.1 = 2.964e-5.
* the same section at N = -300 kN: M_u = 233.1 kNm, and the first
  yield at N = 0: chi_y = 7.355e-6 1/mm (the reviewer's strip
  integration, tests/review/probes/s03_moment_curvature.py).
"""
import warnings

import numpy as np
import pytest
import yaml

from gensec.io_yaml import load_yaml
from gensec.solver import FiberSolver, NMDiagram

CONC = {"type": "concrete", "fck": 30.0, "gamma_c": 1.5,
        "long_term_reduction_factor": 0.85, "n_parabola": 2.0,
        "eps_c2": -0.002, "eps_cu2": -0.0035, "fctm": 0.0, "Ec": 0.0}


def _nm(tmp_path, section, materials):
    p = tmp_path / "s.yaml"
    p.write_text(yaml.safe_dump({"code": "ec2", "output": {"domain_resolution": {"n_points": 50, "n_angles": 36, "n_angles_mx_my": 144}},
                                 "materials": materials,
                                 "section": section}), encoding="utf-8")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return NMDiagram(FiberSolver(load_yaml(str(p))["section"]))


@pytest.fixture(scope="module")
def plain(tmp_path_factory):
    return _nm(tmp_path_factory.mktemp("g5p"),
               {"B": 300.0, "H": 800.0, "bulk_material": "c",
                "n_fibers_y": 160, "n_fibers_x": 4},
               {"c": CONC})


@pytest.fixture(scope="module")
def rc(tmp_path_factory):
    steel = {"type": "steel", "fyk": 450.0, "gamma_s": 1.15,
             "Es": 200000.0, "k_hardening": 1.0, "eps_su": 0.01,
             "eps_uk": 0.01, "works_in_compression": True}
    bars = [{"x": float(x), "y": 50.0, "diameter": 20.0,
             "material": "s", "embedded": True} for x in (50, 117, 183, 250)]
    return _nm(tmp_path_factory.mktemp("g5r"),
               {"B": 300.0, "H": 500.0, "bulk_material": "c",
                "n_fibers_y": 250, "n_fibers_x": 1, "rebars": bars},
               {"c": CONC, "s": steel})


def test_reach_grows_past_the_envelope_quotient(plain):
    chi0 = plain._chi_max_for_direction(1.0, 0.0, plain._all_lx,
                                        plain._all_ly)[0]
    reach = float(plain._reach(-500e3, 1.0, 0.0, chi0)[0])
    chi_u = 0.0035 / 121.1
    assert chi0 < chi_u <= reach
    # never below the quotient
    assert float(plain._reach(-1e12, 1.0, 0.0, chi0)[0]) == chi0


def test_attained_moment_of_plain_concrete(plain):
    a = plain.attained_moment(-500e3, direction='x', side=1)
    assert a == pytest.approx(174.8e6, rel=0.01)


def test_ultimate_at_n0_is_reached_and_at_the_limit(rc):
    mc = rc.generate_moment_curvature(0.0)
    assert abs(mc["ultimate_chi_neg"]) == pytest.approx(2.964e-5, rel=0.005)
    assert abs(mc["ultimate_M_neg"]) == pytest.approx(196.9e6, rel=0.005)
    assert abs(mc["yield_chi_neg"]) == pytest.approx(7.355e-6, rel=0.005)
    assert mc["ductility_neg"] == pytest.approx(4.0, rel=0.015)


def test_ultimate_moment_at_n_minus_300_is_not_past_the_limit(rc):
    mc = rc.generate_moment_curvature(-300e3)
    assert abs(mc["ultimate_M_neg"]) == pytest.approx(233.1e6, rel=0.005)


def test_limit_ratio_matches_the_band_check(rc):
    from gensec.solver.capacity import (_limit_ratio_by_group,
                                        _ultimate_by_group)
    sv = rc.solver
    e0 = np.array([-0.001, 0.0, 0.002])
    cx = np.array([-1e-5, -3e-5, 2e-5])
    cy = np.zeros(3)
    eb, er, et = rc._scan_strains(e0, cx, cy)
    r = _limit_ratio_by_group(sv, eb, er, et)
    assert ((r >= 0.99) == _ultimate_by_group(sv, eb, er, et)).all()
