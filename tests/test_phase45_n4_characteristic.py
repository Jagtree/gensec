# ---------------------------------------------------------------------------
# GenSec — Copyright (c) 2026 Andrea Albero
# This file is part of GenSec.  AGPL-3.0-or-later.
# ---------------------------------------------------------------------------
"""Phase 45 N-4: the characteristic domain, always shown, informative only.

Same law shapes, characteristic strengths, every factor of the code 1, no
axial cut, steels up to eps_uk (decision of 2026-12-09).  It contains the
norm's domain; it is never read by a verdict; figure and CSV are written.
Tabulated laws declare gamma_m; a custom concrete whose tension branch is
declared by fctd > 0 has no characteristic law (decisions of 2026-12-10;
Phase 46 F-1).
"""
import contextlib
import importlib.util
import io
import json
import os
import warnings

import numpy as np
import pytest
from scipy.spatial import ConvexHull

from gensec.io_yaml import characteristic_section, load_yaml
from gensec.materials import codes
from gensec.solver import FiberSolver, NMDiagram

HERE = os.path.dirname(__file__)
EXAMPLES = os.path.join(HERE, "..", "examples")


def _load(path):
    with contextlib.redirect_stdout(io.StringIO()), \
            warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return load_yaml(path)


def _contains(outer, inner, rel=1e-6):
    P = np.column_stack([outer["N"], outer["M"]])
    eq = ConvexHull(P).equations
    tol = rel * float(np.abs(P).max())
    Q = np.column_stack([inner["N"], inner["M"]])
    return bool(np.all(Q @ eq[:, :2].T + eq[:, 2] <= tol))


def _both(data, **norm_kw):
    sec, why = characteristic_section(data)
    assert sec is not None, why
    norm = NMDiagram(FiberSolver(data["section"]), **norm_kw)
    char = NMDiagram(FiberSolver(sec), capacity_format=False)
    return norm.generate(n_points=80), char.generate(n_points=80)


def test_ec2_characteristic_contains_the_norm_domain():
    norm, char = _both(_load(os.path.join(EXAMPLES, "example_input.yaml")))
    assert _contains(char, norm)
    assert char["N"].min() < 1.3 * norm["N"].min()      # fcd -> fck


def test_ntc_characteristic_contains_the_norm_domain():
    norm, char = _both(_load(os.path.join(EXAMPLES,
                                          "section_trave_getto2.yaml")))
    assert _contains(char, norm)


def test_fictitious_code_characteristic_contains_the_cut_domain(
        monkeypatch, tmp_path):
    spec = importlib.util.spec_from_file_location(
        "p44", os.path.join(HERE, "test_phase44_norm_interface.py"))
    p44 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(p44)
    monkeypatch.setitem(codes._REGISTRY, p44.Fictitious.key,
                        p44.Fictitious())
    p = tmp_path / "doc.yaml"
    p.write_text(p44.DOC, encoding="utf-8")
    norm, char = _both(_load(str(p)), confinement="tied")
    assert norm["capacity_format"] and norm["N_cap"] is not None
    assert _contains(char, norm)
    assert char["N"].min() < norm["N_cap"]               # no axial cut


def test_steel_reaches_eps_uk_and_gamma_is_one():
    data = _load(os.path.join(EXAMPLES, "example_input.yaml"))
    for name, m in data["characteristic"]["materials"].items():
        d = data["materials"][name]
        if hasattr(d, "gamma_s"):
            assert m.gamma_s == 1.0 and m.eps_su == m.eps_uk


def test_tabulated_gamma_m_divides_the_design_law():
    from gensec.materials.tabulated import TabulatedMaterial
    t = TabulatedMaterial([0.0, 0.017], [0.0, 2800.0], gamma_m=1.4)
    assert t.stress(0.017) == pytest.approx(2000.0)
    with pytest.raises(ValueError, match="gamma_m"):
        TabulatedMaterial([0.0, 0.017], [0.0, 2800.0], gamma_m=0.0)


def test_custom_concrete_with_design_tension_has_no_characteristic_law():
    data = _load(os.path.join(EXAMPLES, "example_input.yaml"))
    assert data["characteristic"]["reason"] is None
    from gensec.io_yaml import CharacteristicNotDefined, \
        _characteristic_material
    with pytest.raises(CharacteristicNotDefined, match="fctd"):
        _characteristic_material(
            "c", {"type": "concrete", "fck": 30.0, "gamma_c": 1.5,
                  "long_term_reduction_factor": 0.85, "n_parabola": 2.0,
                  "eps_c2": -0.002, "eps_cu2": -0.0035, "fctd": 2.0,
                  "Ec": 30000.0}, model_code="ec2")


def test_cli_writes_figure_and_csv_and_the_verdicts_do_not_move(
        tmp_path, monkeypatch):
    from gensec import cli
    ex = os.path.join(EXAMPLES, "example_v2_1.yaml")

    def run(out):
        with contextlib.redirect_stdout(io.StringIO()):
            cli.main(["run", ex, "--output-dir", str(out)])
        with open(out / "demand_summary.json", encoding="utf-8") as f:
            return json.load(f)

    on = run(tmp_path / "on")
    assert (tmp_path / "on" / "n_mx_domain_characteristic.csv").exists()
    assert (tmp_path / "on" / "n_mx_diagram.png").exists()
    monkeypatch.setattr(cli, "characteristic_section",
                        lambda data: (None, "switched off by the test"))
    off = run(tmp_path / "off")
    assert not (tmp_path / "off" / "n_mx_domain_characteristic.csv").exists()
    assert on == off
