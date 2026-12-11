# ---------------------------------------------------------------------------
# GenSec — Copyright (c) 2026 Andrea Albero
# This file is part of GenSec.  AGPL-3.0-or-later.
# ---------------------------------------------------------------------------
"""Phase 46 F-1: the tensile strength of the custom concrete law is named.

Exactly one of fctm, fctk_005, fctk_095, fctd (decision of 2026-12-10);
none, two or the former ``fct`` are refused.  The design law does not
depend on the name (the value is the peak of the branch); the
characteristic law is kept for fctm / fctk_* and is not defined for a
design value fctd > 0.  The refusal and the reading do not depend on the
code (fictitious code of Phase 44).
"""
import importlib.util
import os

import pytest

from gensec.io_yaml import (CharacteristicNotDefined, _build_material,
                            _characteristic_material, load_yaml)
from gensec.materials import codes

HERE = os.path.dirname(__file__)
BASE = {"type": "concrete", "fck": 30.0, "gamma_c": 1.5,
        "long_term_reduction_factor": 0.85, "n_parabola": 2.0,
        "eps_c2": -0.002, "eps_cu2": -0.0035, "Ec": 32837.0}
KEYS = ("fctm", "fctk_005", "fctk_095", "fctd")


@pytest.mark.parametrize("key", KEYS)
def test_each_key_is_the_peak_of_the_design_branch(key):
    m = _build_material("c", {**BASE, key: 2.9}, model_code="ec2")
    assert m.fct == 2.9 and m.Ec == 32837.0
    assert float(m.stress(2.9 / 32837.0)) == pytest.approx(2.9)


@pytest.mark.parametrize("spec,needle", [
    ({**BASE}, "is not declared"),
    ({**BASE, "fctm": 2.9, "fctd": 1.3}, "'fctm' = 2.9, 'fctd' = 1.3"),
    ({**BASE, "fct": 2.9}, "'fct' = 2.9 does not say"),
])
def test_refusals_name_the_four_keys(spec, needle):
    with pytest.raises(ValueError) as exc:
        _build_material("c", spec, model_code="ec2")
    msg = str(exc.value)
    assert needle in msg and "material 'c'" in msg
    assert all(repr(k) in msg for k in KEYS)


@pytest.mark.parametrize("key", ("fctm", "fctk_005", "fctk_095"))
def test_characteristic_keeps_a_characteristic_strength(key):
    m = _characteristic_material("c", {**BASE, key: 2.9}, model_code="ec2")
    assert m.fct == 2.9 and m.gamma_c == 1.0


def test_characteristic_is_not_defined_for_a_design_strength():
    with pytest.raises(CharacteristicNotDefined, match="'fctd' = 1.3"):
        _characteristic_material("c", {**BASE, "fctd": 1.3},
                                 model_code="ec2")
    m = _characteristic_material("c", {**BASE, "fctd": 0.0, "Ec": 0.0},
                                 model_code="ec2")
    assert m.fct == 0.0


def _fictitious(monkeypatch):
    spec = importlib.util.spec_from_file_location(
        "p44", os.path.join(HERE, "test_phase44_norm_interface.py"))
    p44 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(p44)
    monkeypatch.setitem(codes._REGISTRY, p44.Fictitious.key,
                        p44.Fictitious())
    return p44.DOC


def test_fictitious_code_reads_and_refuses_alike(monkeypatch, tmp_path):
    doc = _fictitious(monkeypatch)
    assert "fctm: 0.0" in doc
    p = tmp_path / "doc.yaml"
    p.write_text(doc, encoding="utf-8")
    assert load_yaml(str(p))["materials"]["c"].fct == 0.0
    for bad, needle in (("fct: 0.0", "'fct' = 0.0 does not say"),
                        ("fctm: 0.0, fctd: 0.0", "'fctm' = 0.0, 'fctd'"),
                        ("", "is not declared")):
        p.write_text(doc.replace("fctm: 0.0, ", bad + (", " if bad else "")),
                     encoding="utf-8")
        with pytest.raises(ValueError, match=needle):
            load_yaml(str(p))
