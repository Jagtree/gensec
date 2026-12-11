# ---------------------------------------------------------------------------
# GenSec — Copyright (c) 2026 Andrea Albero
# This file is part of GenSec.  AGPL-3.0-or-later.
# ---------------------------------------------------------------------------
"""Phase 45 N-2 (user decision 2026-12-09): NTC 2018 reduces the design
strengths of a plane element cast in place, thinner than 50 mm, to
0,80 f_cd and 0,80 f_ctd (§4.1.2.1.1.1 [4.1.3], §4.1.2.1.1.2 [4.1.4],
read in norms/NTC18, PDF p. 121).

The member is declared on the concrete material, ``thin_cast_in_place``:
required without default under ntc18, refused by name under any other
code.  The mechanism is two generic slots of the norm module
(material_declarations, declared_factors), proved with a fictitious
code (D8).

C25/30 by hand: f_cd = 0.85 x 25 / 1.5 = 14.1667 MPa; thin: 0.80 x
14.1667 = 11.3333 MPa.  f_ctk,0.05 = 0.7 x 0.30 x 25^(2/3) = 1.7955 MPa
(EN 1992-1-1 Table 3.1 formulae): f_ctd = 1.0 x 1.7955 / 1.5 = 1.1970
MPa; thin: 0.9576 MPa.
"""
import pytest

from gensec.io_yaml import _build_material
from gensec.materials.codes import NormativeCode
from gensec.materials.base import ReferenceModulus

FCTK005 = 0.7 * 0.30 * 25.0 ** (2.0 / 3.0)

CLASS = {"type": "concrete_ec2_gen1", "class": "C25/30", "ls": "F",
         "loadtype": "slow", "TypeConc": "N", "time": 28, "fck_age": 28,
         "enable_tension": False}
CUSTOM = {"type": "concrete_ec2_gen1_custom", "fck": 25.0, "gamma_c": 1.5,
          "long_term_reduction_factor": 0.85, "n_parabola": 2.0,
          "eps_c2": -0.002, "eps_cu2": -0.0035, "fctm": 0.0, "Ec": 0.0}


def _mat(code, base=CLASS, **over):
    spec = dict(base)
    spec.update(over)
    return _build_material("c", spec, code)


def test_absent_under_ntc18_is_refused_naming_key_and_set():
    with pytest.raises(ValueError, match=r"'thin_cast_in_place' is not "
                       r"declared[\s\S]*Admissible: \[True, False\]"):
        _mat("ntc18")


def test_absent_on_the_custom_law_under_ntc18_is_refused():
    with pytest.raises(ValueError, match="'thin_cast_in_place' is not"):
        _mat("ntc18", base=CUSTOM)


@pytest.mark.parametrize("bad", ["false", 0, 1, None])
def test_only_a_boolean_is_admissible(bad):
    with pytest.raises(ValueError, match="not an admissible value"):
        _mat("ntc18", thin_cast_in_place=bad)


@pytest.mark.parametrize("code", ["ec2", "custom"])
def test_declared_under_another_code_is_refused_by_name(code):
    base = CLASS if code == "ec2" else CUSTOM
    extra = {"NA": "EC2"} if code == "ec2" else {}
    with pytest.raises(ValueError, match=r"'thin_cast_in_place' = False "
                       r"is a declaration of NTC 2018"):
        _mat(code, base=base, thin_cast_in_place=False, **extra)


def test_false_leaves_the_ntc_factors():
    m = _mat("ntc18", thin_cast_in_place=False)
    assert m.fcd == pytest.approx(0.85 * 25 / 1.5, rel=1e-12)
    assert m.ec2.fctd_005 == pytest.approx(FCTK005 / 1.5, rel=1e-12)
    assert "member_factor" not in m.factor_sources


def test_true_gives_080_fcd_and_080_fctd():
    m = _mat("ntc18", thin_cast_in_place=True)
    assert m.fcd == pytest.approx(0.80 * 14.1667, rel=1e-4)
    assert m.fcd == pytest.approx(0.80 * 0.85 * 25 / 1.5, rel=1e-12)
    assert m.ec2.fctd_005 == pytest.approx(0.80 * FCTK005 / 1.5, rel=1e-12)
    value, src = m.factor_sources["member_factor"]
    assert value == 0.80 and "PDF p. 121" in src and "4.1.2.1.1.1" in src


def test_true_on_the_custom_law_is_refused():
    with pytest.raises(ValueError, match="no route for it"):
        _mat("ntc18", base=CUSTOM, thin_cast_in_place=True)


def test_false_on_the_custom_law_loads_unchanged():
    m = _mat("ntc18", base=CUSTOM, thin_cast_in_place=False)
    assert m.fcd == pytest.approx(0.85 * 25 / 1.5, rel=1e-12)


class _Fictitious(NormativeCode):
    key = "fictitious-n2"
    title = "Fictitious code (Phase 45 N-2)"
    laws = NormativeCode.laws | {"concrete_ec2_gen1"}

    def law_factors(self, law_type, ls):
        return {"alpha_cc": (0.9, "fictitious"), "alpha_ct": (1.0, "fict."),
                "k_t": (None, "fict."), "gamma_c": {"F": (1.5, "fict.")}}

    def reference_modulus(self, material):
        return ReferenceModulus(value=31000.0, reference_age=28.0,
                                source="fictitious")

    def material_declarations(self, law_type):
        return {"thin_member": ("fictitious member", (True, False))}

    def declared_factors(self, law_type, declared):
        if declared["thin_member"]:
            return {"member_factor": (0.5, "fictitious")}
        return None


class _FictitiousPlain(_Fictitious):
    key = "fictitious-n2-plain"

    def material_declarations(self, law_type):
        return {}

    def declared_factors(self, law_type, declared):
        return None


def test_the_slots_not_a_name_drive_it():
    code = _Fictitious()
    with pytest.raises(ValueError, match="'thin_member' is not declared"):
        _mat(code)
    assert _mat(code, thin_member=True).fcd == pytest.approx(
        0.5 * 0.9 * 25 / 1.5, rel=1e-12)
    assert _mat(code, thin_member=False).fcd == pytest.approx(
        0.9 * 25 / 1.5, rel=1e-12)


def test_a_fictitious_code_without_the_key_is_unchanged():
    m = _mat(_FictitiousPlain())
    assert m.fcd == pytest.approx(0.9 * 25 / 1.5, rel=1e-12)
    with pytest.raises(ValueError, match="is a declaration of NTC 2018"):
        _mat(_FictitiousPlain(), thin_cast_in_place=False)
