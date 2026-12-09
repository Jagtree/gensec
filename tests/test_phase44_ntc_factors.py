# ---------------------------------------------------------------------------
# GenSec — Copyright (c) 2026 Andrea Albero
# This file is part of GenSec.  AGPL-3.0-or-later.
# ---------------------------------------------------------------------------
"""Phase 44, L-4 (REVIEW_02 R-4) and L-5 (R-42): NTC 2018 states its own
factors, read in norms/NTC18 (PDF p. 188 and p. 52).

NTC 2018 §4.1.2.1.1.1 [4.1.3]: f_cd = alpha_cc f_ck / gamma_c,
alpha_cc = 0,85, gamma_c = 1,5.  C25/30 by hand: 0.85 x 25 / 1.5 =
14.1667 MPa.  §2.6.1: gamma_P = 1,0.
The factors reach the law through a generic code slot (law_factors): a
fictitious code proves the mechanism reads the slot, not a name (D8).
"""
import pytest

from gensec.io_yaml import _build_material
from gensec.materials import codes
from gensec.materials.base import NormativeChoiceNotDeclared
from gensec.solver.timeline_run import _document_gamma_P_provider

CLASS = {"type": "concrete_ec2_gen1", "class": "C25/30", "ls": "F",
         "loadtype": "slow", "TypeConc": "N", "time": 28, "fck_age": 28,
         "enable_tension": False}


def _mat(code, **over):
    spec = dict(CLASS)
    if code == "ntc18":           # Phase 45 N-2: under ntc18 the member is declared (not thin)
        spec["thin_cast_in_place"] = False
    spec.update(over)
    spec = {k: v for k, v in spec.items() if v is not None}
    return _build_material("c", spec, code)


def test_ntc18_class_concrete_uses_ntc_factors():
    m = _mat("ntc18")
    assert m.fcd == pytest.approx(0.85 * 25.0 / 1.5, rel=1e-12)
    src = m.factor_sources["alpha_cc"][1]
    assert "NTC 2018" in src and "4.1.2.1.1.1" in src
    assert m.factor_sources["gamma_c"][0] == 1.5


def test_ntc18_refuses_an_en_annex():
    with pytest.raises(ValueError, match="'NA'"):
        _mat("ntc18", NA="EC2")


def test_ntc18_states_no_other_limit_state_here():
    with pytest.raises(ValueError, match="gamma_c"):
        _mat("ntc18", ls="A")


def test_ntc18_strength_after_28_days_is_not_covered():
    with pytest.raises(ValueError, match="k_t"):
        _mat("ntc18", fck_age=56, time=90)


def test_ec2_route_is_unchanged():
    m = _mat("ec2", NA="EC2")
    assert m.fcd == pytest.approx(1.0 * 25.0 / 1.5, rel=1e-12)
    with pytest.raises(ValueError, match="NA"):
        _mat("ec2")


def test_ntc18_gamma_P_is_one():
    p = _document_gamma_P_provider({"code": "ntc18"})
    assert (p("favourable"), p("unfavourable")) == (1.0, 1.0)


def test_a_fictitious_code_serves_its_own_factors(monkeypatch):
    class Fake(codes.NormativeCode):
        key = "fake_p44_law"
        title = "fictitious code with its own factors"
        laws = codes.NormativeCode.laws | {"concrete_ec2_gen1"}

        def law_factors(self, law_type, ls):
            if law_type != "concrete_ec2_gen1":
                return None
            return {"alpha_cc": (0.7, "fictitious"),
                    "alpha_ct": (1.0, "fictitious"),
                    "k_t": (None, "fictitious"),
                    "gamma_c": {"F": (1.4, "fictitious")}}

        def reference_modulus(self, material):
            raise NormativeChoiceNotDeclared("none")

    monkeypatch.setitem(codes._REGISTRY, "fake_p44_law", Fake())
    m = _mat("fake_p44_law")
    assert m.fcd == pytest.approx(0.7 * 25.0 / 1.4, rel=1e-12)
