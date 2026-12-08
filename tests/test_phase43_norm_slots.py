# ---------------------------------------------------------------------------
# GenSec — Copyright (c) 2026 Andrea Albero
# This file is part of GenSec.  AGPL-3.0-or-later.
# ---------------------------------------------------------------------------
"""Phase 43, I-12 (R-42, R-50): normative values come from a code slot.

The gamma_P keyword reads the declared code's ``gamma_P_values`` slot
(EN 1992-1-1: 1.0 / 1.3, unchanged); a code without one refuses the
keyword.  Fake codes prove the mechanism reads the slot, not a name (D8).
"""
import pytest

from gensec.materials.codes import NormativeCode
from gensec.solver.timeline_run import _document_gamma_P_provider


def test_document_provider_reads_the_declared_code():
    ec2 = _document_gamma_P_provider({"code": "ec2"})
    assert (ec2("favourable"), ec2("unfavourable")) == (1.0, 1.3)
    # Phase 44 L-5: NTC 2018 §2.6.1 (read, PDF p. 52): gamma_P = 1,0.
    ntc = _document_gamma_P_provider({"code": "ntc18"})
    assert (ntc("favourable"), ntc("unfavourable")) == (1.0, 1.0)
    assert _document_gamma_P_provider({"code": None}) is None


def test_the_slot_not_the_name_decides(monkeypatch):
    # A fictitious code with the slot filled serves the keyword; the
    # same code with it empty does not.  No branch on a code's name.
    from gensec.materials import codes

    class Fake(NormativeCode):
        key = "fake_p43"
        title = "fictitious"
        gamma_P_values = {"favourable": 0.9, "unfavourable": 1.2}

        def reference_modulus(self, material):
            raise NotImplementedError

    monkeypatch.setitem(codes._REGISTRY, "fake_p43", Fake())
    p = _document_gamma_P_provider({"code": "fake_p43"})
    assert p("unfavourable") == 1.2
    monkeypatch.setattr(Fake, "gamma_P_values", None)
    assert _document_gamma_P_provider({"code": "fake_p43"}) is None


def test_keyword_under_a_code_without_the_slot_is_refused_end_to_end(
        monkeypatch):
    # The shipped example (code: ec2, a gamma_P keyword) with its model
    # code switched after loading to a fictitious code whose slot is
    # empty (ntc18 until Phase 44; NTC's value is now read, L-5): the
    # materials keep their own stamps, only the keyword's provider
    # changes.
    from gensec.io_yaml import load_yaml
    from gensec.materials import codes
    from gensec.solver.timeline_run import run_timeline

    class Empty(NormativeCode):
        key = "fake_p44_empty"
        title = "fictitious, no gamma_P"

        def reference_modulus(self, material):
            raise NotImplementedError

    monkeypatch.setitem(codes._REGISTRY, "fake_p44_empty", Empty())
    data = load_yaml("examples/example_staged_injection.yaml")
    assert data["code"] == "ec2"
    assert any(c.get("gamma_P") in ("favourable", "unfavourable")
               for c in data["combinations"])
    data["code"] = "fake_p44_empty"
    with pytest.raises(ValueError, match="gamma_P"):
        run_timeline(data, n_points=10)


def test_reference_modulus_refuses_a_non_positive_strength():
    from gensec.materials.rheology import EC2ReferenceModulus

    class Legacy:
        fck = -5.0

        def reference_modulus(self):
            raise NotImplementedError

    with pytest.raises(ValueError, match="positive strength"):
        EC2ReferenceModulus().E_c(Legacy())
