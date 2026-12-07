# ---------------------------------------------------------------------------
# GenSec — Copyright (c) 2026 Andrea Albero
# This file is part of GenSec.  AGPL-3.0-or-later.
# ---------------------------------------------------------------------------
"""Phase 43, I-11 / I-6 / I-4 (R-59, R-47, R-31) and W-3.

The shape of a document is checked once, before any block is read: a
document that is not a mapping, a block of the wrong kind, a number that
is not finite, an envelope without members, all refused by path with a
``ValueError`` -- never an ``AttributeError``, a ``TypeError`` or a NaN
carried into the solve.
"""
import numpy as np
import pytest

from gensec.io_yaml import load_yaml

BASE = open("examples/example_input.yaml", encoding="utf-8").read()


def _load(tmp_path, text):
    p = tmp_path / "doc.yaml"
    p.write_text(text, encoding="utf-8")
    return load_yaml(str(p))


def _refusal(tmp_path, text):
    with pytest.raises(ValueError) as ei:
        _load(tmp_path, text)
    return str(ei.value)


def test_base_document_loads(tmp_path):
    assert _load(tmp_path, BASE)["section"] is not None


def test_document_that_is_not_a_mapping(tmp_path):
    msg = _refusal(tmp_path, "- 1\n- 2\n")
    assert "must be a mapping of blocks" in msg and "list" in msg


@pytest.mark.parametrize("block, value, kind", [
    ("losses_models", "5", "mapping"),
    ("losses_models", "[]", "mapping"),
    ("envelopes", "{a: 1}", "list"),
    ("output", "[1]", "mapping"),
])
def test_block_of_the_wrong_kind(tmp_path, block, value, kind):
    msg = _refusal(tmp_path, BASE + f"\n{block}: {value}\n")
    assert f"'{block}' must be a {kind}" in msg


def test_material_entry_that_is_not_a_mapping(tmp_path):
    text = BASE.replace("materials:\n", "materials:\n  bogus: 5\n", 1)
    assert "'materials.bogus' must be a mapping" in _refusal(tmp_path, text)


@pytest.mark.parametrize("spelling", [".nan", ".inf", "-.inf", "nan",
                                      "-inf", "Infinity"])
def test_non_finite_number_anywhere(tmp_path, spelling):
    text = BASE + ("\nenvelopes:\n  - name: E\n    members:\n"
                   f"      - {{N_kN: {spelling}, Mx_kNm: 0, My_kNm: 0}}\n")
    msg = _refusal(tmp_path, text)
    assert "envelopes[0].members[0].N_kN" in msg
    assert "not a finite number" in msg


def test_envelope_members_must_be_a_list(tmp_path):
    # An empty list loads (reported not verified, Phase 42 S-1, R-47's
    # criterion); a non-list is refused.
    text = BASE + "\nenvelopes:\n  - name: E\n    members: 5\n"
    assert "'members' must be a list" in _refusal(tmp_path, text)
    empty = BASE + "\nenvelopes:\n  - name: E\n    members: []\n"
    assert _load(tmp_path, empty)["envelopes"][0]["members"] == []


def test_envelope_member_that_is_not_a_mapping(tmp_path):
    text = BASE + "\nenvelopes:\n  - name: E\n    members:\n      - 5\n"
    assert "member [0]: must be a mapping" in _refusal(tmp_path, text)


@pytest.mark.parametrize("bom", [False, True])
def test_utf8_document_with_non_ascii_text_loads(tmp_path, bom):
    # W-4 (I-15): the platform encoding (cp1252 on Windows) cannot decode
    # the byte 0x9d of a right double quote, nor 0x81 of 'Á'; names with
    # è / η came back as mojibake.  A BOM (Notepad) is accepted.
    text = ("# Sezione — Á, “quoted”\n"
            + BASE.replace("demands:\n", "demands:\n"
                           "  - {name: è_η, N_kN: 0.0, "
                           "Mx_kNm: 0.0, My_kNm: 0.0}\n", 1))
    p = tmp_path / "doc.yaml"
    p.write_bytes((b"\xef\xbb\xbf" if bom else b"") + text.encode("utf-8"))
    data = load_yaml(str(p))
    assert "è_η" in [d["name"] for d in data["demands"]]


def test_degenerate_domain_is_a_message_not_a_qhull_traceback():
    from gensec.solver.check import DomainChecker
    N = np.linspace(-1e6, 1e5, 20)
    with pytest.raises(ValueError, match="degenerate"):
        DomainChecker({"N": N, "M": np.zeros_like(N)})


def test_inspect_without_modulus_warns_instead_of_failing():
    import gensec.api as A
    r = A.inspect(yaml_text=BASE)
    assert r.section is not None
    if r.properties is None:
        assert any("ideal properties not computed" in w
                   for w in r.meta.warnings)
