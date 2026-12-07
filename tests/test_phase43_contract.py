# ---------------------------------------------------------------------------
# GenSec — Copyright (c) 2026 Andrea Albero
# This file is part of GenSec.  AGPL-3.0-or-later.
# ---------------------------------------------------------------------------
"""Phase 43, I-1 (R-8): rebars, tendons and demands state what they are.

Unknown keys are refused by name; a tendon declares ``eps_pe`` and
``bonded``; booleans are booleans; a declared area is positive; a demand
and an inline envelope member state all three components.
"""
import pytest

from gensec.io_yaml import load_yaml

SLAB = open("examples/example_strand_only_slab.yaml", encoding="utf-8").read()
RC = open("examples/example_input.yaml", encoding="utf-8").read()


def _refusal(tmp_path, text):
    p = tmp_path / "doc.yaml"
    p.write_text(text, encoding="utf-8")
    with pytest.raises(ValueError) as ei:
        load_yaml(str(p))
    return str(ei.value)


def _first_rebar(text):
    """The first rebar line of example_input.yaml, as written."""
    for line in text.splitlines():
        if line.strip().startswith("- {") and "material" in line \
                and ("As" in line or "diameter" in line):
            return line
    raise AssertionError("no rebar line")


@pytest.mark.parametrize("old, new, words", [
    ("bonded: true", "bounded: true", ["bounded", "tendons[0]"]),
    ("eps_pe: 0.0060", "eps_p: 0.0060", ["eps_p"]),
    ("bonded: true", "bonded: 'false'", ["'bonded' must be a boolean"]),
])
def test_tendon_key_refusals(tmp_path, old, new, words):
    assert old in SLAB
    msg = _refusal(tmp_path, SLAB.replace(old, new, 1))
    for w in words:
        assert w in msg


def test_tendon_without_prestrain_or_bond(tmp_path):
    for key in ("eps_pe", "bonded"):
        lines = [ln for ln in SLAB.splitlines()
                 if not ln.strip().startswith(key + ":")]
        assert key in _refusal(tmp_path, "\n".join(lines))


def test_rebar_misspelt_key(tmp_path):
    line = _first_rebar(RC)
    bad = line.replace("}", ", embeded: false}", 1)
    assert "embeded" in _refusal(tmp_path, RC.replace(line, bad, 1))


def test_rebar_non_positive_area_is_not_replaced(tmp_path):
    # RebarLayer replaces As <= 0 with the area of the diameter: the
    # loader refuses before it can.
    line = "    - {y: 40,  x: 40,  As: 314.17, material: steel_1}"
    assert line in RC
    bad = "    - {y: 40,  x: 40,  As: -5, diameter: 20, material: steel_1}"
    assert "must be positive" in _refusal(tmp_path, RC.replace(line, bad, 1))


def test_demand_axial_force_is_required(tmp_path):
    text = RC.replace("demands:\n", "demands:\n  - {name: ZZ, Mx_kNm: 2.0, "
                      "My_kNm: 3.0}\n", 1)
    msg = _refusal(tmp_path, text)
    assert "'N_kN'" in msg and "'ZZ'" in msg


def test_demand_absent_moment_is_still_a_zero(tmp_path):
    # Phase 39 rule kept (the review oracles rely on it): an omitted
    # moment component is a zero action.
    p = tmp_path / "doc.yaml"
    p.write_text(RC.replace("demands:\n", "demands:\n  - {name: ZZ, "
                            "N_kN: -10.0}\n", 1), encoding="utf-8")
    zz = [d for d in load_yaml(str(p))["demands"] if d["name"] == "ZZ"][0]
    assert (zz["N"], zz["Mx"], zz["My"]) == (-10e3, 0.0, 0.0)


def test_inline_envelope_member_axial_force_is_required(tmp_path):
    text = RC + ("\nenvelopes:\n  - name: E\n    members:\n"
                 "      - {Mx_kNm: 10, My_kNm: 0}\n")
    assert "'N_kN'" in _refusal(tmp_path, text)
