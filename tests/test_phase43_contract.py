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
    line = "    - {y: 40,  x: 40,  As: 314.17, material: steel_1, embedded: true}"
    assert line in RC
    bad = "    - {y: 40,  x: 40,  As: -5, diameter: 20, material: steel_1, embedded: true}"
    assert "must be positive" in _refusal(tmp_path, RC.replace(line, bad, 1))


def test_demand_axial_force_is_required(tmp_path):
    text = RC.replace("demands:\n", "demands:\n  - {name: ZZ, Mx_kNm: 2.0, "
                      "My_kNm: 3.0}\n", 1)
    msg = _refusal(tmp_path, text)
    assert "'N_kN'" in msg and "'ZZ'" in msg


def test_demand_absent_moment_is_refused(tmp_path):
    # Phase 44, A-6: the Phase 39 rule (an omitted moment component is a
    # zero action) is gone; the omission is refused by name.  The rule
    # this test used to assert is the debt the user ratified for closure
    # on 2026-12-07.
    msg = _refusal(tmp_path, RC.replace("demands:\n", "demands:\n  - {name: "
                                        "ZZ, N_kN: -10.0}\n", 1))
    assert "'Mx_kNm'" in msg and "'ZZ'" in msg


def test_inline_envelope_member_axial_force_is_required(tmp_path):
    text = RC + ("\nenvelopes:\n  - name: E\n    members:\n"
                 "      - {Mx_kNm: 10, My_kNm: 0}\n")
    assert "'N_kN'" in _refusal(tmp_path, text)


# --- I-4 (R-31): impossible geometry and malformed documents ----------

def test_bar_outside_the_outline_is_refused(tmp_path):
    line = "    - {y: 40,  x: 40,  As: 314.17, material: steel_1, embedded: true}"
    assert line in RC
    out = "    - {y: 9000,  x: 40,  As: 314.17, material: steel_1, embedded: true}"
    assert "outside the section outline" in _refusal(
        tmp_path, RC.replace(line, out, 1))


def test_bar_outside_declared_not_embedded_loads(tmp_path):
    line = "    - {y: 40,  x: 40,  As: 314.17, material: steel_1, embedded: true}"
    out = ("    - {y: 9000,  x: 40,  As: 314.17, material: steel_1, "
           "embedded: false}")
    p = tmp_path / "doc.yaml"
    p.write_text(RC.replace(line, out, 1), encoding="utf-8")
    assert load_yaml(str(p))["section"] is not None


@pytest.mark.parametrize("old, new", [
    ("  B: ", "  B: -"),
    ("    hw: 450\n", "    hw: 0\n"),
])
def test_non_positive_dimension_is_refused(tmp_path, old, new):
    doc = RC if old == "  B: " else open("examples/example_tee.yaml",
                                         encoding="utf-8").read()
    assert old in doc
    assert "must be a positive number" in _refusal(
        tmp_path, doc.replace(old, new, 1))


def test_invalid_yaml_is_a_value_error(tmp_path):
    assert "not valid YAML" in _refusal(tmp_path, "a: [1, 2\nb: }")


def test_api_invalid_yaml_is_a_value_error():
    import gensec.api as A
    with pytest.raises(ValueError, match="not valid YAML"):
        A.inspect(yaml_text="a: [1, 2\nb: }")


# --- I-5 (R-33): the mesh size is declared ------------------------------

@pytest.mark.parametrize("old, new, words", [
    ("  mesh_size: 15\n", "", "mesh_size"),
    ("  mesh_size: 15\n", "  mesh_size: 0\n", "positive"),
    ("  mesh_size: 15\n", "  mesh_size: 5000\n", "shorter bounding side"),
])
def test_mesh_size(tmp_path, old, new, words):
    tee = open("examples/example_tee.yaml", encoding="utf-8").read()
    assert old in tee
    assert words in _refusal(tmp_path, tee.replace(old, new, 1))


# --- I-9 (R-53): explicit axial levels ----------------------------------

def test_explicit_levels_load(tmp_path):
    p = tmp_path / "doc.yaml"
    p.write_text(RC.replace("output:\n", "output:\n  n_levels_mode: explicit"
                            "\n  n_levels_values: [-1500.0, -300.0]\n", 1),
                 encoding="utf-8")
    assert load_yaml(str(p))["output_options"]["n_levels_values"] == [
        -1500.0, -300.0]


@pytest.mark.parametrize("block, words", [
    ("  n_levels_mode: explicit\n", "needs n_levels_values"),
    ("  n_levels_values: [-100.0]\n", "would be ignored"),
    ("  n_levels_mode: every\n", "Admissible"),
])
def test_level_refusals(tmp_path, block, words):
    assert words in _refusal(tmp_path, RC.replace("output:\n",
                                                  "output:\n" + block, 1))


# --- I-3 (R-10): type: tabulated loads from YAML -------------------------

TABULATED = """
code: custom
output:
  domain_resolution:
    n_points: 50
    n_angles: 36
    n_angles_mx_my: 144
materials:
  m: {type: tabulated, strains: [-0.01, 0.01], stresses: [-300.0, 300.0], gamma_m: 1.0,
      compression_pivot: none}
section:
  B: 300
  H: 500
  bulk_material: m
  n_fibers_y: 20
demands:
  - {name: D, N_kN: 0.0, Mx_kNm: -20.0, My_kNm: 0.0}
"""


def test_tabulated_material_loads_and_is_named(tmp_path):
    # R-10: a read-only 'name' made the loader's naming fail.  The
    # review's reproducer omits compression_pivot, which 'code: custom'
    # requires of a bulk law (D0-2), so it stays xfail for that reason.
    p = tmp_path / "doc.yaml"
    p.write_text(TABULATED, encoding="utf-8")
    d = load_yaml(str(p))
    assert d["section"].bulk_material.name == "m"
