# ---------------------------------------------------------------------------
# GenSec — Copyright (c) 2026 Andrea Albero
# This file is part of GenSec.  AGPL-3.0-or-later.
# ---------------------------------------------------------------------------
"""Phase 44, A-6: the input-contract debt of Phase 43 is closed.

Ratified by the user on 2026-12-07 (roadmap 02, A-6): no physical or
normative key stays optional and no library default stands in for it.
Each omission is refused by name, in the YAML loader and in the library
constructor alike.
"""
import pytest

from gensec.io_yaml import load_yaml

SLAB = open("examples/example_strand_only_slab.yaml", encoding="utf-8").read()
RC = open("examples/example_input.yaml", encoding="utf-8").read()


def _load(tmp_path, text):
    p = tmp_path / "doc.yaml"
    p.write_text(text, encoding="utf-8")
    return load_yaml(str(p))


def _refusal(tmp_path, text):
    with pytest.raises(ValueError) as ei:
        _load(tmp_path, text)
    return str(ei.value)


def _drop_key(text, key, nth=0):
    """*text* with the *nth* ``key: value`` (flow or block) removed."""
    import re
    pat = re.compile(r"(,\s*%s:\s*[^,}\n]+)|(^\s*%s:[^\n]*\n)" % (key, key),
                     re.M)
    hits = list(pat.finditer(text))
    assert len(hits) > nth, f"{key} not in the base document"
    m = hits[nth]
    return text[:m.start()] + text[m.end():]


# --- A6-1: both moment components are declared ------------------------

@pytest.mark.parametrize("component", ["Mx_kNm", "My_kNm"])
def test_demand_moment_component_is_required(tmp_path, component):
    other = "My_kNm" if component == "Mx_kNm" else "Mx_kNm"
    text = RC.replace("demands:\n", "demands:\n  - {name: ZZ, N_kN: -10.0, "
                      f"{other}: 1.0}}\n", 1)
    msg = _refusal(tmp_path, text)
    assert f"'{component}'" in msg and "'ZZ'" in msg


def test_legacy_M_kNm_stands_for_Mx(tmp_path):
    text = RC.replace("demands:\n", "demands:\n  - {name: ZZ, N_kN: -10.0, "
                      "M_kNm: 5.0, My_kNm: 0.0}\n", 1)
    zz = [d for d in _load(tmp_path, text)["demands"]
          if d["name"] == "ZZ"][0]
    assert (zz["N"], zz["Mx"], zz["My"]) == (-10e3, 5e6, 0.0)


def test_declared_zero_moments_load(tmp_path):
    text = RC.replace("demands:\n", "demands:\n  - {name: ZZ, N_kN: -10.0, "
                      "Mx_kNm: 0.0, My_kNm: 0.0}\n", 1)
    zz = [d for d in _load(tmp_path, text)["demands"]
          if d["name"] == "ZZ"][0]
    assert (zz["Mx"], zz["My"]) == (0.0, 0.0)


@pytest.mark.parametrize("component", ["Mx_kNm", "My_kNm"])
def test_inline_member_moment_component_is_required(tmp_path, component):
    other = "My_kNm" if component == "Mx_kNm" else "Mx_kNm"
    text = RC + ("\nenvelopes:\n  - name: E\n    members:\n"
                 f"      - {{N_kN: 0, {other}: 10}}\n")
    msg = _refusal(tmp_path, text)
    assert f"'{component}'" in msg and "member [0]" in msg


# --- A6-2: embedded on bars and tendons --------------------------------

def test_rebar_without_embedded_is_refused(tmp_path):
    msg = _refusal(tmp_path, _drop_key(RC, "embedded"))
    assert "'embedded' is required" in msg and "rebars[" in msg


def test_tendon_without_embedded_is_refused(tmp_path):
    i = SLAB.index("tendons:")
    head, tail = SLAB[:i], SLAB[i:]
    msg = _refusal(tmp_path, head + _drop_key(tail, "embedded"))
    assert "'embedded' is required" in msg and "tendons[" in msg


# --- A6-3: mesh_method on shape sections -------------------------------

SHAPE = """
code: ec2
output:
  domain_resolution:
    n_points: 50
    n_angles: 36
    n_angles_mx_my: 144
materials:
  conc: {type: concrete, fck: 30.0, gamma_c: 1.5, long_term_reduction_factor: 0.85, n_parabola: 2.0, eps_c2: -0.002, eps_cu2: -0.0035, fctm: 0.0, Ec: 0.0}
section:
  shape: rect
  params: {B: 300, H: 500}
  bulk_material: conc
  mesh_size: 10
  mesh_method: grid
  rebars: []
demands:
  - {name: D, N_kN: -10.0, Mx_kNm: 0.0, My_kNm: 0.0}
"""


def test_shape_section_base_loads(tmp_path):
    assert _load(tmp_path, SHAPE)["section"].mesh_method == "grid"


def test_shape_section_without_mesh_method_is_refused(tmp_path):
    msg = _refusal(tmp_path, SHAPE.replace("  mesh_method: grid\n", ""))
    assert "mesh_method" in msg and "grid" in msg and "triangle" in msg


# --- A6-4: relaxation_class (EC2 provider) and n_steps (chi from_J) ----

def test_ec2_provider_declares_relaxation_class():
    from gensec.materials.rheology import EC2RheologicalModel
    assert "relaxation_class" in EC2RheologicalModel.DECLARATIONS_REQUIRED


LOSSES = """
losses_models:
  m:
    provider: ec2
    fck: 40
    cement_class: N
    RH: 70
    relaxation_class: 2
    chi: from_J
    n_steps: 100
    relaxation_reduction: 0.8
"""


def _losses(text):
    import yaml
    from gensec.io_yaml import _parse_losses_models
    return _parse_losses_models(yaml.safe_load(text)["losses_models"])


def test_losses_base_parses():
    assert _losses(LOSSES)["m"].n_steps == 100


@pytest.mark.parametrize("key", ["relaxation_class", "n_steps"])
def test_losses_key_is_required(key):
    with pytest.raises(ValueError) as ei:
        _losses(LOSSES.replace(f"    {key}:", f"    zz_{key}:", 1)
                .replace(f"    zz_{key}:", "    #", 1))
    assert key in str(ei.value)


def test_n_steps_not_required_with_a_lumped_chi():
    text = LOSSES.replace("chi: from_J", "chi: lump") \
        .replace("    n_steps: 100\n", "")
    assert _losses(text)["m"].n_steps is None


# --- A6-5: no library default stands in for a declaration --------------

_MATS = load_yaml("examples/example_input.yaml")["materials"]


def _steel():
    return _MATS["steel_1"]


def _conc():
    return _MATS["concrete_1"]


@pytest.mark.parametrize("build, missing", [
    (lambda: __import__("gensec.geometry.fiber", fromlist=["RebarLayer"])
     .RebarLayer(y=40.0, As=314.0, material=_steel()), "embedded"),
    (lambda: __import__("gensec.geometry.fiber", fromlist=["Tendon"])
     .Tendon(y=40.0, Ap=150.0, material=_steel(), embedded=True,
             bonded=True), "eps_pe"),
    (lambda: __import__("gensec.geometry.fiber", fromlist=["Tendon"])
     .Tendon(y=40.0, Ap=150.0, material=_steel(), eps_pe=0.0,
             bonded=True), "embedded"),
    (lambda: __import__("gensec.geometry.fiber", fromlist=["Tendon"])
     .Tendon(y=40.0, Ap=150.0, material=_steel(), eps_pe=0.0,
             embedded=True), "bonded"),
    (lambda: __import__("gensec.materials.rheology",
                        fromlist=["EC2RheologicalModel"])
     .EC2RheologicalModel(fck=40, RH=70.0, relaxation_class=2),
     "cement_class"),
    (lambda: __import__("gensec.materials.rheology",
                        fromlist=["EC2RheologicalModel"])
     .EC2RheologicalModel(fck=40, cement_class="N", relaxation_class=2),
     "RH"),
    (lambda: __import__("gensec.materials.rheology",
                        fromlist=["EC2RheologicalModel"])
     .EC2RheologicalModel(fck=40, cement_class="N", RH=70.0),
     "relaxation_class"),
    (lambda: __import__("gensec.materials.prestress_properties",
                        fromlist=["fbpren"])
     .fbpren(1600.0, 1860.0, 0.035, Ep=195000.0, ls="F", NA="EC2"),
     "eps_ud_factor"),
    (lambda: __import__("gensec.materials.prestress_properties",
                        fromlist=["fbpren"])
     .fbpren(1600.0, 1860.0, 0.035, ls="F", NA="EC2", eps_ud_factor=0.9),
     "Ep"),
])
def test_library_constructor_refuses_the_omission(build, missing):
    with pytest.raises(TypeError) as ei:
        build()
    assert missing in str(ei.value)


def test_generic_section_requires_mesh_size_and_method():
    from shapely.geometry import box
    from gensec.geometry.geometry import GenericSection
    for kw, missing in (({"mesh_size": 10.0}, "mesh_method"),
                        ({"mesh_method": "grid"}, "mesh_size")):
        with pytest.raises(TypeError) as ei:
            GenericSection(box(0, 0, 300, 500), _conc(), [], **kw)
        assert missing in str(ei.value)


def test_loss_model_from_J_requires_n_steps():
    from gensec.materials.rheology import EC2RheologicalModel
    from gensec.solver.losses import LossModel
    prov = EC2RheologicalModel(fck=40, cement_class="N", RH=70.0,
                               relaxation_class=2)
    with pytest.raises(ValueError) as ei:
        LossModel(provider=prov, chi="from_J", relaxation_reduction=0.8)
    assert "n_steps" in str(ei.value)
    assert LossModel(provider=prov, chi="from_J", relaxation_reduction=0.8,
                     n_steps=100).n_steps == 100


def test_code_rheological_model_requires_the_declarations():
    from gensec.materials.base import NormativeChoiceNotDeclared
    from gensec.materials.codes import EC2Code
    with pytest.raises(NormativeChoiceNotDeclared) as ei:
        EC2Code().rheological_model(_conc(), RH=70.0,
                                    relaxation_class=2)
    assert "cement_class" in str(ei.value)
    m = EC2Code().rheological_model(_conc(), RH=70.0,
                                    relaxation_class=2, cement_class="N")
    assert m.cement_class == "N"


def test_default_gate_has_no_debt():
    import os
    import sys
    sys.path.insert(0, os.path.join(os.getcwd(), "tools"))
    import material_assumption_reasons as R
    debt = [k for k, v in R.REASONS.items()
            if k.startswith("default|") and v.lstrip().startswith("DEBT")]
    assert debt == []


def test_a_required_dataclass_field_is_not_a_default(tmp_path):
    # field(kw_only=True) declares no value: the I-13 gate must not count
    # it.  field(default=...) still is a default and still needs a reason.
    import shutil
    import subprocess
    import sys
    tools = tmp_path / "tools"
    tools.mkdir()
    for name in ("material_assumption_inventory.py",
                 "material_assumption_reasons.py",
                 "material_assumption_baseline.txt"):
        shutil.copy(f"tools/{name}", tools / name)
    pkg = tmp_path / "src" / "gensec"
    pkg.mkdir(parents=True)
    (pkg / "fake.py").write_text(
        "from dataclasses import dataclass, field\n"
        "@dataclass\nclass Z:\n"
        "    RH: float = field(kw_only=True)\n"
        "    NA: str = field(default='EC2')\n", encoding="utf-8")
    p = subprocess.run([sys.executable, str(tools / "material_assumption_"
                                            "inventory.py"), "--gate"],
                       capture_output=True, text=True, encoding="utf-8")
    assert "Z.NA" in p.stdout and "Z.RH" not in p.stdout
