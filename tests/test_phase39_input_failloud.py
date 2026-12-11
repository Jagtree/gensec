r"""
Phase 39 — input fail-loud (Phase 1 of ``ROADMAP_POST_AUDIT_01``).

Every class below closes one finding of ``AUDIT_ENG_01`` /
``AUDIT_ENG_01_ADDENDUM_A``.  Each fixture is the audit's own probe case
(``tests/data/audit01/``), and each was measured **before** the repair
showing the defect and **after** it showing the inverted outcome; the
two measurements are in ``handoff/39_0-GENSEC_LEDGER_39.md``.

A refusal is tested on its **content** -- the field, the value seen and
the reason -- and never on the exception type alone: a refusal that
does not say what to look at is a silent failure with an extra step.
"""

from __future__ import annotations

import copy
import os

import pytest
import yaml

from gensec.io_yaml import load_yaml

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data", "audit01")
EXAMPLES = os.path.join(os.path.dirname(HERE), "examples")


def _case(name):
    return os.path.join(DATA, name)


def _read(name):
    with open(_case(name), encoding="utf-8") as f:
        return yaml.safe_load(f)


def _load_doc(doc, tmp_path, fname="doc.yaml"):
    path = tmp_path / fname
    path.write_text(yaml.safe_dump(doc, sort_keys=False), encoding="utf-8")
    return load_yaml(str(path))


def _refusal(doc, tmp_path):
    with pytest.raises(ValueError) as exc:
        _load_doc(doc, tmp_path)
    return str(exc.value)


# ----------------------------------------------------------------------
#  A-1 — demand components under an unrecognised key
# ----------------------------------------------------------------------

class TestA1DemandComponents:
    r"""
    AUD-A-1.  PRE: ``{N_kN: 0, My_kNm: 150}`` parsed My = 0;
    ``Mx_kNM: 900`` parsed Mx = 0; the shipped ACI example verified two
    all-zero demands.  Decision recorded in the ledger: an **absent**
    component is a zero action declared by omission, which is safe only
    because every other key is now refused.
    """

    def test_each_component_is_read_on_its_own(self):
        demands = {d["name"]: d
                   for d in load_yaml(_case("A1_sign_right_rebar.yaml"))
                   ["demands"]}
        only = demands["My_only_key"]
        assert only["My"] == pytest.approx(150.0e6)
        assert only["Mx"] == 0.0 and only["N"] == 0.0

    def test_a_misspelt_component_is_refused_by_name(self):
        with pytest.raises(ValueError) as exc:
            load_yaml(_case("E3_degenerate.yaml"))
        msg = str(exc.value)
        assert "demand 'typo_key'" in msg
        assert "'Mx_kNM'" in msg
        assert "Mx_kNm" in msg            # the valid set is listed

    def test_the_aci_example_as_the_audit_found_it_is_refused(self):
        with pytest.raises(ValueError):
            load_yaml(_case("I1_example_aci318_copy.yaml"))

    def test_the_shipped_aci_example_verifies_its_actual_demands(self):
        demands = {d["name"]: d
                   for d in load_yaml(os.path.join(
                       EXAMPLES, "example_aci318.yaml"))["demands"]}
        # Sagging with the bars at the bottom is negative Mx (D0-5).
        assert demands["Mu_sag"]["Mx"] == pytest.approx(-250.0e6)
        assert demands["service"]["N"] == pytest.approx(-400.0e3)
        assert demands["service"]["Mx"] == pytest.approx(-120.0e6)

    def test_legacy_m_knm_and_my_are_independent(self, tmp_path):
        doc = _read("A1_sign_right_rebar.yaml")
        # Phase 43 I-1: N_kN is declared (was an implicit zero).
        doc["demands"] = [{"name": "legacy", "N_kN": 0.0, "M_kNm": 10.0,
                           "My_kNm": 5.0}]
        d = _load_doc(doc, tmp_path)["demands"][0]
        assert d["Mx"] == pytest.approx(10.0e6)
        assert d["My"] == pytest.approx(5.0e6)     # was forced to 0

    def test_m_knm_with_mx_knm_is_two_values_for_one_component(
            self, tmp_path):
        doc = _read("A1_sign_right_rebar.yaml")
        doc["demands"] = [{"name": "both", "M_kNm": 1.0, "Mx_kNm": 2.0}]
        msg = _refusal(doc, tmp_path)
        assert "'both'" in msg and "M_kNm" in msg and "Mx_kNm" in msg

    def test_a_demand_with_no_component_is_refused(self, tmp_path):
        doc = _read("A1_sign_right_rebar.yaml")
        doc["demands"] = [{"name": "empty"}]
        msg = _refusal(doc, tmp_path)
        assert "'empty'" in msg and "no action component" in msg

    def test_an_envelope_member_with_an_unknown_key_is_refused(
            self, tmp_path):
        doc = _read("A1_sign_right_rebar.yaml")
        doc["envelopes"] = [{"name": "env", "members": [
            {"N_kN": 0.0, "Mx_kNm": 1.0, "My_kNm": 0.0},
            {"N_kN": 0.0, "My_knm": 150.0}]}]
        msg = _refusal(doc, tmp_path)
        assert "envelope 'env', member [1]" in msg and "'My_knm'" in msg

    def test_an_envelope_member_ref_with_inline_values_is_refused(
            self, tmp_path):
        doc = _read("A1_sign_right_rebar.yaml")
        doc["envelopes"] = [{"name": "env", "members": [
            {"ref": "My_pos", "Mx_kNm": 99.0}]}]
        msg = _refusal(doc, tmp_path)
        assert "'My_pos'" in msg and "Mx_kNm" in msg

    def test_an_unknown_envelope_key_is_refused(self, tmp_path):
        doc = _read("A1_sign_right_rebar.yaml")
        doc["envelopes"] = [{"name": "env", "member": []}]
        msg = _refusal(doc, tmp_path)
        assert "envelope 'env'" in msg and "'member'" in msg

    def test_a_component_with_an_unknown_key_is_refused(self, tmp_path):
        doc = _read("A1_sign_right_rebar.yaml")
        doc["combinations"] = [{"name": "C", "components": [
            {"ref": "My_pos", "factr": 1.35}]}]
        msg = _refusal(doc, tmp_path)
        assert "Combination 'C', component [0]" in msg and "'factr'" in msg

    def test_a_stage_component_with_an_unknown_key_is_refused(
            self, tmp_path):
        doc = _read("A1_sign_right_rebar.yaml")
        doc["combinations"] = [{"name": "S", "stages": [
            {"name": "s1", "components": [{"ref": "My_pos",
                                          "Factor": 2.0}]}]}]
        msg = _refusal(doc, tmp_path)
        assert "stage 's1', component [0]" in msg and "'Factor'" in msg


# ----------------------------------------------------------------------
#  B-2 — a declared normative parameter outside its admissible set
# ----------------------------------------------------------------------

class TestB2AdmissibleMembership:
    r"""
    AUD-B-2.  PRE: ``ls: ULS`` loaded with gamma_c = 1 and f_cd = 25.5
    MPa (+50 % on the 17.0 of ``ls: F``); ``fben2(ls='xyz')`` gave
    gamma_c = 1.
    """

    def test_ls_uls_is_refused_with_field_value_and_set(self):
        with pytest.raises(ValueError) as exc:
            load_yaml(_case("B2_ls_ULS.yaml"))
        msg = str(exc.value)
        assert "material 'c'" in msg
        assert "'ls' = 'ULS'" in msg
        assert "not an admissible value" in msg
        assert "['F', 'A', 'QP', 'C']" in msg

    def test_ls_f_is_unchanged(self):
        c = load_yaml(_case("B2_ls_F.yaml"))["materials"]["c"]
        assert c.gamma_c == 1.5
        # Phase 40 (AUD-B-1): 17.0 was alpha_cc 0.85 (k_t on the wrong
        # branch); the French annex value is 1.0.  gamma_c is what B-2
        # pins, and it is unchanged.
        assert c.fcd == pytest.approx(20.0, rel=1e-12)

    def test_membership_is_typed(self, tmp_path):
        doc = _read("B2_ls_F.yaml")
        doc["materials"]["c"]["TypeConc"] = "X"
        msg = _refusal(doc, tmp_path)
        assert "'TypeConc' = 'X'" in msg and "['R', 'N', 'S']" in msg

    @pytest.mark.parametrize("ls", ["ULS", "xyz", "SLS", ""])
    def test_fben2_refuses_an_unknown_limit_state(self, ls):
        from gensec.materials.ec2_properties import fben2
        with pytest.raises(ValueError) as exc:
            fben2(fck=30.0, ls=ls, loadtype="slow", TypeConc="N",
                  NA="French", time=28, fck_age=28)
        assert repr(ls) in str(exc.value)
        assert "Admissible" in str(exc.value)

    @pytest.mark.parametrize("ls,gamma", [("F", 1.5), ("A", 1.2),
                                          ("S", 1.0), ("QP", 1.0),
                                          ("C", 1.0)])
    def test_fben2_known_limit_states(self, ls, gamma):
        from gensec.materials.ec2_properties import fben2
        p = fben2(fck=30.0, ls=ls, loadtype="slow", TypeConc="N",
                  NA="French", time=28, fck_age=28)
        assert p.gamma_c == gamma

    def test_prestressing_steel_refuses_an_unknown_limit_state(self):
        from gensec.materials.prestress_properties import (
            gamma_s_prestress)
        with pytest.raises(ValueError) as exc:
            gamma_s_prestress(ls="ULS", NA="EC2")
        assert "'ULS'" in str(exc.value)
        assert gamma_s_prestress(ls="F", NA="EC2") == 1.15
        assert gamma_s_prestress(ls="QP", NA="EC2") == 1.0


# ----------------------------------------------------------------------
#  B-3 — normative defaults inside the neutral containers
# ----------------------------------------------------------------------

_CONCRETE_LAW = ("n_parabola", "eps_c2", "eps_cu2", "fct", "Ec")
_STEEL_LAW = ("fyk", "gamma_s", "Es", "k_hardening", "eps_su",
              "works_in_compression")


class TestB3NoContainerDefaults:
    r"""
    AUD-B-3.  PRE: ``s: {type: steel}`` loaded as f_yk 450, gamma_s
    1.15, E_s 200 000, k 1, eps_su 0.01; a custom C70 loaded with the
    C50 law (n 2, eps_c2 -0.002, eps_cu2 -0.0035).
    """

    @pytest.mark.parametrize("cls_name,fields", [
        ("Concrete", _CONCRETE_LAW), ("Steel", _STEEL_LAW)])
    def test_the_containers_carry_no_default(self, cls_name, fields):
        import dataclasses
        from gensec import materials
        cls = getattr(materials, cls_name)
        by_name = {f.name: f for f in dataclasses.fields(cls)}
        for name in fields:
            f = by_name[name]
            assert f.default is dataclasses.MISSING, (cls_name, name)
            assert f.default_factory is dataclasses.MISSING

    def test_the_undeclared_steel_is_refused_naming_every_field(self):
        with pytest.raises(ValueError) as exc:
            load_yaml(_case("B3_steel_nodecl.yaml"))
        msg = str(exc.value)
        # the concrete is built first: its five law constants are named
        assert "material 'c'" in msg
        for name in _CONCRETE_LAW:
            # Phase 46 F-1: the input names the tensile strength, the
            # refusal names the four admitted keys instead of 'fct'
            assert repr("fctm" if name == "fct" else name) in msg, name
        assert "suggest" not in msg.lower()

    def test_a_bare_steel_is_refused_naming_every_field(self, tmp_path):
        doc = _read("B5_c70_explicit.yaml")
        doc["materials"]["s"] = {"type": "steel"}
        msg = _refusal(doc, tmp_path)
        assert "material 's'" in msg
        for name in _STEEL_LAW:
            assert repr(name) in msg, name

    def test_the_explicit_c70_loads_with_its_own_law(self):
        c = load_yaml(_case("B5_c70_explicit.yaml"))["materials"]["c"]
        assert c.n_parabola == pytest.approx(1.43744)
        assert c.eps_c2 == pytest.approx(-0.00241594)
        assert c.eps_cu2 == pytest.approx(-0.002656)

    def test_the_eurocode_bridge_is_unaffected(self):
        from gensec.materials.ec2_bridge import concrete_from_class
        c = concrete_from_class("C70/85", ls="F", loadtype="slow",
                                TypeConc="R", NA="French", time=28, enable_tension=False, fck_age=28)
        # EN 1992-1-1 Table 3.1 at f_ck = 70, read off the bridge
        assert c.eps_cu2 == pytest.approx(-0.002656, rel=1e-3)
        assert c.n_parabola == pytest.approx(1.4374, rel=1e-3)

    def test_every_distributed_example_loads(self):
        names = sorted(f for f in os.listdir(EXAMPLES)
                       if f.endswith(".yaml"))
        assert names
        for name in names:
            load_yaml(os.path.join(EXAMPLES, name))


# ----------------------------------------------------------------------
#  F-4a — works_in_compression on prestressing steel
# ----------------------------------------------------------------------

class TestF4aPrestressCompressionDeclared:
    r"""
    AUD-F-4 (addendum A).  PRE: ``F1_pretensioned_uls.yaml`` declares
    nothing and the strand loaded with ``works_in_compression = True``;
    a hull vertex carried the strand at sigma_p = -1391 MPa.
    """

    def test_an_undeclared_strand_is_refused(self):
        with pytest.raises(ValueError) as exc:
            load_yaml(_case("F1_pretensioned_uls.yaml"))
        msg = str(exc.value)
        assert "material 'ps'" in msg
        assert "'works_in_compression' is not declared" in msg
        assert "[True, False]" in msg

    @pytest.mark.parametrize("value", [True, False])
    def test_a_declared_strand_loads_as_declared(self, tmp_path, value):
        doc = _read("F1_pretensioned_uls.yaml")
        doc["materials"]["ps"]["works_in_compression"] = value
        # Phase 40 (AUD-F-1): the case's stage action on the prestrained
        # bonded tendon counts the prestress twice and is refused at
        # load; this test is about the material, so the stage goes.
        doc.pop("combinations")
        ps = _load_doc(doc, tmp_path)["materials"]["ps"]
        assert ps.works_in_compression is value

    def test_a_non_boolean_is_refused(self, tmp_path):
        doc = _read("F1_pretensioned_uls.yaml")
        doc["materials"]["ps"]["works_in_compression"] = "no"
        msg = _refusal(doc, tmp_path)
        assert "'works_in_compression' = 'no'" in msg

    def test_the_bridge_has_no_default(self):
        import inspect
        from gensec.materials.ec2_bridge import (prestress_from_class,
                                                 prestress_from_ec2)
        for fn in (prestress_from_ec2, prestress_from_class):
            p = inspect.signature(fn).parameters["works_in_compression"]
            assert p.kind is inspect.Parameter.KEYWORD_ONLY
            assert p.default is inspect.Parameter.empty

    def test_the_loader_supplies_no_value(self):
        import inspect
        import gensec.io_yaml as io
        src = inspect.getsource(io)
        assert 'get("works_in_compression"' not in src


# ----------------------------------------------------------------------
#  I-1 — the constitutive law and its constants under the declared code
# ----------------------------------------------------------------------

class TestI1LawBelongsToTheDeclaredCode:
    r"""
    AUD-I-1.  PRE: under ``code: aci318-19`` the parabola-rectangle with
    the EN 1992-1-1 eps_cu2 = -0.0035 and gamma_c = 1.5, gamma_s = 1.15
    loaded without comment (``I1b_aci_ec2_constants.yaml``).
    """

    def test_ec2_constants_under_aci_are_refused_one_line_each(self):
        with pytest.raises(ValueError) as exc:
            load_yaml(_case("I1b_aci_ec2_constants.yaml"))
        msg = str(exc.value)
        assert "material 'concrete_4ksi'" in msg
        assert "'aci318-19'" in msg
        assert "gamma_c = 1.5" in msg
        assert "eps_cu2 = -0.0035" in msg and "22.2.2.1" in msg

    def test_the_same_document_under_ec2_loads(self, tmp_path):
        doc = _read("I1b_aci_ec2_constants.yaml")
        doc["code"] = "ec2"
        mats = _load_doc(doc, tmp_path)["materials"]
        assert mats["concrete_4ksi"].eps_cu2 == -0.0035

    def test_a_steel_partial_factor_under_aci_is_refused(self, tmp_path):
        doc = _read("I1b_aci_ec2_constants.yaml")
        doc["materials"]["concrete_4ksi"].update(
            {"gamma_c": 1.0, "eps_cu2": -0.003})
        msg = _refusal(doc, tmp_path)
        assert "material 'grade60'" in msg and "gamma_s = 1.15" in msg

    @pytest.mark.parametrize("spec", [
        {"type": "concrete_ec2_gen1", "enable_tension": False, "class": "C30/37", "ls": "F",
         "loadtype": "slow", "TypeConc": "N", "NA": "French", "time": 28, "fck_age": 28},
        {"type": "prestressing_steel_ec2", "class": "Y1860S7", "ls": "F",
         "NA": "EC2", "eps_ud_factor": 0.9, "diagram": "horizontal",
         "works_in_compression": False},
    ])
    def test_an_ec2_table_law_under_aci_is_refused(self, tmp_path, spec):
        doc = _read("I1b_aci_ec2_constants.yaml")
        doc["materials"]["extra"] = spec
        doc["materials"]["concrete_4ksi"].update(
            {"gamma_c": 1.0, "eps_cu2": -0.003})
        doc["materials"]["grade60"]["gamma_s"] = 1.0
        msg = _refusal(doc, tmp_path)
        assert "material 'extra'" in msg
        assert repr(spec["type"]) in msg and "not admitted" in msg

    def test_the_mechanism_lives_in_the_code_registry(self):
        from gensec.materials.codes import ACI318Code, EC2Code, NTC18Code
        assert "concrete_ec2_gen1" in EC2Code.laws
        assert NTC18Code.laws == EC2Code.laws
        assert "concrete_ec2_gen1" not in ACI318Code.laws
        assert "prestressing_steel_ec2" not in ACI318Code.laws

    def test_the_aci_example_as_the_audit_found_it_is_refused(self):
        with pytest.raises(ValueError):
            load_yaml(_case("I1_example_aci318_copy.yaml"))

    def test_the_shipped_aci_example_carries_aci_constants(self):
        mats = load_yaml(os.path.join(EXAMPLES, "example_aci318.yaml"))[
            "materials"]
        c, s = mats["concrete_4ksi"], mats["grade60"]
        assert c.eps_cu2 == -0.003
        assert c.gamma_c == 1.0 and s.gamma_s == 1.0


# ----------------------------------------------------------------------
#  E-1 — API / GUI status from verified and inside
# ----------------------------------------------------------------------

class TestE1StatusFromTheVerdict:
    r"""
    AUD-E-1.  PRE: with eta_2D off, ``verify_point(0, 0, 150)`` (about
    30 x the My capacity on that side) and ``verify_point(-10000, 0, 0)``
    (N_Rd,min = -3469 kN) both returned ``status ok``: ``api.py`` read
    ``eta_3D``, which the engine no longer produces, and mapped the
    absent value to ``ok``.
    """

    def test_a_point_outside_the_domain_fails(self):
        from gensec import api
        path = _case("E1_api_status_no2D.yaml")
        assert api.verify_point(0.0, 0.0, 150.0,
                                yaml_path=path).status == "fail"
        assert api.verify_point(-10000.0, 0.0, 0.0,
                                yaml_path=path).status == "fail"

    def test_analyze_rows_follow_verified_and_inside(self):
        from gensec import api
        result = api.analyze(yaml_path=_case("E1_api_status_no2D.yaml"))
        rows = {r.name: r for r in result.verification}
        assert rows["My_pos"].status == "fail"
        assert rows["My_neg"].status in ("ok", "warn")

    def test_no_status_is_read_from_eta_3d(self):
        import inspect
        from gensec import api
        src = inspect.getsource(api)
        assert 'get("eta_3D")' not in src
        assert "_status_from_eta(" not in src

    @pytest.mark.parametrize("row,status", [
        ({"verified": True, "inside": True, "eta_norm": 0.5}, "ok"),
        ({"verified": True, "inside": True, "eta_norm": 0.9}, "warn"),
        ({"verified": False, "inside": True, "eta_norm": 1.2}, "fail"),
        ({"verified": True, "inside": False}, "fail"),
        ({"inside": True}, "fail"),
        ({}, "fail"),
    ])
    def test_the_status_rule(self, row, status):
        from gensec.api import _status_from_row
        assert _status_from_row(row) == status


# ----------------------------------------------------------------------
#  B-4 — physically impossible parameter sets
# ----------------------------------------------------------------------

def _steel(**over):
    from gensec.materials import Steel
    kw = dict(fyk=450.0, gamma_s=1.15, Es=200000.0, k_hardening=1.0,
              eps_su=0.01, works_in_compression=True)
    kw.update(over)
    # Phase 44 L-2: eps_uk declared; eps_uk = eps_su is the law of
    # Phases 39-43 (the line ends where the law is cut).
    kw.setdefault("eps_uk", kw["eps_su"])
    return Steel(**kw)


def _concrete(**over):
    from gensec.materials import Concrete
    kw = dict(fck=30.0, gamma_c=1.5, long_term_reduction_factor=0.85,
              n_parabola=2.0, eps_c2=-0.002, eps_cu2=-0.0035, fct=0.0,
              Ec=0.0)
    kw.update(over)
    return Concrete(**kw)


class TestB4PhysicalConsistency:
    r"""
    AUD-B-4.  PRE: ``B4_steel_impossible.yaml`` loaded: eps_su = 0.001
    below eps_yd = 0.001957, k_hardening = 0.5, and a concrete with
    f_ct = 45 MPa against f_ck = 30 MPa.
    """

    def test_the_audit_case_is_refused_one_line_per_defect(self):
        with pytest.raises(ValueError) as exc:
            load_yaml(_case("B4_steel_impossible.yaml"))
        msg = str(exc.value)
        assert "material 'c'" in msg and "material 's'" in msg
        assert "fct = 45.0" in msg
        assert "eps_su = 0.001" in msg and "eps_yd" in msg
        assert "k_hardening = 0.5" in msg
        lines = [ln for ln in msg.splitlines() if ln.strip().startswith("-")]
        assert len(lines) == 3, msg

    @pytest.mark.parametrize("over,field", [
        ({"eps_su": 0.001}, "eps_su"),
        ({"eps_su": 450.0 / 1.15 / 200000.0}, "eps_su"),
        ({"k_hardening": 0.99}, "k_hardening"),
        ({"fyk": 0.0}, "fyk"),
        ({"gamma_s": 0.0}, "gamma_s"),
        ({"Es": -1.0}, "Es"),
    ])
    def test_steel(self, over, field):
        with pytest.raises(ValueError) as exc:
            _steel(**over)
        assert f"Steel.{field} = {over[field]!r}" in str(exc.value)

    @pytest.mark.parametrize("over,field", [
        ({"fct": 30.0, "Ec": 30000.0}, "fct"),
        ({"fct": -1.0}, "fct"),
        ({"Ec": -1.0}, "Ec"),
        ({"fct": 2.0, "Ec": 0.0}, "fct"),
        ({"eps_c2": 0.002}, "eps_c2"),
        ({"eps_c2": 0.0}, "eps_c2"),
        ({"eps_cu2": -0.0015}, "eps_cu2"),
        ({"n_parabola": 0.0}, "n_parabola"),
    ])
    def test_concrete(self, over, field):
        with pytest.raises(ValueError) as exc:
            _concrete(**over)
        assert f"Concrete.{field} = {over[field]!r}" in str(exc.value)

    def test_admissible_sets_still_build(self):
        _steel(); _steel(k_hardening=1.15, eps_su=0.0675)
        _concrete(); _concrete(fct=2.9, Ec=32837.0)
        _concrete(eps_c2=-0.0035, eps_cu2=-0.0035)


# ----------------------------------------------------------------------
#  B-5 — normative arguments of the EC2 service bridge and of fben2
# ----------------------------------------------------------------------

class TestB5NoDefaultNormativeArguments:
    r"""
    AUD-B-5.  PRE: ``service_concrete_from_ec2(fck, fct_eff, ls='F',
    loadtype='slow', TypeConc='R', time=28.0)`` and ``fben2(...,
    NA='French', time=28)``.
    """

    @pytest.mark.parametrize("fn_path", [
        "gensec.materials.ec2_bridge.service_concrete_from_ec2",
        "gensec.materials.ec2_properties.fben2",
    ])
    def test_keyword_only_and_without_default(self, fn_path):
        import importlib
        import inspect
        mod, name = fn_path.rsplit(".", 1)
        fn = getattr(importlib.import_module(mod), name)
        params = inspect.signature(fn).parameters
        for arg in ("ls", "loadtype", "TypeConc", "NA", "time"):
            p = params[arg]
            assert p.kind is inspect.Parameter.KEYWORD_ONLY, (name, arg)
            assert p.default is inspect.Parameter.empty, (name, arg)

    def test_the_service_bridge_passes_the_annex(self):
        from gensec.materials.ec2_bridge import service_concrete_from_ec2
        law = service_concrete_from_ec2(35.0, fct_eff="fctm", ls="QP",
                                        loadtype="slow", TypeConc="N",
                                        NA="French", time=7.0, fck_age=28)
        assert round(law.tangent(0.0) / law.Ecm, 4) == 1.05
        with pytest.raises(ValueError):
            service_concrete_from_ec2(35.0, fct_eff="fctm", ls="QP",
                                      loadtype="slow", TypeConc="N",
                                      NA="Italian", time=7.0, fck_age=28)


# ----------------------------------------------------------------------
#  C-3 — bars without x
# ----------------------------------------------------------------------

class TestC3BarsWithoutX:
    r"""
    AUD-C-3.  PRE: ``example_input.yaml`` layers ``{y: 40, n_bars: 3}``
    without ``x`` were lumped at x = 150 on a biaxial section
    (n_fibers_x = 25): My_max -37 % ... -44 %.
    """

    def test_lumped_layers_are_refused(self):
        with pytest.raises(ValueError) as exc:
            load_yaml(_case("C1_example_input_lumped.yaml"))
        msg = str(exc.value)
        assert "section.rebars[0]" in msg
        assert "'x'" in msg and "n_bars = 3" in msg

    def test_a_single_bar_without_x_on_a_biaxial_section_is_refused(
            self, tmp_path):
        doc = _read("A1_sign_right_rebar.yaml")
        doc["section"]["rebars"] = [{"y": 200, "As": 2000.0,
                                     "material": "s", "embedded": True}]
        msg = _refusal(doc, tmp_path)
        assert "section.rebars[0]" in msg and "biaxial" in msg

    def test_a_single_bar_without_x_where_x_is_read_by_nothing(self):
        # A section whose elements do not span both axes (one column of
        # points): x enters no lever arm, and a single bar without it is
        # admitted.  Legacy B x H sections are isotropic and therefore
        # biaxial.  Phase 45 G-1 (R-5): the criterion is the section's
        # geometry (GenericSection.is_biaxial), no longer n_fibers_x, so
        # the stub carries that attribute.
        from types import SimpleNamespace
        from gensec.io_yaml import _refuse_rebars_without_x
        spec = {"rebars": [{"y": 40, "As": 1500.0, "material": "s", "embedded": True}]}
        _refuse_rebars_without_x(spec, SimpleNamespace(is_biaxial=False))
        with pytest.raises(ValueError):
            _refuse_rebars_without_x(spec, SimpleNamespace(is_biaxial=True))

    def test_the_example_distributes_its_bars(self):
        sec = load_yaml(os.path.join(EXAMPLES, "example_input.yaml"))[
            "section"]
        xs = sorted(set(round(float(x), 6) for x in sec.x_rebars))
        assert len(xs) > 1


# ----------------------------------------------------------------------
#  D0-5 — the My sign convention, documentation against the code
# ----------------------------------------------------------------------

class TestD05SignConvention:
    r"""
    AUD-A-2 / D0-5.  PRE: the documentation stated "M_y positive: left
    edge in compression" and eps = eps0 + chi_x y + chi_y x; the code
    integrates eps = eps0 + chi_x (y - y_ref) - chi_y (x - x_ref) and
    M_y = -sum(sigma A (x - x_ref)), so +My compresses the right edge.
    """

    DOC = os.path.join(os.path.dirname(HERE), "docs", "user_guide",
                       "sign_conventions.rst")

    def test_the_code_compresses_the_right_edge_under_positive_my(self):
        from gensec.solver.integrator import FiberSolver
        sec = load_yaml(_case("A1_sign_right_rebar.yaml"))["section"]
        solver = FiberSolver(sec)
        eps_bulk, _ = solver.strain_field(0.0, 0.0, 1.0e-5)
        right = sec.x_fibers.argmax()
        left = sec.x_fibers.argmin()
        assert eps_bulk[right] < 0.0 < eps_bulk[left]
        N, Mx, My = solver.integrate(0.0, 0.0, 1.0e-5)[:3]
        assert My > 0.0

    def test_the_documentation_states_what_the_code_does(self):
        with open(self.DOC, encoding="utf-8") as f:
            text = f.read()
        assert "Right edge in compression" in text.split("M_y")[1][:400]
        assert r"- \chi_y \, (x - x_{\text{ref}})" in text
        assert r"M_y &= -\sum_i" in text
        assert "Left edge in compression   | Right edge" not in text


# ----------------------------------------------------------------------
#  Follow-ups: the residues the phase recorded, closed
# ----------------------------------------------------------------------

class TestFben2ClosedSets:
    r"""
    PRE: ``fben2(TypeConc='X')`` gave s = 0 (beta_cc = 1 at every age,
    no strength development) and any loadtype other than 'slow' was
    read as 'fast'.
    """

    @pytest.mark.parametrize("kw,name", [({"TypeConc": "X"}, "TypeConc"),
                                         ({"loadtype": "LT"}, "loadtype")])
    def test_unknown_values_are_refused(self, kw, name):
        from gensec.materials.ec2_properties import fben2
        args = dict(fck=30.0, ls="F", loadtype="slow", TypeConc="N",
                    NA="French", time=7, fck_age=28)
        args.update(kw)
        with pytest.raises(ValueError) as exc:
            fben2(**args)
        assert f"{name}={kw[name]!r}" in str(exc.value)
        assert "Admissible" in str(exc.value)

    @pytest.mark.parametrize("tc,s", [("R", 0.20), ("n", 0.25), ("S", 0.38)])
    def test_known_cement_classes(self, tc, s):
        from gensec.materials.ec2_properties import fben2
        p = fben2(fck=30.0, ls="F", loadtype="Slow", TypeConc=tc,
                  NA="French", time=7, fck_age=28)
        assert p.s_cem == s


class TestReferencesResolveAtLoad:
    r"""
    PRE: ``api._Session.build`` dropped a combination or envelope whose
    reference resolved to nothing (``except KeyError: pass``); the CLI
    printed an ERROR line and verified the rest; a second demand with
    the same name silently replaced the first.
    """

    def _doc(self):
        return _read("A1_sign_right_rebar.yaml")

    def test_a_dangling_component_ref_is_refused(self, tmp_path):
        doc = self._doc()
        doc["combinations"] = [{"name": "C", "components": [
            {"ref": "nope", "factor": 1.0}]}]
        msg = _refusal(doc, tmp_path)
        assert "combination 'C'" in msg and "'nope' is not a demand" in msg

    def test_a_dangling_stage_ref_is_refused(self, tmp_path):
        doc = self._doc()
        doc["combinations"] = [{"name": "S", "stages": [
            {"name": "s1", "components": [{"ref": "nope"}]}]}]
        msg = _refusal(doc, tmp_path)
        assert "stage 's1'" in msg and "'nope'" in msg

    def test_a_dangling_envelope_ref_is_refused(self, tmp_path):
        doc = self._doc()
        doc["envelopes"] = [{"name": "E", "members": [{"ref": "nope"}]}]
        msg = _refusal(doc, tmp_path)
        assert "envelope 'E', member [0]" in msg and "'nope'" in msg

    def test_an_envelope_may_name_a_combination(self, tmp_path):
        doc = self._doc()
        doc["combinations"] = [{"name": "C", "components": [
            {"ref": "My_pos", "factor": 1.0}]}]
        doc["envelopes"] = [{"name": "E", "members": [{"ref": "C"}]}]
        assert _load_doc(doc, tmp_path)["envelopes"][0]["name"] == "E"

    def test_a_duplicate_demand_name_is_refused(self, tmp_path):
        doc = self._doc()
        doc["demands"].append({"name": "My_pos", "N_kN": -1.0, "Mx_kNm": 0.0, "My_kNm": 0.0})
        msg = _refusal(doc, tmp_path)
        assert "demand name 'My_pos' is declared more than once" in msg

    def test_api_and_cli_no_longer_skip(self):
        import inspect
        from gensec import api, cli
        for mod in (api, cli):
            src = inspect.getsource(mod)
            assert "except KeyError:\n                pass" not in src
            assert "ERROR in combination" not in src


class TestPrestressingSteelDeclared:
    r"""
    PRE: ``PrestressingSteel()`` built a Y1860 strand at gamma_S = 1.15
    (f_p01d 1391.3, eps_ud 0.02, Ep 195000, works in compression), and
    eps_ud <= eps_el silently zeroed the second-branch slope.
    """

    def test_no_field_has_a_default(self):
        import dataclasses
        from gensec.materials.steel import PrestressingSteel
        for f in dataclasses.fields(PrestressingSteel):
            if f.name in ("f_p01d", "sigma_ud", "eps_ud", "Ep",
                          "works_in_compression"):
                assert f.default is dataclasses.MISSING, f.name

    @pytest.mark.parametrize("over,field", [
        ({"eps_ud": 0.005}, "eps_ud"),
        ({"sigma_ud": 1300.0}, "sigma_ud"),
        ({"Ep": 0.0}, "Ep"),
    ])
    def test_inconsistent_diagrams_are_refused(self, over, field):
        from gensec.materials.steel import PrestressingSteel
        kw = dict(f_p01d=1391.3, sigma_ud=1391.3, eps_ud=0.02,
                  Ep=195000.0, works_in_compression=False)
        kw.update(over)
        with pytest.raises(ValueError) as exc:
            PrestressingSteel(**kw)
        assert f"PrestressingSteel.{field} = {over[field]!r}" in str(
            exc.value)


def test_steel_from_en10025_has_no_default():
    import inspect
    from gensec.materials.ec2_bridge import steel_from_en10025
    for p in inspect.signature(steel_from_en10025).parameters.values():
        assert p.kind is inspect.Parameter.KEYWORD_ONLY, p.name
        assert p.default is inspect.Parameter.empty, p.name


class TestTensionBranchDeclared:
    r"""
    PRE: the loader read ``enable_tension`` as False and ``tension_fct``
    as 'fctd' when absent, and the EC2 bridge had the same defaults.
    """

    def _doc(self):
        return _read("B2_ls_F.yaml")

    def test_an_undeclared_branch_is_refused(self, tmp_path):
        doc = self._doc()
        del doc["materials"]["c"]["enable_tension"]
        msg = _refusal(doc, tmp_path)
        assert "'enable_tension' is not declared" in msg

    def test_a_branch_without_its_strength_is_refused(self, tmp_path):
        doc = self._doc()
        doc["materials"]["c"]["enable_tension"] = True
        msg = _refusal(doc, tmp_path)
        assert "'tension_fct' is not declared" in msg
        assert "['fctd', 'fctm', 'fctk']" in msg

    def test_a_strength_without_a_branch_is_refused(self, tmp_path):
        doc = self._doc()
        doc["materials"]["c"]["tension_fct"] = "fctm"
        msg = _refusal(doc, tmp_path)
        assert "'tension_fct' = 'fctm'" in msg and "no effect" in msg

    def test_a_declared_branch_loads(self, tmp_path):
        doc = self._doc()
        doc["materials"]["c"].update(enable_tension=True, tension_fct="fctm")
        c = _load_doc(doc, tmp_path)["materials"]["c"]
        assert c.fct == pytest.approx(c.ec2.fctm)

    def test_the_bridge_has_no_default(self):
        import inspect
        from gensec.materials.ec2_bridge import (concrete_from_class,
                                                 concrete_from_ec2)
        for fn in (concrete_from_ec2, concrete_from_class):
            p = inspect.signature(fn).parameters["enable_tension"]
            assert p.kind is inspect.Parameter.KEYWORD_ONLY
            assert p.default is inspect.Parameter.empty
