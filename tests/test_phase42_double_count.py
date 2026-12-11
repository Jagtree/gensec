"""Phase 42, S-7 (REVIEW_02 R-56, decision D7 (a)): the F-1 guard is cumulative.

In a staged combination written by hand, an action declared by ``ref`` at
stage *a* (tendon not yet prestrained: allowed) stays in the cumulative
demand.  When stage *b* gives the tendon its prestrain (``eps_override``,
grouting) the force was counted twice and accepted, because the guard
checked the declaring stage only; the natural withdrawal by ``ref`` was
refused.  Cases of the reviewer's probe c17: A refused, B accepted, C and R
unchanged.
"""
import textwrap

import pytest

from gensec.io_yaml import load_yaml

_BASE = textwrap.dedent("""\
    code: ec2
    schema_version: 1
    output:
      domain_resolution:
        n_points: 50
        n_angles: 36
        n_angles_mx_my: 144
    materials:
      conc: {type: concrete_ec2_gen1, enable_tension: false, fck: 40, ls: F,
             loadtype: slow, TypeConc: R, NA: French, time: 28, fck_age: 28}
      strand: {type: prestressing_steel_ec2, class: Y1860S7, ls: F,
               diagram: inclined, NA: EC2, eps_ud_factor: 0.9,
               works_in_compression: false}
    section:
      B: 300
      H: 300
      bulk_material: conc
      n_fibers_y: 60
      tendons:
        - {name: P1, y: 150, x: 150, Ap: 1000, material: strand,
           eps_pe: 0.0, bonded: true, embedded: true}
    demands:
      - {name: G, N_kN: -1.0, Mx_kNm: 0.0, My_kNm: 0.0}
    """)


def _doc(tmp_path, a_action, b_action, eps_b="0.005"):
    lines = ["combinations:", "  - name: S", "    stages:",
             "      - name: a",
             "        components: [{ref: G, factor: 1.0}]"]
    if a_action:
        lines.append(f"        prestress_actions: [{a_action}]")
    lines += ["      - name: b", "        components: []"]
    if b_action:
        lines.append(f"        prestress_actions: [{b_action}]")
    if eps_b:
        lines.append(f"        section_ops: {{eps_override: {{P1: {eps_b}}}}}")
    p = tmp_path / "m.yaml"
    p.write_text(_BASE + "\n".join(lines) + "\n", encoding="utf-8")
    return str(p)


def _cumulative_N(data, demand):
    """Cumulative axial force at the last stage, from the resolved actions."""
    N = demand["N"]
    for st in data["combinations"][0]["stages"]:
        N += sum(a.triple()[0] for a in st.get("_prestress_actions", []))
    return N


ACTION = "{ref: P1, P_kN: 1300.0}"


def test_A_action_still_in_the_demand_when_the_tendon_is_grouted(tmp_path):
    with pytest.raises(ValueError, match="counted twice"):
        load_yaml(_doc(tmp_path, ACTION, None))


@pytest.mark.parametrize("withdrawal", ["{ref: P1, P_kN: -1300.0}",
                                        "{x: 150, y: 150, P_kN: -1300.0}"])
def test_B_C_exact_withdrawal_at_the_grouting_stage(tmp_path, withdrawal):
    d = load_yaml(_doc(tmp_path, ACTION, withdrawal))
    assert _cumulative_N(d, d["demands"][0]) == pytest.approx(-1e3)


def test_R_physical_state_without_action(tmp_path):
    load_yaml(_doc(tmp_path, None, None))


def test_a_partial_withdrawal_is_still_refused(tmp_path):
    with pytest.raises(ValueError, match="counted twice"):
        load_yaml(_doc(tmp_path, ACTION, "{ref: P1, P_kN: -1000.0}"))


def test_an_action_on_a_tendon_that_never_gets_prestrain_stays(tmp_path):
    # Post-tensioned and never grouted: the force is a demand-side action
    # for the whole combination, and nothing counts it twice.
    load_yaml(_doc(tmp_path, ACTION, None, eps_b=None))


def test_single_stage_rule_of_F1_is_unchanged(tmp_path):
    # Same stage: prestrain and a further ref action on the tendon.
    p = tmp_path / "m.yaml"
    p.write_text(_BASE + textwrap.dedent("""\
        combinations:
          - name: S
            stages:
              - name: a
                components: [{ref: G, factor: 1.0}]
                prestress_actions: [{ref: P1, P_kN: 300.0}]
                section_ops: {eps_override: {P1: 0.005}}
        """), encoding="utf-8")
    with pytest.raises(ValueError, match="counted twice"):
        load_yaml(str(p))
