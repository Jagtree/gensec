"""Phase 40 — physics (Phase 2 of ROADMAP_POST_AUDIT_01).

Each test is an audit probe whose outcome was inverted by this phase:
the probe ran on the Phase 39 tree and showed the defect, and runs here
showing the corrected physics.  Cases are in ``tests/data/audit02``:
copies of the audit cases with every constant Phase 39 made mandatory
declared at the value its default gave (each file says what changed).
"""
import copy
import os

import pytest
import yaml

from gensec.io_yaml import load_yaml

DATA = os.path.join(os.path.dirname(__file__), "data", "audit02")


def _case(name):
    with open(os.path.join(DATA, name), encoding="utf-8") as f:
        return yaml.safe_load(f)


def _load(doc, tmp_path, name="case.yaml"):
    p = tmp_path / name
    p.write_text(yaml.safe_dump(doc, sort_keys=False), encoding="utf-8")
    return load_yaml(str(p))


# ---------------------------------------------------------------------
# F-1 — prestress counted twice (action + prestrain)
# ---------------------------------------------------------------------

class TestF1PrestressCountedTwice:
    """AUD-F-1, decision F-1 (restricted refusal)."""

    def test_the_audit_case_is_refused_with_field_value_and_reason(self):
        with pytest.raises(ValueError) as ei:
            load_yaml(os.path.join(DATA, "F1_pretensioned_uls.yaml"))
        msg = str(ei.value)
        assert "counted twice" in msg
        assert "combination 'double_count_probe'" in msg
        assert "stage 's1'" in msg
        assert "ref 'T1'" in msg
        assert "eps_init = 0.006" in msg
        assert "already in the section resultant" in msg

    def test_refused_by_integer_ref_too(self, tmp_path):
        doc = _case("F1_pretensioned_uls.yaml")
        act = doc["combinations"][0]["stages"][0]["prestress_actions"][0]
        act["ref"] = 0
        with pytest.raises(ValueError, match=r"ref 0 names a bonded"):
            _load(doc, tmp_path)

    def test_an_unbonded_restressing_located_by_xy_is_an_action(
            self, tmp_path):
        """An unbonded / external tendon is not a section element: its
        (re-)stressing is a force, Delta P, located by x/y."""
        doc = _case("F1_pretensioned_uls.yaml")
        stage = doc["combinations"][0]["stages"][0]
        stage["prestress_actions"] = [
            {"x": 150.0, "y": 100.0, "sigma_p0": 1170.0, "Ap": 1000.0}]
        d = _load(doc, tmp_path)
        a = d["combinations"][0]["stages"][0]["_prestress_actions"][0]
        assert a.N == pytest.approx(-1170.0e3)
        assert a.Mx == pytest.approx(234.0e6)

    def test_a_tendon_inactive_at_that_stage_is_an_action(self, tmp_path):
        doc = _case("F1_pretensioned_uls.yaml")
        stage = doc["combinations"][0]["stages"][0]
        stage["section_ops"] = {"deactivate": ["T1"]}
        d = _load(doc, tmp_path)
        assert len(d["combinations"][0]["stages"][0]
                   ["_prestress_actions"]) == 1

    def test_a_tendon_without_prestrain_is_an_action(self, tmp_path):
        doc = _case("F1_pretensioned_uls.yaml")
        doc["section"]["tendons"][0]["eps_pe"] = 0.0
        d = _load(doc, tmp_path)
        assert len(d["combinations"][0]["stages"][0]
                   ["_prestress_actions"]) == 1

    def test_the_refusal_follows_the_stage_state(self, tmp_path):
        """Deactivated in s1 (action accepted), re-activated in s2 with
        its prestrain (the same action refused, on s2 only)."""
        doc = _case("F1_pretensioned_uls.yaml")
        s1 = doc["combinations"][0]["stages"][0]
        s1["section_ops"] = {"deactivate": ["T1"]}
        s2 = copy.deepcopy(s1)
        s2["name"] = "s2"
        s2["section_ops"] = {"activate": ["T1"]}
        doc["combinations"][0]["stages"].append(s2)
        with pytest.raises(ValueError) as ei:
            _load(doc, tmp_path)
        msg = str(ei.value)
        assert "stage 's2'" in msg
        assert "stage 's1'" not in msg


# ---------------------------------------------------------------------
# F-2 — grout_selfconsistent at zero post-grout demand; A6 (D0-1)
# ---------------------------------------------------------------------

def _grout_readback(section, demand):
    """The audit probe pF_grout.py: one tendon jacked to 1400 MPa,
    grouted, then read back on the bonded section under *demand*."""
    import numpy as np
    from gensec.solver.integrator import FiberSolver
    from gensec.solver.posttension import (solve_posttension_sequence,
                                           grout_selfconsistent,
                                           _bonded_state)
    from gensec.solver.section_state import materialize_view
    res = solve_posttension_sequence(section, sigma_p0=[1400.0],
                                     order=[0], base_N=0.0, base_Mx=0.0,
                                     base_My=0.0)
    _g, by_local, _k, _r = grout_selfconsistent(section, res, [0],
                                                demand_after=demand)
    ei = by_local[0]
    view = materialize_view(section,
                            _bonded_state(section, None, [0], [ei]))
    sv = FiberSolver(view)
    sol = sv.solve_equilibrium(*demand, tol=1e-6)
    eps_sec = (float(sol["eps0"])
               + float(sol["chi_x"]) * (section.y_tendons[0] - sv.y_ref))
    Ep = section.tendons[0].material.Ep
    return ei, Ep * (eps_sec + ei), float(np.asarray(res.eps_pe_eff)[0]) * Ep


class TestF2GroutAtZeroDemand:
    """AUD-F-2: grouting is not a mechanical event."""

    @pytest.fixture(scope="class")
    def section(self):
        return load_yaml(os.path.join(
            DATA, "F2_example_prestress_copy.yaml"))["section"]

    def test_read_back_is_the_jack_at_zero_and_at_one_newton(self, section):
        e0, s0, eff = _grout_readback(section, (0.0, 0.0, 0.0))
        e1, s1, _ = _grout_readback(section, (-1.0, 0.0, 0.0))
        assert eff == pytest.approx(1400.0, abs=1e-9)
        # Phase 39: 1232.3417 at 0 N, 1400.0000 at 1 N.
        assert s0 == pytest.approx(1400.0, abs=1e-3)
        assert s1 == pytest.approx(1400.0, abs=1e-3)
        # Phase 39: a jump of -1.0335e-3 (-12.6 %) between the two.
        assert abs(e0 - e1) < 1e-8

    def test_A6_asserts_the_physical_invariant(self, monkeypatch):
        """D0-1: A6 reads sigma_p,eff back at 0 N and 1 N (G5)."""
        import importlib.util
        import inspect
        root = os.path.dirname(os.path.dirname(__file__))
        monkeypatch.chdir(root)
        spec = importlib.util.spec_from_file_location(
            "run_phase8_task2_validation",
            os.path.join(os.path.dirname(__file__),
                         "run_phase8_task2_validation.py"))
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        src = inspect.getsource(mod.axis_A6_prestress_equivalence)
        assert '("0 N", (0.0, 0.0, 0.0))' in src
        assert '("1 N", (-1.0, 0.0, 0.0))' in src
        assert mod.axis_A6_prestress_equivalence() is True
