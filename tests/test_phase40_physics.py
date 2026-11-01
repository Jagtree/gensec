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


# ---------------------------------------------------------------------
# D-1 + F-4b — admissible states only on the hull; pivot C from the code
# ---------------------------------------------------------------------

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
_PROBES = os.path.join(_ROOT, "audit", "20261031", "audit", "probes")


def _probe(name, *args):
    """Run an audit probe on this tree; return its stdout."""
    import subprocess
    import sys
    env = dict(os.environ, PYTHONPATH=os.path.join(_ROOT, "src"),
               MPLBACKEND="Agg", PYTHONIOENCODING="utf-8")
    out = subprocess.run([sys.executable, os.path.join(_PROBES, name),
                          *args], capture_output=True, text=True,
                         encoding="utf-8", env=env, cwd=_ROOT,
                         timeout=1200)
    assert out.returncode == 0, out.stderr[-2000:]
    return out.stdout


class TestD1AdmissibleHull:
    """AUD-D-1: Phase 39 had 25 / 9 / 27 inadmissible hull vertices and
    a radial excess of +0.739 / +0.638 / +2.276 % on these three."""

    def test_the_audit_probe_finds_no_inadmissible_vertex(self):
        out = _probe("pD_admiss.py", DATA, "D1_plastic_rho4.yaml",
                     "D1_hardening_rho4.yaml", "C2_rect_h12.5.yaml")
        heads = [l for l in out.splitlines() if l.startswith("== ")]
        assert len(heads) == 3
        for h in heads:
            assert "inadmissible(own-limit)=0 " in h, h
            assert "pivotC-violating=0 " in h, h
            assert h.endswith("of which inadmissible=0"), h
        worst = [l for l in out.splitlines()
                 if "worst radial excess of reported hull" in l]
        assert len(worst) == 3
        assert all("= +0.000%" in l for l in worst), worst

    def test_N_Rd_min_is_the_admissible_one(self):
        """Hardening steel: N_Rd,min was -4804.12 kN against the
        admissible -4796.04 (+0.17 %)."""
        from gensec.solver.capacity import NMDiagram
        from gensec.solver.integrator import FiberSolver
        sec = load_yaml(os.path.join(DATA, "D1_hardening_rho4.yaml"))[
            "section"]
        r = NMDiagram(FiberSolver(sec)).generate(n_points=400)
        assert r["N_kN"].min() == pytest.approx(-4796.06, abs=0.01)

    @pytest.mark.parametrize("case", ["F1_domain.yaml", "F1b_domain.yaml"])
    def test_no_crushed_concrete_nor_compressed_strand_on_the_hull(
            self, case):
        """AUD-F-4: a vertex at N = -1391 kN had the bottom concrete at
        -15.08 permil and the strand at -1391 MPa (F1); F1b had edges
        at -3.6 .. -3.76 permil."""
        out = _probe("pF_hullvertex.py", os.path.join(DATA, case))
        rows = [l.split() for l in out.splitlines()[2:] if l.strip()]
        assert rows
        for _n, _m, eb, et, _ep, sp in rows:
            assert float(eb.rstrip("‰")) >= -3.5 - 1e-6, rows
            assert float(et.rstrip("‰")) >= -3.5 - 1e-6, rows
            assert float(sp) >= 0.0, rows


class TestD1PivotIsTheCodes:
    """D0-2 part 2: the compression shape constraint is a statement of
    the code; under 'custom' it is declared."""

    def _custom(self, tmp_path, pivot=None, code="custom"):
        doc = _case("D1_plastic_rho4.yaml")
        doc["code"] = code
        if pivot is not None:
            doc["materials"]["c"]["compression_pivot"] = pivot
        return _load(doc, tmp_path)

    def test_EC2_states_pivot_C_on_its_own_law(self):
        from gensec.materials.codes import compression_pivot_of
        sec = load_yaml(os.path.join(DATA, "D1_plastic_rho4.yaml"))[
            "section"]
        rule, why = compression_pivot_of(sec.bulk_material)
        assert (rule.eps_c, rule.eps_cu) == (-0.002, -0.0035)
        assert "6.1(5)" in why

    def test_ACI_states_none(self):
        from gensec.materials.codes import compression_pivot_of
        sec = load_yaml(os.path.join(_ROOT, "examples",
                                     "example_aci318.yaml"))["section"]
        rule, why = compression_pivot_of(sec.bulk_material)
        assert rule is None and "states no compression pivot" in why

    def test_custom_without_a_declaration_is_refused(self, tmp_path):
        with pytest.raises(Exception) as ei:
            self._custom(tmp_path)
        assert "compression_pivot" in str(ei.value)
        assert "code: custom" in str(ei.value)

    def test_the_key_is_refused_under_a_code(self, tmp_path):
        with pytest.raises(ValueError) as ei:
            self._custom(tmp_path, pivot="none", code="ec2")
        msg = str(ei.value)
        assert "'compression_pivot' = 'none'" in msg
        assert "stated by the code" in msg

    def test_a_malformed_declaration_is_refused(self, tmp_path):
        with pytest.raises(ValueError, match="eps_cu <= eps_c < 0"):
            self._custom(tmp_path, pivot={"eps_c": -0.002, "eps_cu": 0.0})

    def test_declaring_the_EC2_values_gives_the_EC2_planes(self, tmp_path):
        import numpy as np
        from gensec.solver.capacity import NMDiagram
        from gensec.solver.integrator import FiberSolver
        ec2 = load_yaml(os.path.join(DATA, "D1_plastic_rho4.yaml"))[
            "section"]
        cus = self._custom(tmp_path, pivot={"eps_c": -0.002,
                                            "eps_cu": -0.0035})["section"]
        a = NMDiagram(FiberSolver(ec2))._ultimate_strain_configs_1d("x", 200)
        b = NMDiagram(FiberSolver(cus))._ultimate_strain_configs_1d("x", 200)
        assert np.array_equal(a[0], b[0]) and np.array_equal(a[1], b[1])

    def test_declaring_none_keeps_only_the_law_limits(self, tmp_path):
        from gensec.solver.capacity import NMDiagram
        from gensec.solver.integrator import FiberSolver
        d = self._custom(tmp_path, pivot="none")
        nm = NMDiagram(FiberSolver(d["section"]))
        assert nm._pivots == {}
        assert "states no compression pivot" in nm.compression_rules[0][1]


class TestR6CrushingEdgePerZone:
    """Residue R-6: the sweep pivoted on the primary bulk law only, so a
    zone with a larger ultimate strain (a confined core, a Mander law)
    never reached its own limit."""

    @staticmethod
    def _doc(eps_cu_top):
        conc = {"type": "concrete_ec2_gen1_custom", "fck": 30.0,
                "gamma_c": 1.5, "long_term_reduction_factor": 0.85,
                "n_parabola": 2.0, "eps_c2": -0.002, "fct": 0.0,
                "Ec": 0.0, "compression_pivot": "none"}
        return {
            "code": "custom",
            "materials": {
                "c_base": dict(conc, eps_cu2=-0.0035),
                "c_top": dict(conc, eps_cu2=eps_cu_top),
                "s": {"type": "steel", "fyk": 450.0, "gamma_s": 1.15,
                      "Es": 200000.0, "k_hardening": 1.0, "eps_su": 0.05,
                      "works_in_compression": True},
            },
            "section": {
                "shape": "rect", "params": {"B": 300, "H": 500},
                "bulk_material": "c_base", "mesh_size": 10,
                "material_zones": [{
                    "shape": "custom", "name": "top", "material": "c_top",
                    "params": {"exterior": [[0, 300], [300, 300],
                                            [300, 500], [0, 500]]}}],
                "rebars": [{"x": 150, "y": 50, "As": 1500.0,
                            "material": "s"}],
            },
        }

    def _reach(self, eps_cu_top, tmp_path):
        import numpy as np
        from gensec.solver.capacity import NMDiagram
        from gensec.solver.integrator import FiberSolver
        sec = _load(self._doc(eps_cu_top), tmp_path)["section"]
        sv = FiberSolver(sec)
        nm = NMDiagram(sv)
        e0, chi = nm._ultimate_strain_configs_1d("x", 200)
        top = e0 + chi * (sec.bbox[3] - sv.y_ref)
        M = nm.generate(n_points=200)["M_kNm"]
        return float(top.min()), float(np.abs(M).max())

    def test_the_zone_reaches_its_own_ultimate_strain(self, tmp_path):
        reach10, m10 = self._reach(-0.010, tmp_path)
        reach35, m35 = self._reach(-0.0035, tmp_path)
        assert reach10 == pytest.approx(-0.010, abs=1e-9)
        assert reach35 == pytest.approx(-0.0035, abs=1e-9)
        assert m10 > m35


# ---------------------------------------------------------------------
# D-2 (b) — measured concavity; demands in the filled-in region
# ---------------------------------------------------------------------

def _uniaxial(case, n_points):
    from gensec.solver.capacity import NMDiagram
    from gensec.solver.check import VerificationEngine
    from gensec.solver.integrator import FiberSolver
    sec = load_yaml(os.path.join(DATA, case))["section"]
    nm = NMDiagram(FiberSolver(sec))
    r = nm.generate(n_points=n_points, direction="x")
    eng = VerificationEngine(r, nm, {"eta_norm": True,
                                     "eta_norm_ray": True},
                             n_points=n_points)
    return nm, r, eng


def _hull_M(r, Nq_kN):
    import numpy as np
    from scipy.spatial import ConvexHull
    P = np.column_stack([r["N_kN"], r["M_kNm"]])
    best = None
    for a, b in ConvexHull(P).simplices:
        (n1, m1), (n2, m2) = P[a], P[b]
        if (n1 - Nq_kN) * (n2 - Nq_kN) <= 0 and n1 != n2:
            m = m1 + (Nq_kN - n1) / (n2 - n1) * (m2 - m1)
            best = m if best is None else max(best, m)
    return best


class TestD2MeasuredConcavity:
    """AUD-D-2 (b), decision D0-3: measured, flagged with its size, and
    the points the hull fills in not verified.  Phase 39: a demand at
    0.98 x hull at N = 50 kN was 'inside' and 'verified' (+43 % over the
    attainable moment)."""

    @pytest.fixture(scope="class")
    def brittle(self):
        return _uniaxial("D2_brittle_tension.yaml", 800)

    def test_the_brittle_section_is_reported_non_convex(self, brittle):
        nm, _r, _e = brittle
        rep = nm.measure_concavity("x")
        assert rep.flagged
        assert rep.max_excess_frac == pytest.approx(0.1588, abs=0.002)
        msg = rep.message()
        assert msg.startswith("domain not convex: overestimate up to ")
        assert "at N = " in msg and "are not verified" in msg

    def test_a_convex_section_is_not(self):
        from gensec.solver.convexity import FLAG_FRAC
        nm, _r, _e = _uniaxial("D1_plastic_rho4.yaml", 200)
        rep = nm.measure_concavity("x")
        assert not rep.flagged
        assert rep.max_excess_frac < FLAG_FRAC

    def test_the_point_in_the_filled_zone_is_not_verified(self, brittle):
        _nm, r, eng = brittle
        hm = _hull_M(r, 50.0)
        assert hm == pytest.approx(39.931, abs=1e-3)
        res = eng.check_demand({"name": "d", "N": 50e3,
                                "Mx": 0.98 * hm * 1e6, "My": 0.0})
        assert res["inside"] is True
        assert res["verified"] is False
        v = res["convexity_verdict"]
        assert "domain not convex at N = 50.000 kN" in v
        assert "the largest moment an admissible state attains" in v

    def test_a_point_the_section_carries_is_verified(self, brittle):
        _nm, r, eng = brittle
        hm = _hull_M(r, 200.0)
        res = eng.check_demand({"name": "d", "N": 200e3,
                                "Mx": 0.98 * hm * 1e6, "My": 0.0})
        assert res["verified"] is True
        assert "convexity_verdict" not in res

    def test_an_envelope_member_in_the_filled_zone_fails_it(self, brittle):
        _nm, r, eng = brittle
        hm = _hull_M(r, 50.0)
        env = eng.check_envelope(
            {"name": "e", "members": [
                {"name": "m", "N_kN": 50.0, "Mx_kNm": 0.98 * hm,
                 "My_kNm": 0.0}]}, {})
        assert env["verified"] is False
        assert env["convexity_verdict"][0].startswith("m: not verified")

    def test_a_convex_domain_near_its_boundary_is_untouched(self):
        _nm, r, eng = _uniaxial("D1_plastic_rho4.yaml", 200)
        for Nq in (-3000.0, -1000.0, 0.0, 1000.0):
            hm = _hull_M(r, Nq)
            res = eng.check_demand({"name": "d", "N": Nq * 1e3,
                                    "Mx": 0.995 * hm * 1e6, "My": 0.0})
            assert "convexity_verdict" not in res, (Nq, res)
