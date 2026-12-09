"""Phase 41 -- consolidation before main advances.

One class per item of the brief (M-5 ... M-10).  Each test is the probe
that showed the item's state before the phase, run on the corrected
tree.  Cases are the audit copies in ``tests/data/audit02`` and the
distributed examples.
"""
import copy
import glob
import os

import pytest
import yaml

from gensec.io_yaml import load_yaml

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(_ROOT, "tests", "data", "audit02")
EXAMPLES = sorted(glob.glob(os.path.join(_ROOT, "examples", "*.yaml")))


def _case(name):
    with open(os.path.join(DATA, name), encoding="utf-8") as f:
        return yaml.safe_load(f)


def _load(doc, tmp_path, name="case.yaml"):
    p = tmp_path / name
    p.write_text(yaml.safe_dump(doc, sort_keys=False), encoding="utf-8")
    return load_yaml(str(p))


# ----------------------------------------------------------------------
#  M-5 -- material keys go through _refuse_unknown_keys
# ----------------------------------------------------------------------

class TestM5UnknownMaterialKeys:
    """Until Phase 41 a misspelt material key loaded in silence:
    ``compression_pivt`` beside ``compression_pivot`` under ``code:
    custom``, ``eps_su_`` on a steel (probe ``m5_probe.py``, PRE:
    LOADED, LOADED)."""

    @staticmethod
    def _custom(extra_c=None, extra_s=None):
        doc = _case("D1_plastic_rho4.yaml")
        doc["code"] = "custom"
        c = doc["section"]["bulk_material"]
        doc["materials"][c]["compression_pivot"] = "none"
        doc["materials"][c].update(extra_c or {})
        s = [k for k, v in doc["materials"].items()
             if v["type"] == "steel"][0]
        doc["materials"][s].update(extra_s or {})
        return doc

    def test_the_declared_document_loads(self, tmp_path):
        _load(self._custom(), tmp_path)

    def test_a_misspelt_pivot_beside_the_right_one_is_refused(
            self, tmp_path):
        doc = self._custom(extra_c={"compression_pivt": "none"})
        with pytest.raises(ValueError) as ei:
            _load(doc, tmp_path)
        msg = str(ei.value)
        assert "unknown key(s) ['compression_pivt']" in msg
        assert "of type 'concrete_ec2_gen1_custom'" in msg
        assert "'compression_pivot'" in msg          # the valid set

    def test_a_misspelt_pivot_alone_names_the_misspelling(self, tmp_path):
        doc = self._custom()
        c = doc["section"]["bulk_material"]
        del doc["materials"][c]["compression_pivot"]
        doc["materials"][c]["compression_pivt"] = "none"
        with pytest.raises(ValueError,
                           match=r"unknown key\(s\) \['compression_pivt'\]"):
            _load(doc, tmp_path)

    def test_a_steel_typo_is_refused(self, tmp_path):
        doc = self._custom(extra_s={"eps_su_": 0.05})
        with pytest.raises(ValueError,
                           match=r"material 's' of type 'steel': unknown "
                                 r"key\(s\) \['eps_su_'\]"):
            _load(doc, tmp_path)

    def test_a_clause_named_key_keeps_its_own_refusal(self, tmp_path):
        doc = self._custom(extra_c={"alpha_cc": 0.85})
        with pytest.raises(ValueError) as ei:
            _load(doc, tmp_path)
        assert "names a clause" in str(ei.value)
        assert "unknown key" not in str(ei.value)

    @pytest.mark.parametrize("mtype, key", [
        ("concrete_ec2_gen1", "fck_agee"),
        ("prestressing_steel_ec2", "diagramm"),
    ])
    def test_the_module_routes_refuse_too(self, tmp_path, mtype, key):
        for path in EXAMPLES:
            with open(path, encoding="utf-8") as f:
                doc = yaml.safe_load(f)
            if any(v.get("type") == mtype
                   for v in doc.get("materials", {}).values()):
                break
        name = [k for k, v in doc["materials"].items()
                if v["type"] == mtype][0]
        doc["materials"][name][key] = 1
        with pytest.raises(ValueError,
                           match=rf"unknown key\(s\) \['{key}'\]"):
            _load(doc, tmp_path)

    def test_every_distributed_example_still_loads(self):
        assert len(EXAMPLES) == 26
        for p in EXAMPLES:
            load_yaml(p)


# ----------------------------------------------------------------------
#  M-6 -- coverage of D-1 on every distributed example
# ----------------------------------------------------------------------

#: The audit02 documents that load as domains (F1 and F1b with their
#: double-counted action are refused by F-1 and have a _domain copy).
AUDIT_DOMAINS = ["F1_domain", "F1b_domain", "F2_example_prestress_copy",
                 "C2_rect_h12.5", "D1_plastic_rho4", "D1_hardening_rho4",
                 "D2_brittle_tension"]


def _api_section(bridge=False):
    """Materials built in Python, no code stamp.  With *bridge* the
    concrete comes from the EN 1992-1-1 bridge and carries ``ec2``: the
    case 2c9c21f fixed (the pivot lookup read the bridge as a code
    declaration, got UNDECLARED and refused every such section)."""
    import numpy as np
    from gensec.geometry import RebarLayer, RectSection
    from gensec.materials import Concrete, Steel, concrete_from_class
    if bridge:
        c = concrete_from_class("C30/37", ls="F", loadtype="slow",
                                TypeConc="R", NA="French", time=28,
                                enable_tension=False, fck_age=28)
    else:
        c = Concrete(fck=30.0, gamma_c=1.5,
                     long_term_reduction_factor=0.85, n_parabola=2.0,
                     eps_c2=-0.002, eps_cu2=-0.0035, fct=0.0, Ec=0.0)
    s = Steel(fyk=450.0, gamma_s=1.15, Es=200000.0, k_hardening=1.0,
              eps_su=0.01, works_in_compression=True, eps_uk=0.01)
    As = np.pi / 4 * 20 ** 2
    rb = [RebarLayer(y=45, x=45, As=As, material=s, embedded=True),
          RebarLayer(y=45, x=255, As=As, material=s, embedded=True),
          RebarLayer(y=455, x=45, As=As, material=s, embedded=True),
          RebarLayer(y=455, x=255, As=As, material=s, embedded=True)]
    return RectSection(B=300, H=500, bulk_material=c, rebars=rb,
                       n_fibers_y=30, n_fibers_x=15)


def _d1_cases():
    out = [(os.path.basename(p)[:-5], p) for p in EXAMPLES]
    out += [("audit02/" + a, os.path.join(DATA, a + ".yaml"))
            for a in AUDIT_DOMAINS]
    out.append(("api/rect_no_code", None))
    out.append(("api/rect_bridge_no_code", "bridge"))
    return out


_D1_CACHE = {}


def _d1(case):
    """Domains of one case, built once: uniaxial x and y (200 points,
    with the planes), biaxial (36 angles x 200 points -- the uniaxial
    resolution; at the default 80 per angle example_aci318 sits 1.26 %
    inside its uniaxial Mx,min, which is resolution, C-2, Phase 3)."""
    if case in _D1_CACHE:
        return _D1_CACHE[case]
    from gensec.solver.capacity import NMDiagram
    from gensec.solver.integrator import FiberSolver
    path = dict(_d1_cases())[case]
    if path in (None, "bridge"):
        sec = _api_section(bridge=path == "bridge")
    else:
        sec = load_yaml(path)["section"]
    sv = FiberSolver(sec)
    # Phase 45 N-3: the invariants are of the integrated planes, so the
    # nominal generator, asked for by name; under a code reducing at the
    # capacity NMDiagram returns the factored and cut domain (and under
    # one whose slots give no value, example_aci318, refuses).
    nm = NMDiagram(sv, capacity_format=False)
    uni = {d: nm.generate(n_points=200, direction=d) for d in ("x", "y")}
    bx = nm.generate_biaxial(n_angles=36, n_points_per_angle=200)
    _D1_CACHE.clear()                 # one case at a time in memory
    _D1_CACHE[case] = (sec, sv, uni, bx)
    return _D1_CACHE[case]


_D1_IDS = [c for c, _p in _d1_cases()]


class TestM6D1Coverage:
    """Ledger 40 s8: three corrections of D-1 were found only by
    measuring domains (2c9c21f, 0511e4a, 4204778).  These are the three
    invariants that found them, on every distributed example, on the
    audit cases and on a section built through the API, judged by an
    oracle that shares no code with the kernel's admissibility
    (tests/_phase41_oracles.py)."""

    @pytest.mark.parametrize("case", _D1_IDS)
    def test_every_hull_vertex_is_an_admissible_state(self, case):
        import numpy as np
        from scipy.spatial import ConvexHull
        from tests._phase41_oracles import admissible
        sec, sv, uni, _bx = _d1(case)
        for d, dom in uni.items():
            v = ConvexHull(np.column_stack([dom["N_kN"],
                                            dom["M_kNm"]])).vertices
            chi = dom["chi"][v]
            cx, cy = (chi, 0.0 * chi) if d == "x" else (0.0 * chi, chi)
            ok = admissible(sec, sv.x_ref, sv.y_ref, dom["eps0"][v], cx, cy)
            assert ok.all(), (d, int((~ok).sum()), len(v))

    @pytest.mark.parametrize("case", _D1_IDS)
    def test_the_biaxial_domain_contains_the_uniaxial_extremes(self, case):
        """The biaxial sweep holds the uniaxial plane families, so each
        of its six extremes reaches the uniaxial one (1 %).  Containment,
        not equality: the largest tension of a section whose tendons
        sit at different prestrains is a tilted plane, and a biaxial
        tilt can exceed it (measured: example_composite_losses N_max
        3401 kN biaxial, 3313 / 2738 kN uniaxial x / y)."""
        _sec, _sv, uni, bx = _d1(case)
        ux, uy = uni["x"], uni["y"]
        pairs = {
            "Mx,max": (bx["Mx"].max(), ux["M"].max()),
            "Mx,min": (-bx["Mx"].min(), -ux["M"].min()),
            "My,max": (bx["My"].max(), uy["M"].max()),
            "My,min": (-bx["My"].min(), -uy["M"].min()),
            "N,min": (-bx["N"].min(), -min(ux["N"].min(), uy["N"].min())),
            "N,max": (bx["N"].max(), max(ux["N"].max(), uy["N"].max())),
        }
        for what, (b, u) in pairs.items():
            assert b >= 0.99 * u - 1e-6 * abs(u) - 1.0, (what, b, u)

    @pytest.mark.parametrize("case", _D1_IDS)
    def test_the_unloaded_section_is_in_its_domain(self, case):
        """When the zero-strain plane is admissible, its resultant (the
        prestress alone, or zero) is a state the section carries; and
        when the unloaded equilibrium is admissible, (0, 0, 0) is."""
        import numpy as np
        from tests._phase41_oracles import admissible, inside
        sec, sv, uni, bx = _d1(case)
        P = {d: np.column_stack([u["N_kN"], u["M_kNm"]])
             for d, u in uni.items()}
        B = np.column_stack([bx["N_kN"], bx["Mx_kNm"], bx["My_kNm"]])
        checked = 0
        if admissible(sec, sv.x_ref, sv.y_ref, 0.0, 0.0, 0.0)[0]:
            N0, Mx0, My0 = (float(a[0]) / s for a, s in zip(
                sv.integrate_batch(np.zeros(1), np.zeros(1), np.zeros(1)),
                (1e3, 1e6, 1e6)))
            assert inside(P["x"], (N0, Mx0)), (N0, Mx0)
            assert inside(P["y"], (N0, My0)), (N0, My0)
            assert inside(B, (N0, Mx0, My0))
            checked += 1
        sol = sv.solve_equilibrium(0.0, 0.0, 0.0)
        if sol["converged"] and admissible(
                sec, sv.x_ref, sv.y_ref, sol["eps0"], sol["chi_x"],
                sol["chi_y"])[0]:
            assert inside(P["x"], (0.0, 0.0))
            assert inside(P["y"], (0.0, 0.0))
            assert inside(B, (0.0, 0.0, 0.0))
            checked += 1
        # Measured on all 35 cases (Phase 41): both states admissible.
        assert checked == 2


# ----------------------------------------------------------------------
#  M-10 -- alpha_cc of the French annex: value and source in the report
# ----------------------------------------------------------------------

class TestM10AlphaCcProvenance:
    """B-1 took alpha_cc = 1.0 for NA French from a secondary source
    (SCIA, verified after delivery: ledger 40 s8).  Phase 41: the source
    is declared secondary with its page, travels with the material and
    is printed in the report of every run (PRE: the report printed
    f_cd only)."""

    def test_the_source_is_declared_secondary_with_its_page(self):
        from gensec.materials.ec2_properties import _ANNEXES
        for k in ("alpha_cc", "alpha_ct"):
            v, src = _ANNEXES["French"][k]
            assert v == 1.0
            assert src.startswith("SECONDARY SOURCE")
            assert "annex text itself was not read" in src
        assert "p. 63, PDF p. 67" in _ANNEXES["French"]["alpha_cc"][1]

    def test_the_material_carries_value_and_source(self):
        sec = load_yaml(os.path.join(_ROOT, "examples",
                                     "biaxial_column.yaml"))["section"]
        fs = sec.bulk_material.factor_sources
        assert fs["alpha_cc"][0] == 1.0
        assert fs["alpha_cc"][1].startswith("SECONDARY SOURCE")
        assert fs["k_t"] == (1.0, "strength determined at 28 days: "
                                  "§3.1.2(4) does not apply")

    def test_the_run_report_prints_it(self, tmp_path):
        import subprocess
        import sys
        env = dict(os.environ, MPLBACKEND="Agg",
                   PYTHONPATH=os.path.join(_ROOT, "src"),
                   PYTHONIOENCODING="utf-8")
        p = subprocess.run(
            [sys.executable, "-c",
             "from gensec.io_yaml import load_yaml\n"
             "from gensec.output.report import print_section_info\n"
             "import sys\n"
             "print_section_info(load_yaml(sys.argv[1])['section'])",
             os.path.join(_ROOT, "examples", "biaxial_column.yaml")],
            capture_output=True, text=True, encoding="utf-8", env=env,
            timeout=600)
        assert p.returncode == 0, p.stderr
        assert "alpha_cc = 1.000  [source: SECONDARY SOURCE" in p.stdout
        assert "k_t = 1.000  [source: strength determined at 28 days" \
            in p.stdout

    def test_a_material_without_sources_prints_none(self, capsys):
        from gensec.output.report import _print_factor_sources
        from gensec.materials import Concrete
        _print_factor_sources(Concrete(
            fck=30.0, gamma_c=1.5, long_term_reduction_factor=0.85,
            n_parabola=2.0, eps_c2=-0.002, eps_cu2=-0.0035, fct=0.0,
            Ec=0.0))
        assert capsys.readouterr().out == ""


# ----------------------------------------------------------------------
#  M-8 -- time of measure_concavity, same report bit for bit
# ----------------------------------------------------------------------

class TestM8ConcavityTime:
    """Measured PRE: 87 % of measure_concavity is the integration of the
    dense cloud (10.0 of 11.5 s, 1500 fibres), not _hull_M_at (0.64 s).
    Both are now done differently and must give the same report."""

    def test_the_vector_hull_lookup_is_the_scalar_one(self):
        import numpy as np
        from scipy.spatial import ConvexHull
        from gensec.solver.convexity import _hull_M_at, _hull_M_at_many
        rng = np.random.default_rng(41)
        P = rng.normal(size=(400, 2)) * (3e6, 2e8)
        simp = ConvexHull(P).simplices
        Nq = np.linspace(P[:, 0].min() - 1, P[:, 0].max() + 1, 157)
        his, los = _hull_M_at_many(P, simp, Nq)
        for q, h, lo in zip(Nq, his, los):
            assert (h, lo) == _hull_M_at(P, simp, q)
            assert type(h) is type(_hull_M_at(P, simp, q)[0])

    def test_the_report_is_bit_identical_to_the_serial_path(self,
                                                             monkeypatch):
        import dataclasses
        import pickle
        import numpy as np
        from gensec.solver import capacity, convexity
        from gensec.solver.capacity import NMDiagram
        from gensec.solver.integrator import FiberSolver
        sec = load_yaml(os.path.join(DATA, "D2_brittle_tension.yaml"))[
            "section"]
        nm = NMDiagram(FiberSolver(sec))
        new = nm.measure_concavity("x")
        assert new.flagged and new.zones            # a case with content

        def scalar_many(P, simp, Nqs):
            out = [convexity._hull_M_at(P, simp, q) for q in Nqs]
            return [o[0] for o in out], [o[1] for o in out]

        monkeypatch.setattr(capacity, "_integrate_chunked_parallel",
                            lambda sv, e, cx, cy: capacity._integrate_chunked(
                                sv, e, cx, cy))
        monkeypatch.setattr(convexity, "_hull_M_at_many", scalar_many)
        old = nm.measure_concavity("x")
        assert (pickle.dumps(dataclasses.asdict(new))
                == pickle.dumps(dataclasses.asdict(old)))


# ----------------------------------------------------------------------
#  M-7 -- robustness of the D-2 verdict (attained_moment vs an oracle)
# ----------------------------------------------------------------------

def _verdict(nm, r, d, Nq, M):
    from gensec.solver.check import VerificationEngine
    eng = VerificationEngine({"N": r["N"], "M": r["M"], "direction": d},
                             nm, {"eta_norm": True, "eta_norm_ray": True},
                             n_points=200)
    return eng.check_demand({"name": "q", "N": float(Nq),
                             "Mx": M if d == "x" else 0.0,
                             "My": M if d == "y" else 0.0})


class TestM7AttainedVerdict:
    """The M-7 battery (ledger 41 s7): 35 cases x 2 directions x 2 sides
    x 20 levels of N, attained_moment against the enumeration oracle
    (tests/_phase41_oracles.py) and the D-2 verdict on demands 2 %
    inside the oracle.  These are its worst cases, re-run."""

    def test_composite_losses_row_for_row(self):
        # The case of the pivot-A finding (7952130): the hull was below
        # the attained moment by up to 18 %.  Battery: method/oracle in
        # [0.99662, 1.00263], every demand at 0.98 x oracle verified.
        import numpy as np
        from scipy.spatial import ConvexHull
        from gensec.solver.capacity import NMDiagram
        from gensec.solver.convexity import ATTAINED_MARGIN_FRAC, _hull_M_at
        from gensec.solver.integrator import FiberSolver
        from tests._phase41_oracles import attained_oracle_both
        sec = load_yaml(dict(_d1_cases())["example_composite_losses"])[
            "section"]
        sv = FiberSolver(sec)
        nm = NMDiagram(sv)
        r = nm.generate(n_points=200, direction="x")
        P = np.column_stack([r["N"], r["M"]])
        simp = ConvexHull(P).simplices
        M_ref = float(np.abs(r["M"]).max())
        lv = np.linspace(r["N"].min(), r["N"].max(), 22)[1:-1]
        orc = attained_oracle_both(sec, sv, "x", lv)
        for side in (1, -1):
            for Nq, o in zip(lv, orc[side]):
                a = nm.attained_moment(float(Nq), "x", side)
                assert a is not None and np.isfinite(o)
                assert 0.995 <= a / o <= 1.005, (side, Nq, a, o)
                hi, lo = _hull_M_at(P, simp, Nq)
                h = hi if side > 0 else -lo
                # Measured (ledger 41 s7): the hull is below the attained
                # moment by at most 2.47 kNm = 6.2e-4 M_ref (side +1,
                # N = -16261 kN, 200 points; 0.9995 at 800) and 0.27 kNm
                # at N_min on side -1 -- within the verdict's own margin.
                assert h >= a - ATTAINED_MARGIN_FRAC * M_ref, (side, Nq, h, a)
                M = side * (o - 0.02 * abs(o))
                assert _verdict(nm, r, "x", Nq, M)["verified"], (side, Nq)

    def test_brittle_gap_is_the_fibre_mesh(self, tmp_path):
        # The only demands the battery declared NOT verified by the D-2
        # verdict: D2_brittle_tension N-My at N = -40.71 kN, oracle
        # 19.885, method 19.269 kNm.  The oracle's extra moment is on
        # the teeth N(eps0) makes when one fibre row cracks (fct, then
        # 0): measured, mesh 10 / 5 / 2.5 mm, method 19.269 / 19.309 /
        # 19.325, oracle 19.960 / 19.677 / 19.456 -- the method
        # converges, the oracle comes down to it.  At mesh 5 the demand
        # 2 % inside the oracle is verified.
        from gensec.solver.capacity import NMDiagram
        from gensec.solver.integrator import FiberSolver
        from tests._phase41_oracles import attained_oracle
        Nq = -40706.039849844296
        gap = {}
        for mesh in (10, 5):
            doc = _case("D2_brittle_tension.yaml")
            doc["section"]["mesh_size"] = mesh
            sec = _load(doc, tmp_path, f"m{mesh}.yaml")["section"]
            sv = FiberSolver(sec)
            nm = NMDiagram(sv)
            a = nm.attained_moment(Nq, "y", 1)
            o = float(attained_oracle(sec, sv, "y", 1, [Nq])[0])
            gap[mesh] = 1.0 - a / o
        assert gap[10] > 0.03                  # the battery's case
        assert gap[5] < 0.6 * gap[10]          # shrinks with the mesh
        r = nm.generate(n_points=200, direction="y")
        # Phase 42 (W-2): until Phase 42 DomainChecker checked a demand on
        # an N-My domain at (N, Mx) = (N, 0), so this assertion passed with
        # My never seen.  Checked at (N, My), measured: the demand (0.98 x
        # oracle = 19.283 kNm) lies outside the hull of generate, whose
        # largest My near N is 19.216 kNm -- the known under-sampling of
        # the brittle branch (ledger 41 s11.1), conservative.  So it is
        # not verified, and is outside rather than in a filled concavity.
        res = _verdict(nm, r, "y", Nq, o - 0.02 * abs(o))
        assert res["inside"] is False and res["verified"] is False
        assert "convexity_verdict" not in res
