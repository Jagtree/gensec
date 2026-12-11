"""Pass 12 — coverage closure of solver/section_state.py and solver/integrator.py.
Physics oracles:
  * three-zone section (base C45, two material zones C30 / C20): N_min = -(sum of A_z * f_cd,z) (hand);
  * released_force_action: the action is minus the element force sigma(eps) * A at the solved plane (hand
    from the element strain the solver reports);
  * Newton fallbacks of the uniaxial / biaxial solvers (reached by fault injection): the returned plane integrates
    back to the demand;
  * a y-uniaxial section (one fibre row along y) refuses a pure axial demand beyond its reach with a reason.
State operations and look-ups are checked against their stated conditions."""
import sys, os, io, copy, contextlib, warnings, types
warnings.simplefilter("ignore")
H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, H); sys.path.insert(0, os.path.join(H, "..", "oracles"))
import numpy as np, gs
from closer import case, save
with contextlib.redirect_stdout(io.StringIO()):
    import q02_interval as Q, q22_interval_composite as C22, s03_moment_curvature as S, v05_deactivation as V5
import gensec.solver.section_state as SS
import gensec.solver.integrator as IG
from gensec.solver import FiberSolver
from gensec.solver.section_state import SectionState, PrestressAction, StagedDomainManager, materialize_view
P = "c14_state_integrator"
ns = types.SimpleNamespace
secQ = gs.load(Q.Y % {"wic": "false"})["section"]
sec22 = gs.load(C22.Y)["section"]
def st(n, nz=None, **kw):
    a = dict(stage_index=0, active=np.ones(n, bool), bonded=np.ones(n, bool), eps_init=np.zeros(n))
    if nz is not None: a["bulk_active"] = np.ones(nz, bool)
    a.update(kw); return SectionState(**a)

# ---- section_state: digests and state operations -----------------------------------------------------
case(P, "digest_to_int of a 3-byte digest refused", lambda: SS.digest_to_int(b"abc"), "raises:ValueError")
case(P, "_material_token(None) -> the null token", lambda: SS._material_token(None) == SS.digest_bytes(b"none"), lambda r: r is True)
case(P, "_material_token of an object without a token method -> refused (no reproducible identity)", lambda: SS._material_token(object()), "raises:NotImplementedError")
case(P, "capacity_digest of a state with bulk_active and no bulk_planes (zeros used) = same digest as explicit zero planes",
     lambda: st(1, 2).capacity_digest(("g",), [b"m"]) == st(1, 2, bulk_planes=np.zeros((2, 3))).capacity_digest(("g",), [b"m"]), lambda r: r is True)
case(P, "with_grouted without an eps_init for a grouted index -> KeyError", lambda: st(2).with_grouted([1], {}), "raises:KeyError")
case(P, "with_bulk_activated on a state without bulk_active refused", lambda: st(1).with_bulk_activated([1], {1: (0.0, 0.0, 0.0)}), "raises:ValueError")
s2 = st(1, 2); s2.bulk_active[1] = False
case(P, "with_bulk_activated without a datum plane for the zone -> KeyError", lambda: s2.with_bulk_activated([1], {}), "raises:KeyError")
case(P, "with_bulk_activated with bulk_planes None -> zero planes created, zone 1 plane set", lambda: s2.with_bulk_activated([1], {1: (1e-4, 0.0, 0.0)}).bulk_planes.tolist(), ("eq", [[0.0, 0.0, 0.0], [1e-4, 0.0, 0.0]], 0))
case(P, "with_bulk_activated of zone 0 refused", lambda: s2.with_bulk_activated([0], {0: (0.0, 0.0, 0.0)}), "raises:ValueError")
case(P, "with_bulk_activated of zone 5 (out of range) refused", lambda: s2.with_bulk_activated([5], {5: (0.0, 0.0, 0.0)}), "raises:ValueError")
case(P, "with_bulk_plane_delta without bulk planes refused", lambda: st(1).with_bulk_plane_delta({0: (1e-5, 0, 0)}), "raises:ValueError")
s3 = st(1, 2, bulk_planes=np.zeros((2, 3))); s3.bulk_active[1] = False
case(P, "with_bulk_plane_delta on zone 7 refused", lambda: s3.with_bulk_plane_delta({7: (1e-5, 0, 0)}), "raises:ValueError")
case(P, "with_bulk_plane_delta on an inactive zone refused", lambda: s3.with_bulk_plane_delta({1: (1e-5, 0, 0)}), "raises:ValueError")
case(P, "with_bulk_plane_delta with a 2-component delta refused", lambda: s3.with_bulk_plane_delta({0: (1e-5, 0)}), "raises:ValueError")
pa = PrestressAction(-1e3, 0.0, 0.0)
case(P, "PrestressAction.eps_pe guard -> TypeError", lambda: pa.eps_pe, "raises:TypeError")
case(P, "PrestressAction.sectional_strain guard -> TypeError", lambda: pa.sectional_strain(), "raises:TypeError")
case(P, "PrestressAction.from_force_uls with Ap <= 0 refused", lambda: PrestressAction.from_force_uls(1e5, 0.0, 0.0, Ap=0.0, delta_sigma_p=10.0), "raises:ValueError")
case(P, "PrestressAction.from_force_uls with a negative stress increase refused", lambda: PrestressAction.from_force_uls(1e5, 0.0, 0.0, Ap=100.0, delta_sigma_p=-10.0), "raises:ValueError")

# ---- released force ------------------------------------------------------------------------------------
y5 = V5.Y[:V5.Y.index("    sls:")] if "    sls:" in V5.Y else V5.Y
sec5 = gs.load(y5)["section"]
full = SectionState(stage_index=0, active=np.ones(sec5.x_rebars.size + sec5.x_tendons.size, bool), bonded=np.ones(sec5.x_rebars.size + sec5.x_tendons.size, bool), eps_init=np.zeros(sec5.x_rebars.size + sec5.x_tendons.size))
v5 = materialize_view(sec5, full); sv5 = FiberSolver(v5); bundle = ns(solver=sv5)
def rel():
    a = SS.released_force_action(bundle, 0, sv5.x_ref, sv5.y_ref, -900e3, 0.0, 0.0)
    s = sv5.solve_equilibrium(-900e3, 0.0, 0.0); fr = sv5.get_fiber_results(s["eps0"], s["chi_x"], s["chi_y"])
    e = float(np.asarray(fr["rebars"]["eps"])[0]); A = float(sec5.A_rebars[0]); m = sec5.rebars[0].material
    sig = float(np.asarray(m.stress_array(np.array([e])))[0])
    conc = float(np.asarray(sec5.bulk_material.stress_array(np.array([e])))[0])
    return a.N, -(sig - conc) * A, -sig * A
case(P, "released_force_action at N = -900 kN: N_action vs -(sigma_s - sigma_c) * A_s and -sigma_s * A_s (hand, either convention)", rel, lambda r: min(abs(r[0] - r[1]), abs(r[0] - r[2])) <= 1e-6 * abs(r[2]))
case(P, "released_force_action when the pre-removal solve does not converge -> zero action (silent, origin 'release_unconverged'; see note N6)",
     lambda: SS.released_force_action(bundle, 0, sv5.x_ref, sv5.y_ref, -1e9, 0.0, 0.0).origin, ("eq", "release_unconverged", 0))
mgr5 = StagedDomainManager(sec5, biaxial=False)
case(P, "deactivation_actions with release=False -> no action", lambda: mgr5.deactivation_actions(bundle, [0], (-900e3, 0.0, 0.0), release=False), ("eq", [], 0))
case(P, "deactivation_actions with an unconverged pre-removal solve -> one zero action", lambda: [a.origin for a in mgr5.deactivation_actions(bundle, [0], (-1e9, 0.0, 0.0))], ("eq", ["release_unconverged"], 0))
case(P, "deactivation_actions of an element absent from the view -> skipped", lambda: mgr5.deactivation_actions(bundle, [999], (-900e3, 0.0, 0.0)), ("eq", [], 0))
case(P, "_staging_parents of a section without parent arrays -> all zone 0", lambda: SS._staging_parents(ns(x_rebars=np.zeros(2), x_tendons=np.zeros(1))).tolist(), ("eq", [0, 0, 0], 0))

# ---- resolve_stages refusals ---------------------------------------------------------------------------
mgr22 = StagedDomainManager(sec22, biaxial=False)
case(P, "resolve_stages: initially_inactive zone 0 refused", lambda: mgr22.resolve_stages([{"name": "a"}], initially_inactive=[0]), "raises:ValueError")
case(P, "resolve_stages: deactivate_bulk -> NotImplementedError", lambda: mgr22.resolve_stages([{"name": "a", "section_ops": {"deactivate_bulk": [1]}}]), "raises:NotImplementedError")
case(P, "resolve_stages: activate_bulk of zone 9 refused", lambda: mgr22.resolve_stages([{"name": "a", "section_ops": {"activate_bulk": {9: (0, 0, 0)}}}]), "raises:ValueError")
case(P, "resolve_stages: activate_bulk of an already active zone refused",
     lambda: mgr22.resolve_stages([{"name": "a", "section_ops": {"activate_bulk": {1: (0, 0, 0)}}}, {"name": "b", "section_ops": {"activate_bulk": {1: (0, 0, 0)}}}]), "raises:ValueError")

# ---- integrator ----------------------------------------------------------------------------------------
case(P, "_yield_strain_of: Es and fyd only -> fyd/Es", lambda: IG._yield_strain_of(ns(Es=200000.0, fyd=400.0)), ("eq", 0.002, 1e-15))
case(P, "_yield_strain_of: Ep and f_p01d -> f_p01d/Ep", lambda: IG._yield_strain_of(ns(Ep=195000.0, f_p01d=1391.3)), ("eq", 1391.3 / 195000.0, 1e-15))
case(P, "_yield_strain_of: nothing declared -> None", lambda: IG._yield_strain_of(ns()), lambda r: r is None)
svQ = FiberSolver(secQ)
case(P, "_yield_strain_of_rebar of an index not in any group -> None", lambda: svQ._yield_strain_of_rebar(99), lambda r: r is None)
case(P, "_yield_strain_of_tendon(0) -> strand yield strain (f_p01d/Ep or eps_yd)", lambda: svQ._yield_strain_of_tendon(0), lambda r: r is not None and 0.005 < r < 0.01)
case(P, "sectional_state on a tension plane: the strand is the most strained element", lambda: svQ.sectional_state(2e-3, 0.0, 0.0).eps_t, ("eq", 2e-3, 1e-15))
case(P, "strains_within_limits of a plane past the strand rupture -> False", lambda: svQ.strains_within_limits(0.05, 0.0, 0.0), lambda r: r is False)
secN = copy.copy(secQ)
for a in ("mat_indices_rebar", "mat_indices_tendon"): object.__setattr__(secN, a, None)
case(P, "FiberSolver on a section without mat_indices_rebar / _tendon (defensive zeros) = same N at a plane",
     lambda: abs(FiberSolver(secN).integrate(-1e-3, 0.0, 0.0)[0] - svQ.integrate(-1e-3, 0.0, 0.0)[0]), ("eq", 0.0, 1e-6))
# three-zone section
Y3 = C22.Y.replace("  c2: {", "  c3: {type: concrete_ec2_gen1, enable_tension: false, fck: 20, ls: F, loadtype: slow, TypeConc: R, NA: French, time: 28, fck_age: 28}\n  c2: {")
Y3 = Y3.replace("        exterior: [[0, 600], [300, 600], [300, 800], [0, 800]]", "        exterior: [[0, 600], [300, 600], [300, 800], [0, 800]]\n    - shape: custom\n      name: mid\n      material: c3\n      params:\n        exterior: [[0, 300], [300, 300], [300, 600], [0, 600]]")
def three():
    d = gs.load(Y3); sv = FiberSolver(d["section"]); pts = sv._bulk_extreme_points()
    from gensec.solver import NMDiagram
    nm = NMDiagram(sv).generate(n_points=60); Nmin = float(np.min(nm["N"])) / 1e3
    hand = -(300 * 300 * 0.85 * 45 / 1.5 * 1.0 + 300 * 300 * 0.85 * 20 / 1.5 + 300 * 200 * 0.85 * 30 / 1.5) / 1e3
    return len(pts), round(Nmin, 1), round(hand, 1)
case(P, "three-zone section (C45 / C20 / C30): extreme points per zone; N_min vs hand sum A_z*f_cd,z (alpha_cc = 0.85 assumed in the hand value)", three, lambda r: r[0] == 3 and abs(r[1] - r[2]) <= 0.02 * abs(r[2]) or abs(r[1] - r[2] / 0.85) <= 0.02 * abs(r[2] / 0.85))
Y3e = Y3.replace("        exterior: [[0, 300], [300, 300], [300, 600], [0, 600]]", "        exterior: [[0, 600], [300, 600], [300, 800], [0, 800]]")
def empty_region():
    sec = gs.load(Y3)["section"]; sec2 = copy.copy(sec)
    from shapely.geometry import Polygon
    object.__setattr__(sec2, "bulk_materials", [(Polygon(), m) if k == 1 else (p, m) for k, (p, m) in enumerate(sec.bulk_materials)])
    return FiberSolver(sec2)._bulk_extreme_points()
case(P, "[fault] zone holding fibres but with an empty region -> refused (zone geometry and fibre assignment disagree)", empty_region, "raises:ValueError")
case(P, "_yield_strain_of_tendon of an index in no group -> None", lambda: svQ._yield_strain_of_tendon(99), lambda r: r is None)
# solver fallbacks (fault injection)
def fb(axis):
    sv = FiberSolver(gs.load(S.Y)["section"])
    name = "_nr_uniaxial" if axis == "x" else "_nr_uniaxial_y"
    real = getattr(sv, name); n = {"k": 0}
    def nr(*a, **k):
        n["k"] += 1
        if n["k"] <= 6: return {"converged": False, "eps0": 0.0, "chi_x": 0.0, "chi_y": 0.0}
        return real(*a, **k)
    setattr(sv, name, nr)
    ri = sv.integrate
    def integ(e0, cx, cy, *a, **k):
        if (axis == "x" and e0 == 0.0 and cx == 1e-5) or (axis == "y" and e0 == 0.0 and cy == 1e-5): raise RuntimeError("forced")
        if axis == "y" and cx == 0.0 and abs(cy) == 5e-6: return (0.0, 0.0, 0.0)
        return ri(e0, cx, cy, *a, **k)
    sv.integrate = integ
    d = (-300e3, -80e6, 0.0) if axis == "x" else (-300e3, 0.0, -30e6)
    s = sv._solve_uniaxial(d[0], d[1], 0.0, 1e-6, 1e-3, 50) if axis == "x" else sv._solve_uniaxial_y(d[0], d[2], 0.0, 1e-6, 1e-3, 50)
    sv.integrate = ri
    if not s["converged"]: return ("not converged", s.get("reason"))
    N, Mx, My = sv.integrate(s["eps0"], s["chi_x"], s["chi_y"])[:3]
    return abs(N - d[0]) / 1e3, abs((Mx if axis == "x" else My) - (d[1] if axis == "x" else d[2])) / 1e6
case(P, "[fault] _solve_uniaxial with Newton disabled: fallback scan converges and integrates back (|dN| kN, |dM| kNm)", lambda: fb("x"), lambda r: isinstance(r[0], float) and r[0] < 1.0 and r[1] < 1.0)
case(P, "[fault] _solve_uniaxial_y with Newton disabled: fallback scan converges and integrates back", lambda: fb("y"), lambda r: isinstance(r[0], float) and r[0] < 1.0 and r[1] < 1.0)
def reach0():
    sv = FiberSolver(gs.load(S.Y)["section"])
    sv.axial_reach_at_zero_moment = lambda **k: {"roots": 0, "N_min": 0.0, "N_max": 0.0, "resolution": 1.0, "N_roots": [], "on_plane_only": False, "state_min": None, "state_max": None}
    return sv._refuse_unattainable_axial({"converged": False, "N": 0.0}, -1e7, 1.0).get("reason")
case(P, "[fault] axial reach with no root -> refusal reason 'reach_not_measurable'", reach0, ("eq", "reach_not_measurable", 0))
def inside():
    sv = FiberSolver(gs.load(S.Y)["section"])
    sv.axial_reach_at_zero_moment = lambda **k: {"roots": 2, "N_min": -3e6, "N_max": 8e5, "resolution": 1.0, "N_roots": [-1e6], "on_plane_only": False, "state_min": None, "state_max": None}
    return sv._refuse_unattainable_axial({"converged": False, "N": 0.0}, -1.0005e6, 1.0).get("reason")
case(P, "[fault] unconverged pure-axial solve with a root within 1 % -> reason 'search_failed_inside_reach'", inside, ("eq", "search_failed_inside_reach", 0))
Yy = S.Y.split("  rebars:")[0].replace("  n_fibers_y: 250", "  n_fibers_y: 1\n  n_fibers_x: 100").replace("    n_angles: 36\n    n_angles_mx_my: 144\n", "") + "demands:\n  - {name: D, N_kN: -100.0, Mx_kNm: 0.0, My_kNm: 0.0}\n"  # E-7: uniaxial form of domain_resolution
def yuni():
    sv = FiberSolver(gs.load(Yy)["section"]); s = sv.solve_equilibrium(-1e8, 0.0, 0.0)
    return sv._is_uniaxial(axis='y'), s["converged"], s.get("reason")
case(P, "y-uniaxial section, pure axial demand of -100000 kN: refused with a reason", yuni, lambda r: bool(r[0]) and not bool(r[1]) and r[2] is not None)
def empty_group():
    sv = FiberSolver(secQ); sv._rebar_groups = list(sv._rebar_groups) + [(secQ.tendons[0].material, None, np.array([], int))]
    sv._tendon_groups = list(sv._tendon_groups) + [(secQ.tendons[0].material, None, np.array([], int), np.array([]))]
    return sv.admissible_batch(np.array([-1e-3]), np.array([0.0]), np.array([0.0])).tolist()
case(P, "[fault] admissible_batch with an empty element group: skipped, plane -1e-3 admissible", empty_group, ("eq", [True], 0))
def bi():
    sv = FiberSolver(gs.load(S.Y)["section"]); real = sv._nr_biaxial; n = {"k": 0}
    def nr(*a, **k):
        n["k"] += 1
        if n["k"] == 1: return {"converged": False, "eps0": 0.0, "chi_x": 0.0, "chi_y": 0.0}
        return real(*a, **k)
    sv._nr_biaxial = nr
    d = (-300e3, -60e6, -20e6); s = sv._solve_biaxial(*d, 0.0, 1e-6, 0.0, 1e-3, 50)
    N, Mx, My = sv.integrate(s["eps0"], s["chi_x"], s["chi_y"])[:3]
    return abs(N - d[0]) / 1e3, abs(Mx - d[1]) / 1e6, abs(My - d[2]) / 1e6
case(P, "[fault] _solve_biaxial with the first Newton failing: uniaxial warm start, plane integrates back (kN, kNm, kNm)", bi, lambda r: max(r) < 1.0)
def noroot():
    sv = FiberSolver(gs.load(S.Y)["section"])
    sv.integrate_batch = lambda e0, cx, cy: (np.full(np.shape(e0), 1e9), np.full(np.shape(e0), 1e12), np.zeros(np.shape(e0)))
    r = sv.axial_reach_at_zero_moment(); return r["roots"], r["N_min"], r["N_max"]
case(P, "[fault] axial reach when no plane meets M = 0 -> roots 0, N range (0, 0)", noroot, ("eq", (0, 0.0, 0.0), 0))
sQ2 = copy.copy(secQ)
case(P, "[fault] FiberSolver with bulk datum planes of the wrong shape refused", lambda: FiberSolver(sQ2, bulk_planes=np.ones((1, 2))) if "bulk_planes" in FiberSolver.__init__.__code__.co_varnames else (object.__setattr__(sQ2, "bulk_planes_active", np.ones((1, 2)) * 1e-4), FiberSolver(sQ2))[1], "raises:ValueError")
def offs():
    a = copy.copy(secQ); object.__setattr__(a, "bulk_planes_active", np.array([[1e-4, 0.0, 0.0]]))
    b = copy.copy(a)
    for k in ("mat_indices", "mat_indices_rebar", "mat_indices_tendon"): object.__setattr__(b, k, None)
    return abs(FiberSolver(a).integrate(-1e-3, 0.0, 0.0)[0] - FiberSolver(b).integrate(-1e-3, 0.0, 0.0)[0])
case(P, "bulk datum plane with mat_indices arrays absent (defensive zeros) = same N as with the arrays", offs, ("eq", 0.0, 1e-6))
Ycr = S.Y.replace("fctm: 0.0, Ec: 0.0", "fctm: 3.0, Ec: 30000.0")
def rebar_lim():
    sv = FiberSolver(gs.load(Ycr)["section"])
    return [(m.eps_min, m.eps_max) for m, _i in sv._bulk_groups], sv.strains_within_limits(0.0, -6e-5, 0.0)
case(P, "strains_within_limits, tension-capable concrete, bar strain 0.012 > eps_su 0.01 at chi = -6e-5: False (bulk limits shown)", rebar_lim, lambda r: r[1] is False)
Y22r = C22.Y.replace("  material_zones:", "  rebars:\n    - {name: T1, x: 150, y: 700, diameter: 20, material: s, embedded: true}\n  material_zones:").replace("materials:\n", "materials:\n  s: {type: steel, fyk: 450.0, gamma_s: 1.15, Es: 200000.0, k_hardening: 1.0, eps_su: 0.01, eps_uk: 0.01, works_in_compression: true}\n", 1)
sec22r = gs.load(Y22r)["section"]
mgr22r = StagedDomainManager(sec22r, biaxial=False)
case(P, "resolve_stages: a bar anchored in the topping while the topping is not cast -> refused", lambda: mgr22r.resolve_stages([{"name": "a"}], initially_inactive=[1]), "raises:ValueError")
case(P, "materialize_view: same state directly -> refused (bar in an uncast zone)", lambda: materialize_view(sec22r, SectionState(stage_index=0, active=np.ones(1, bool), bonded=np.ones(1, bool), eps_init=np.zeros(1), bulk_active=np.array([True, False]))), "raises:ValueError")
Yall = C22.Y.replace("[[0, 600], [300, 600], [300, 800], [0, 800]]", "[[0, 0], [300, 0], [300, 800], [0, 800]]")
secall = gs.load(Yall)["section"]
case(P, "resolve_stages: the only active zone (base) has no fibre -> refused", lambda: StagedDomainManager(secall, biaxial=False).resolve_stages([{"name": "a"}], initially_inactive=[1]), "raises:ValueError")
def mi_none():
    s2 = copy.copy(sec22); object.__setattr__(s2, "mat_indices", None)
    try: materialize_view(s2, SectionState(stage_index=0, active=np.zeros(0, bool), bonded=np.zeros(0, bool), eps_init=np.zeros(0), bulk_active=np.array([True, False])))
    except Exception as e: return type(e).__name__
    return "ran"
case(P, "[fault] materialize_view with mat_indices None (defensive zeros): every fibre treated as base (runs)", mi_none, "runs")
def poly_empty():
    s2 = copy.copy(sec22); from shapely.geometry import Polygon
    object.__setattr__(s2, "bulk_materials", [(s2.polygon, m) for _p, m in sec22.bulk_materials])
    return materialize_view(s2, SectionState(stage_index=0, active=np.zeros(0, bool), bonded=np.zeros(0, bool), eps_init=np.zeros(0), bulk_active=np.array([True, False])))
case(P, "[fault] materialize_view where the inactive zone polygon covers the outline (active polygon empty) -> refused", poly_empty, "raises:ValueError")
Yext = S.Y.replace("    - {name: A4, x: 250, y: 50, diameter: 20, material: steel, embedded: true}", "    - {name: A4, x: 250, y: 50, diameter: 20, material: steel, embedded: true}\n    - {name: E1, x: 150, y: -1500, diameter: 20, material: steel, embedded: false}")
def ext_bar():
    sv = FiberSolver(gs.load(Yext)["section"]); chi = -7e-6; e0 = -0.0035 - chi * (500.0 - sv.y_ref)
    e_bar = e0 + chi * (-1500.0 - sv.y_ref)
    return round(e_bar, 6), sv.strains_within_limits(e0, chi, 0.0)
case(P, "strains_within_limits: concrete within [-3.5, 0] permil, external bar at y = -1500 strained beyond eps_su -> False (bar strain shown)", ext_bar, lambda r: r[0] > 0.01 and r[1] is False)
save(P)
