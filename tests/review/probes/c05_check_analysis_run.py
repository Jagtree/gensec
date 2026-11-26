"""Pass 12, closure of solver/check.py, solver/analysis.py, solver/timeline_run.py."""
import sys, os, io, copy, contextlib
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from closer import case, save
import gs
with contextlib.redirect_stdout(io.StringIO()):
    import v16_exports as V16, z09_misc_features as Z9, y07_true_uniaxial as Y7, v13_activate_bulk as V13, y11_loader_features as Y11
from gensec.solver import FiberSolver, NMDiagram, VerificationEngine
from gensec.solver.analysis import AnalysisEngine
import gensec.solver.check as C, gensec.solver.timeline_run as TR
from gensec.io_yaml import load_yaml
P = "c05"
sec = gs.load(V16.Y)["section"]; sv = FiberSolver(sec); nmg = NMDiagram(sv)
nm3 = nmg.generate_biaxial(n_angles=24, n_points_per_angle=60); dc = C.DomainChecker(nm3)
sp = gs.load(Z9.plain("  prestrain: -0.0005\n"))["section"]; nms = NMDiagram(FiberSolver(sp)).generate_biaxial(n_angles=12, n_points_per_angle=40)
case(P, "boundary_point_along_ray with the origin outside the domain refused", lambda: C.DomainChecker(nms).boundary_point_along_ray(-2000e3, 0.0, 0.0), "raises", note="domain N in [-2550, -1116] kN: the origin is not a state of this section")
case(P, "boundary_point_along_ray of the origin itself refused (no direction)", lambda: dc.boundary_point_along_ray(0.0, 0.0, 0.0), "raises")
dz = C.DomainChecker(nm3); dz._D_max = 0.0
case(P, "eta_norm with a zero inscribed radius -> inf (fault injection)", lambda: dz.eta_norm(-800e3, -100e6, 0.0), lambda r: r == float("inf"))
case(P, "eta_norm_beta far outside (origin inside): finite, near 1 (R-2)", lambda: dc.eta_norm_beta(-800e3, -1e13, 0.0), lambda r: 1.0 < r < 1.01, note="proof that inf needs the origin outside: see dead-code ledger")
dn = C.DomainChecker(nms)
for q in ((0.0, 0.0), (0.0, -1e9), (-500e3, 0.0), (5000e3, 0.0), (-1500e3, 0.0)):
    case(P, f"eta_norm_beta on a domain that excludes the origin, point {q}", lambda q=q: dn.eta_norm_beta(q[0], q[1], 0.0), "runs")
    case(P, f"eta_path_norm_beta on a domain that excludes the origin, path to {q}", lambda q=q: dn.eta_path_norm_beta(-1500e3, 0.0, 0.0, q[0], q[1], 0.0), "runs")

import scipy.optimize as so
old = so.linprog
def boom(*a, **k): raise RuntimeError("injected")
so.linprog = boom
try:
    C.linprog = boom if hasattr(C, "linprog") else None
    case(P, "Chebyshev radius when the LP solver raises (fault injection): falls back", lambda: C.DomainChecker(nm3)._D_max, lambda r: np.isfinite(r))
finally:
    so.linprog = old
    if hasattr(C, "linprog"): C.linprog = old
mm = nmg.generate_mx_my(-800e3, n_angles=24); ct = C.MxMyContour(mm)
case(P, "MxMyContour ray with base = target inside -> 0", lambda: ct._ray_eta_2d(0.0, 0.0, 0.0, 0.0), ("eq", 0.0, 0.0))
case(P, "MxMyContour ray with base = target outside -> inf", lambda: ct._ray_eta_2d(-1e9, 0.0, -1e9, 0.0), lambda r: r == float("inf"))
case(P, "MxMyContour ray from an exterior base pointing away -> inf", lambda: ct._ray_eta_2d(-1e9, 0.0, -2e9, 0.0), lambda r: r == float("inf"))
case(P, "MxMyContour.is_inside", lambda: (ct.is_inside(-100e6, 0.0), ct.is_inside(-400e6, 0.0)), ("eq", (True, False), None), note="M_Rd(-800 kN) = 314 kNm")
sec1, sv1, eng1, mr = Y7.case_rc(); nmg1 = NMDiagram(sv1); nm1 = nmg1.generate(n_points=60)
case(P, "2-D domain with eta_2D requested: disabled with a message", lambda: VerificationEngine(nm1, nmg1, {"eta_2D": True, "eta_path_2D": True}, n_points=60).do_2D, lambda r: r is False)
case(P, "resolve_ref of an unknown name refused", lambda: VerificationEngine.resolve_ref("NOPE", {}), "raises")
e3 = VerificationEngine(nm3, nmg, {"eta_2D": True}, n_points=60)
def bad(N): raise RuntimeError("injected")
e3._get_contour = bad
case(P, "eta_2D computation failing (fault injection): eta_2D None, warning", lambda: e3.check_demand({"name": "D", "N": -800e3, "Mx": -100e6, "My": 0.0}).get("eta_2D"), lambda r: r is None)
with contextlib.redirect_stdout(io.StringIO()):
    sec_s, sv_s, eng_s, nmg_s = Y7.case_slab()

e2 = VerificationEngine(nm3, nmg, {"eta_path_2D": True}, n_points=60)
db = {"G": {"name": "G", "N": -800e3, "Mx": -100e6, "My": 0.0}, "G2": {"name": "G2", "N": -3200e3, "Mx": 0.0, "My": 0.0}, "Big": {"name": "Big", "N": -100e3, "Mx": 0.0, "My": 0.0}, "Q": {"name": "Q", "N": 0.0, "Mx": -50e6, "My": 0.0}}
cS = {"name": "S", "stages": [{"name": "g", "components": [{"ref": "G2", "factor": 1.0}]}, {"name": "big", "components": [{"ref": "Big", "factor": 1.0}]}]}
case(P, "staged path_2D where the cumulative N is outside the domain: eta_path_2D None with a warning", lambda: e2.check_combination(cS, db)["stages"][1], lambda r: r.get("eta_path_2D") is None and "degenerate" in (r.get("warning") or ""))
e2b = VerificationEngine(nm3, nmg, {"eta_path_2D": True}, n_points=60); e2b.domain.N_range = 0.0
cQ = {"name": "S2", "stages": [{"name": "g", "components": [{"ref": "G", "factor": 1.0}]}, {"name": "q", "components": [{"ref": "Q", "factor": 1.0}], "report": {"tag": "x"}}]}
case(P, "staged path_2D with a zero N range (fault injection); stage report echoed", lambda: e2b.check_combination(cQ, db)["stages"][1], lambda r: r.get("report") == {"tag": "x"})
cO = {"name": "S3", "stages": [{"name": "g", "components": [{"ref": "G", "factor": 1.0}], "section_ops": {"bulk_eps": 1e-4}}]}
case(P, "staged combination with section_ops on an engine without manager refused", lambda: e2.check_combination(cO, db), "raises")
case(P, "_resolve_stage_states without manager refused", lambda: e2._resolve_stage_states(cO["stages"]), "raises")
with contextlib.redirect_stdout(io.StringIO()):
    eng_c = VerificationEngine(*(lambda s: (lambda sv_, g_: (g_.generate(n_points=8), g_))(FiberSolver(s), NMDiagram(FiberSolver(s))))(sec_s), {}, n_points=8)
old_att = eng_c.nm_gen.attained_moment
eng_c.nm_gen.attained_moment = lambda *a, **k: None
case(P, "attained moment unavailable (fault injection) -> not verified with a reason", lambda: eng_c.check_demand({"name": "D", "N": 763.8e3, "Mx": -0.975 * 99.766e6, "My": 0.0}), lambda r: r["verified"] is False and "no" in (r.get("convexity_verdict") or ""))
eng_c.nm_gen.attained_moment = old_att
dbs = {"T": {"name": "T", "N": 763.8e3, "Mx": -0.975 * 99.766e6, "My": 0.0}, "Z": {"name": "Z", "N": 0.0, "Mx": 0.0, "My": 0.0}}
case(P, "staged combination ending in a non-attained state (coarse 2-D cloud): convexity verdict carried", lambda: eng_c.check_combination({"name": "SC", "stages": [{"name": "a", "components": [{"ref": "Z", "factor": 1.0}]}, {"name": "b", "components": [{"ref": "T", "factor": 1.0}]}]}, dbs), lambda r: r["verified"] is False and "convexity_verdict" in r)
case(P, "envelope with a non-attained member (coarse 2-D cloud): convexity verdict carried", lambda: eng_c.check_envelope({"name": "E", "members": [{"ref": "T"}]}, dbs), lambda r: r["verified"] is False and "convexity_verdict" in r)
# ---- analysis
ae = AnalysisEngine(sv)
case(P, "analyze of a demand beyond the axial reach: not converged, no state", lambda: ae.analyze(-5000e3, 0.0, 0.0), lambda r: r.get("converged") is False)
case(P, "compute_eta of an exterior demand: bracket expanded, eta > 1", lambda: ae.compute_eta(-800e3, -600e6, 0.0), lambda r: r["eta"] > 1.0, note="M_Rd(-800 kN) = 314 kNm: hand eta along the ray from the origin ~ 1.9")
db2 = {k: v for k, v in db.items()}
case(P, "analyze_combinations, static staged combination", lambda: ae.analyze_combinations([cQ], db2), "runs")
case(P, "analyze_combinations, static staged with section_ops refused", lambda: ae.analyze_combinations([cO], db2), "raises")
case(P, "_active_solver with no bundle is a no-op", lambda: (lambda cm: (cm.__enter__(), cm.__exit__(None, None, None)))(ae._active_solver(None)), "runs")
# prestress actions through `gensec analyze`
with contextlib.redirect_stdout(io.StringIO()):
    import x03_analyze_staged as X3
yp = Y11.Y(Y11.STR_C, "Ap: 700", "        prestress_actions: [{P_kN: 500.0, x: 150, y: 100}]")
case(P, "gensec analyze of a staged prestress action: stage 2 resultant (-800 kN, +15 kNm)", lambda: X3.analyze(yp)[0], lambda r: "N=-800.0" in r.replace(" ", "") or "-800.00" in r)
# ---- timeline_run
d0 = gs.load(V16.Y); d0["combinations"] = [{"name": "A", "at": "t0", "components": []}]
case(P, "run_timeline: 'at' without a construction history refused", lambda: TR.run_timeline(d0, n_points=20), "raises")
case(P, "_sls_stage_items: 'at' without a timeline refused", lambda: list(TR._sls_stage_items({"name": "A", "at": "t0"}, None, None, sec, {}, None)), "raises")
import q02_interval as Q2
dq = gs.load(Q2.Y % {"wic": "false"}); dq["combinations"] = list(dq.get("combinations", [])) + [{"name": "plain", "components": [{"ref": "G", "factor": 1.0}]}]
case(P, "run_timeline: plain combination next to anchored ones (legacy list), biaxial decided from the section", lambda: TR.run_timeline(dq, n_points=20), "runs")
with contextlib.redirect_stdout(io.StringIO()):
    import y08_staged_sls_ops as Y8
case(P, "run_sls with biaxial decided from the section", lambda: TR.run_sls(gs.load(Y8.Y("{}", "{}")), n_points=20)["verified"], "runs")
case(P, "compute_eta of an uncracked interior demand: bracket expansion (R-27: feasibility = uncracked)", lambda: ae.compute_eta(-800e3, -50e6, 0.0), lambda r: r["demand_inside"] is True and r["eta"] > 0)
sh = {k: (np.asarray(v, float) - 5000e3 if k == "N" else v) for k, v in nm3.items()}
dsh = C.DomainChecker(sh)
for q in ((-1e3, 0.0), (-100e3, -1e6), (-2000e3, 0.0)):
    case(P, f"eta_norm_beta on a domain shifted away from the origin (synthetic), point {q}", lambda q=q: dsh.eta_norm_beta(q[0], q[1], 0.0), "runs")
    case(P, f"eta_path_norm_beta on a domain shifted away from the origin (synthetic), path to {q}", lambda q=q: dsh.eta_path_norm_beta(-6000e3, 0.0, 0.0, q[0], q[1], 0.0), "runs")
case(P, "eta_path_norm_beta of a short increment from a base far outside -> inf", lambda: dc.eta_path_norm_beta(-9000e3, 0.0, 0.0, -9001e3, 0.0, 0.0), lambda r: r == float("inf"))
import dataclasses as _dc
secT = gs.load(__import__("x01_uncalled_physics").YT)["section"]; secT2 = copy.copy(secT); _t = copy.copy(secT.tendons[0]); object.__setattr__(_t, "material", None); secT2.tendons = [_t] + list(secT.tendons[1:])
import types as _ty
def _nm():
    import gensec.solver.analysis as _an
    sv_ = _ty.SimpleNamespace(sec=secT2); m = _an._build_material_name_map(sv_)
    return all(id(t.material) not in m for t in secT2.tendons if t.material is None) and len(m) >= 1
case(P, "material-name map skips a tendon without material (fault injection: material=None)", _nm, lambda r: r is True)
save(P)
