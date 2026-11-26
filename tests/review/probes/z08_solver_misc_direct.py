"""Direct calls of the remaining solver branches (library level), each with its expected value.
(1) FiberSolver.sectional_state on a section whose most strained tension element is a tendon; element_limit_groups;
    require_equilibrium on a demand beyond the axial reach (must raise, not return).
(2) DomainChecker on a 2-D domain: is_inside, the 2-D ray metric with degenerate inputs, eta_path_norm_beta with a
    zero-length increment (must equal eta_norm_beta of the point), eta metrics of a NaN point.
(3) ConcavityReport message / as_dict ; closed-form transfer result properties (P0, P_after, loss_fraction).
(4) PrestressLedger: items(), record_state, assert_single_side on the resolved ledger of the interval case.
(5) AnalysisEngine.compute_eta with a zero increment ; ConstructionTimeline.cast_events on the composite case."""
import sys, os, warnings, io, contextlib
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs
with contextlib.redirect_stdout(io.StringIO()):
    import v16_exports as V, x01_uncalled_physics as X1, y07_true_uniaxial as Y7, q02_interval as Q, p30_two_stage_composite as P30, x07_sequential_loss_options as X7, y09_timeline_rest as Y9
from gensec.solver import FiberSolver, NMDiagram, VerificationEngine
from gensec.solver.analysis import AnalysisEngine
from gensec.solver import prestress_transfer as PT
def T(f, *a, **k):
    try: return f(*a, **k)
    except BaseException as e: return f"{type(e).__name__}: {' '.join(str(e).split())[:130]}"
if __name__ == "__main__":
    secT = gs.load(X1.YT)["section"]; svT = FiberSolver(secT)
    s = svT.solve_equilibrium(300e3, 0.0, 0.0)
    st = T(svT.sectional_state, s["eps0"], s["chi_x"], s["chi_y"])
    print("(1) sectional_state (strand-only tie under +300 kN, plane eps0 = %.4e):" % s["eps0"], st, "| hand: eps_t = eps0 (section strain at the tendon); yield strain of the strand = f_p0.1d/E_p = 1391.3/195000 = 7.135e-3")
    print("    element_limit_groups:", T(lambda: [(g[0], np.atleast_1d(g[1]).tolist(), g[2], g[3]) for g in svT.element_limit_groups()]), "| declared: strand eps_ud = 0.9*0.035 = 0.0315 minus prestrain 0.006 on the section strain?")
    sv = FiberSolver(gs.load(V.Y)["section"])
    print("    require_equilibrium beyond the axial reach:", T(sv.require_equilibrium, -5000e3, 0.0, 0.0) if hasattr(sv, "require_equilibrium") else "no such method")
    r = T(sv.require_equilibrium, -800e3, -150e6, 0.0); print("    require_equilibrium inside:", r if isinstance(r, str) else {k: r[k] for k in ("converged",)})
    sec, sv1, eng, mr = Y7.case_rc(); dom = eng.domain
    print(f"(2) 2-D domain: is_inside(-800, -0.8 M_Rd) {T(dom.is_inside, -800e3, -0.8*mr)} | is_inside(-800, -1.2 M_Rd) {T(dom.is_inside, -800e3, -1.2*mr)} | eta_norm_ray {T(dom.eta_norm_ray, -800e3, -0.8*mr) if hasattr(dom, 'eta_norm_ray') else None}")
    print(f"    eta_path_norm_beta zero increment: {T(dom.eta_path_norm_beta, -800e3, -0.5*mr, 0.0, -800e3, -0.5*mr, 0.0)} | eta_norm_beta of the point: {T(dom.eta_norm_beta, -800e3, -0.5*mr)}")
    print(f"    NaN point: eta_norm {T(dom.eta_norm, float('nan'), 0.0)} | eta_norm_beta {T(dom.eta_norm_beta, float('nan'), 0.0)} | is_inside {T(dom.is_inside, float('nan'), 0.0)}")
    rep = NMDiagram(sv).measure_concavity('x'); print("(3) concavity message:", T(rep.message) if callable(getattr(rep, "message", None)) else getattr(rep, "message", None), "| as_dict keys:", list(T(rep.as_dict).keys()) if not isinstance(T(rep.as_dict), str) else T(rep.as_dict))
    es = T(PT.sequential_posttension_loss, X7.Ec, X7.Es, X7.Ep, Ac=X7.A, Sc=0.0, Ic=X7.I, tendons=X7.T)
    if isinstance(es, str): print("    elastic_shortening_loss:", es)
    else: print("    sequential result keys:", list(es.keys()) if isinstance(es, dict) else type(es).__name__)
    tr = T(PT.solve_pretension_transfer, gs.load(X1.YT)["section"])
    print("    transfer result:", type(tr).__name__, "| P0", T(lambda: tr.P0), "(hand 195000*0.006*1000 = 1.17e6 N) | P_after", T(lambda: round(tr.P_after, 1)), "| loss_fraction", T(lambda: np.round(tr.loss_fraction, 5).tolist()), "(hand 1 - sigma_p/1170)")
    e1 = T(PT.elastic_shortening_loss, X7.Ec, X7.Ep, X7.A, X7.I, 1500.0, -400.0, 1300.0)
    n = X7.Ep / X7.Ec; k = n * 1500.0 / X7.A * (1 + 400.0 ** 2 * X7.A / X7.I)
    print("    elastic_shortening_loss (single tendon):", e1, "| hand sigma_p0*k/(1+k) with k = n*Ap/Ac*(1 + e^2*Ac/Ic) = %.4f -> loss %.3f MPa ; with (n-1): %.3f MPa" % (k, 1300 * k / (1 + k), 1300 * ((n - 1) / n * k) / (1 + (n - 1) / n * k)))
    tl, res = Y9.resolve(gs.load(Q.Y % {"wic": "false"})); led = res.ledger
    items = T(lambda: list(led.items())); print("(4) ledger.items():", len(items) if not isinstance(items, str) else items, "entries; sample:", items[:3] if not isinstance(items, str) else "")
    print("    assert_single_side:", T(led.assert_single_side) if hasattr(led, "assert_single_side") else "no method", "| steps", T(lambda: list(led.steps())), "| tendons", T(lambda: list(led.tendons())))
    eng2 = AnalysisEngine(sv)
    print("(5) compute_eta with zero increment (demand = base):", T(eng2.compute_eta, -800e3, 0.0, 0.0, base_N=-800e3))
    tl2, res2 = Y9.resolve(gs.load(P30.Y)); print("    cast_events:", T(lambda: [(i, getattr(ev, "kind", None)) for i, ev in tl2.cast_events()]))
