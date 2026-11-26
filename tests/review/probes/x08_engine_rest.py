"""Remaining never-executed engine paths.
(1) AnalysisEngine.analyze on a section with a bonded tendon: the components (bulk, bars, tendon) must add up to the demand;
    tendon force by hand from its strain: (eps_pe + eps_section)*Ep*Ap minus the displaced concrete if embedded.
(2) AnalysisEngine.compute_eta (ray bisection on equilibrium feasibility) against the reviewer's contour:
    section of v16 at N = -800 kN, My = 0: M_Rd = -314.0 kNm -> demand -250 kNm: eta(M ray from the axial point) = 0.796;
    proportional ray from the origin: eta_ray of the 3-D hull = 0.8306-type values are different metrics -> the ray from
    base (N, 0, 0) is used here so that the reference is the contour.
(3) FiberSolver.strains_within_limits with a tendon: plane that puts the tendon beyond eps_ud must be refused.
(4) Line section (all fibres at one x: n_fibers_x = 1 is 'isotropic', so a custom strip 1 mm wide is used) is not built here;
    pure axial demand beyond the axial reach on the 2-D section: refusal with a reason."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs, v16_exports as V, x01_uncalled_physics as X1
from gensec.solver import FiberSolver
from gensec.solver.analysis import AnalysisEngine
if __name__ == "__main__":
    secT = gs.load(X1.YT)["section"]; svT = FiberSolver(secT)
    try:
        eng = AnalysisEngine(svT)
    except TypeError:
        eng = AnalysisEngine(secT)
    ar = eng.analyze(-500e3, -20e6, 0.0)
    comps = ar.get("components", [])
    print("(1) analyze keys:", [k for k in ar if k != "components"])
    tot = np.zeros(3)
    for c in comps:
        n, mx, my = c.get("N", c.get("N_kN", 0.0)), c.get("Mx", c.get("Mx_kNm", 0.0)), c.get("My", c.get("My_kNm", 0.0)); tot += [n, mx, my]
        print("    ", {k: (round(v, 4) if isinstance(v, float) else v) for k, v in c.items() if k not in ("strands", "layers", "bars")}, "| sub:", [k for k in c if k in ("strands", "layers", "bars")])
        for s in c.get("strands", [])[:2]: print("        strand:", {k: (round(v, 6) if isinstance(v, float) else v) for k, v in s.items()})
    print("    sum of components:", np.round(tot, 4), "| demand (-500 kN, -20 kNm, 0)")
    e0, cx = ar.get("eps0"), ar.get("chi_x")
    if e0 is not None:
        eps_t = 0.006 + e0 + cx * (150 - 150); sc = -17.0 * (1 - (1 - min(1, (e0) / -2e-3)) ** 2)
        print(f"    hand tendon: strain {eps_t:.6e} -> sigma {195000*eps_t:.2f} MPa, net of concrete {195000*eps_t - sc:.2f} MPa, force {(195000*eps_t - sc)*1000/1e3:.2f} kN")
    ok1 = svT.strains_within_limits(-5e-4, 0.0, 0.0); ok2 = svT.strains_within_limits(0.03, 0.0, 0.0)
    print(f"(3) strains_within_limits with tendon: plane -0.5 permil -> {ok1}; plane +30 permil (tendon at 36 permil > eps_ud 31.5) -> {ok2}")
    sec = gs.load(V.Y)["section"]; sv = FiberSolver(sec)
    try: eng2 = AnalysisEngine(sv)
    except TypeError: eng2 = AnalysisEngine(sec)
    for M in (-250e6, -330e6):
        r = eng2.compute_eta(-800e3, M, 0.0, base_N=-800e3)
        print(f"(2) compute_eta, demand (-800, {M/1e6:.0f}) from base (-800, 0): {({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()})} | hand {abs(M)/314.0e6:.4f}")
    r = eng2.compute_eta(-800e3, -250e6, 0.0)
    print("    from the origin:", {k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()})
    for N in (-3400e3, 900e3):
        s = sv.solve_equilibrium(N, 0.0, 0.0)
        print(f"(4) pure axial N = {N/1e3:.0f} kN (reach -3272.0 .. +819.5): converged {s['converged']} | reason {s.get('reason')} | {str(s.get('refusal'))[:160]}")
