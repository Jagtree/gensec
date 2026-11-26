"""Remaining FiberSolver / NMDiagram entry points against references.
Section: 300x500, fcd = 17, 4 phi 20 at y = 50 (s03).  Bars embedded.
(1) jacobian: central finite differences of the solver's own integrate (consistency) and, in the linear range of
    a hand-computable state, d N/d eps0 = sum of tangent stiffness.
(2) axial_reach_at_zero_moment: by statics the section can hold M = 0 with N between
    N_c = -(17*(150000-1256.6) + 1256.6*391.3) = -3020.3 kN (uniform -2 permil: steel at min(fyd, 400) = 391.3) -- but M = 0
    about the geometric centre requires a strain gradient because the steel is eccentric; reviewer's solver below finds the
    admissible N range at M = 0 by scanning planes.
(3) sectional_state: fields against the reviewer's integration of the same plane.
(4) solve_equilibrium for a pure My demand on the section rotated by 90 degrees = pure Mx on the original.
(5) slice_mx_my_at_N, eta_demand against the biaxial reference radius (section of s12)."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs, s03_moment_curvature as S
from gensec.solver import FiberSolver, NMDiagram
sec = gs.load(S.Y)["section"]; sv = FiberSolver(sec)
# (1)
e0, chi = 1.765948e-4, -5.254279e-6
J = np.asarray(sv.jacobian(e0, chi, 0.0)); h = 1e-9
fd = np.zeros((3, 3))
for j, d in enumerate(np.eye(3)):
    hp = h if j == 0 else 1e-11
    p = np.array(sv.integrate(e0 + d[0] * hp, chi + d[1] * hp, d[2] * hp)[:3], float); m = np.array(sv.integrate(e0 - d[0] * hp, chi - d[1] * hp, -d[2] * hp)[:3], float)
    fd[:, j] = (p - m) / (2 * hp)
print("(1) jacobian vs central differences, max relative difference:", float(np.max(np.abs(J[:2, :2] - fd[:2, :2]) / np.abs(fd[:2, :2]))))
Jl = np.asarray(sv.jacobian(-1e-6, 0.0, 0.0))
Et = 2 * 17 / 0.002     # tangent of the parabola at zero strain
print(f"    dN/deps0 at -1e-6 uniform: {Jl[0,0]:.5e} | hand Et*(A - As) + Es*As = {Et*(150000-S.As) + 200000*S.As:.5e}")
# (2)
try:
    r = sv.axial_reach_at_zero_moment()
    print("(2) axial_reach_at_zero_moment:", r if not isinstance(r, dict) else {k: (round(float(v) / 1e3, 1) if isinstance(v, (int, float, np.floating)) else v) for k, v in r.items()})
except Exception as e:
    print("(2) error:", type(e).__name__, str(e)[:300])
ys = S.ys
best = [0, 0]
for chi_ in np.linspace(-3e-5, 3e-5, 1201):
    for e_ in np.linspace(-4e-3, 1.2e-2, 1601):
        n, m, es, et = S.NM(e_, chi_)
        eb = e_ + chi_ * (0 - 250.0)
        if min(et, eb) < -0.0035 or abs(es) > 0.01: continue
        if abs(m) < 0.4e6:
            best = [min(best[0], n), max(best[1], n)]
print(f"    reference N range with |M| < 0.4 kNm (plane scan): [{best[0]/1e3:.1f}, {best[1]/1e3:.1f}] kN")
# (3)
st = sv.sectional_state(e0, chi, 0.0)
print("(3) sectional_state:", type(st).__name__, str(st)[:900])
r = S.NM(e0, chi); print(f"    reference: N {r[0]/1e3:.2f} kN, M {r[1]/1e6:.2f} kNm, eps_s {r[2]*1e3:.4f} permil (yield 1.9565), eps_c,top {r[3]*1e3:.4f} permil")

# (4) pure My on the section rotated by 90 degrees
YR = S.Y.replace("  B: 300\n  H: 500\n", "  B: 500\n  H: 300\n").replace("n_fibers_y: 250", "n_fibers_y: 60\n  n_fibers_x: 250")
for a_, b_ in (("x: 50,  y: 50", "x: 50,  y: 50"), ("x: 117, y: 50", "x: 50,  y: 117"), ("x: 183, y: 50", "x: 50,  y: 183"), ("x: 250, y: 50", "x: 50,  y: 250")):
    YR = YR.replace(a_, b_)
try:
    sr = FiberSolver(gs.load(YR)["section"])
    a0 = sv.solve_equilibrium(-200e3, -150e6, 0.0)
    cand = [sr.solve_equilibrium(-200e3, 0.0, m) for m in (-150e6, 150e6)]
    print(f"(4) upright Mx = -150: eps0 {a0['eps0']:.6e} chi_x {a0['chi_x']:.6e} | rotated, My = -150 / +150: " + " / ".join(f"conv {c['converged']} eps0 {c['eps0']:.6e} chi_y {c['chi_y']:.6e} chi_x {c['chi_x']:.1e}" for c in cand))
except Exception as e:
    print("(4) error:", type(e).__name__, str(e)[:300])
