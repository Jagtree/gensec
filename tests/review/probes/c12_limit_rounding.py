"""R-55 evidence: admissibility tolerance vs constitutive cut-off at the element strain limit.

`FiberSolver.admissible_batch` accepts an element strain up to eps_max*(1 + ADMISSIBILITY_REL) + 1e-15
(ADMISSIBILITY_REL = 1e-9); the steel / strand laws return sigma = 0 for eps > eps_su strictly.  The pivot templates
of `generate_biaxial` place elements exactly AT their limit; floating rounding puts some just above it, so the plane
is kept and the element is integrated as ruptured (sigma = 0).

Measured here, on the cloud generate_biaxial integrates (captured at `_integrate_chunked`):
  1. per section, the number of kept planes with an element strain > eps_max (strictly) and the cloud points
     that are exactly (0, 0, 0);
  2. the over-prestressed 300x300 (strand at y = 40, eps_pe = 0.006): direct equilibrium at (0, 0, 0) is not
     admissible (concrete strain -1.3 at the solved plane) — the section is crushed by its own prestress — yet
     `gensec run` verifies the zero demand (inside, eta_norm 1.0, eta_norm_beta 0.0);
  3. the same with the strand stress evaluated at min(eps, eps_max) (reviewer's correction, applied on a copy of the
     material): the zero points disappear and the zero demand is no longer verified."""
import sys, os, io, copy, contextlib, warnings
warnings.simplefilter("ignore")
H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, H); sys.path.insert(0, os.path.join(H, "..", "oracles"))
import numpy as np, gs
import gensec.solver.capacity as CP
from gensec.solver import FiberSolver, NMDiagram
with contextlib.redirect_stdout(io.StringIO()):
    import q02_interval as Q, s03_moment_curvature as S, v16_exports as V
def cloud(sec):
    cap = {}
    o = CP._integrate_chunked
    def w(sv, e0, cx, cy):
        r = o(sv, e0, cx, cy); cap["x"] = (e0.copy(), cx.copy(), cy.copy(), r); return r
    CP._integrate_chunked = w
    try:
        sv = FiberSolver(sec); NMDiagram(sv).generate_biaxial(n_angles=36, n_points_per_angle=40)
    finally:
        CP._integrate_chunked = o
    return sv, cap["x"]
def over_limit(sv, e0, cx, cy):
    bad = np.zeros(e0.size, bool)
    if sv.sec.x_rebars.size:
        er = e0[:, None] + cx[:, None] * sv._ly_rebar[None, :] - cy[:, None] * sv._lx_rebar[None, :]
        for m, _b, idx in sv._rebar_groups:
            bad |= (er[:, idx] > float(m.eps_max)).any(axis=1)
    if sv._has_tendons:
        et = np.asarray(sv._tendon_section_strain(e0, cx, cy), float)
        if et.ndim == 1: et = et.reshape(e0.size, -1)
        for m, _b, idx, ei in sv._tendon_groups:
            bad |= ((et[:, idx] + np.asarray(ei)[None, :]) > float(m.eps_max)).any(axis=1)
    return bad
Yover = (Q.Y % {"wic": "false"}).replace("{name: P1, y: 150, x: 150, Ap: 1000, material: strand, eps_pe: 0.0,",
                                        "{name: P1, y: 40, x: 150, Ap: 1000, material: strand, eps_pe: 0.006,")
Yover = Yover[:Yover.index("construction_history:")]
Ycentric = (Q.Y % {"wic": "false"}).replace("eps_pe: 0.0,", "eps_pe: 0.006,"); Ycentric = Ycentric[:Ycentric.index("construction_history:")]
print("1. kept planes with an element above its limit, and exact-zero cloud points")
for lab, y in (("s03 RC 300x500, 4 phi 20", S.Y), ("v16 reinforced", V.Y), ("300x300 centric strand eps_pe 0.006", Ycentric), ("300x300 strand at y = 40, eps_pe 0.006", Yover)):
    with contextlib.redirect_stdout(io.StringIO()):
        sec = gs.load(y)["section"]
    sv, (e0, cx, cy, (N, Mx, My)) = cloud(sec)
    bad = over_limit(sv, e0, cx, cy)
    zero = (np.abs(N) < 1e-6) & (np.abs(Mx) < 1e-6) & (np.abs(My) < 1e-6)
    from scipy.spatial import ConvexHull
    Pn = np.column_stack([N / 1e3, Mx / 1e6, My / 1e6]); h = ConvexHull(Pn[~bad])
    out = (Pn[bad] @ h.equations[:, :3].T + h.equations[:, 3]).max(axis=1) if bad.any() else np.zeros(0)
    print(f"   {lab:42s}: planes {e0.size:6d} | element above eps_max: {int(bad.sum()):5d} | exact (0,0,0) points: {int(zero.sum()):4d} | of those planes, outside the hull of the others: {int((out > 1e-6).sum())} (max {out.max() if out.size else 0:.3g} kN/kNm)")
print("2. over-prestressed section, demands (N kN, Mx kNm)")
dem = [(0, 0), (-200, 0), (-200, -50), (-200, 50)]
yd = Yover.replace("  - {name: G, N_kN: -1.0, Mx_kNm: 0.0, My_kNm: 0.0}", "\n".join(f"  - {{name: D{i}, N_kN: {n}, Mx_kNm: {m}, My_kNm: 0.0}}" for i, (n, m) in enumerate(dem)))
with contextlib.redirect_stdout(io.StringIO()):
    res, ctx = gs.verify(yd, n_points=40)
sv = ctx["nm_gen"].solver
for i, (n, m) in enumerate(dem):
    s = sv.solve_equilibrium(n * 1e3, m * 1e6, 0.0)
    feas = bool(s["converged"]) and bool(sv.admissible_batch(s["eps0"], s["chi_x"], s["chi_y"])[0])
    r = res[f"D{i}"]
    print(f"   ({n:5d}, {m:4d}): GenSec inside {r['inside']}, verified {r['verified']}, eta_norm {r['eta_norm']}, eta_norm_beta {r['eta_norm_beta']} | direct solve admissible: {feas}")
print("3. same section, strand law evaluated at min(eps, eps_max) (reviewer's correction on a copy)")
with contextlib.redirect_stdout(io.StringIO()):
    d = gs.load(yd)
sec = d["section"]; t = sec.tendons[0]; m0 = t.material
class Clamp(type(m0)):
    pass
mc = copy.copy(m0); mc.__class__ = Clamp
lim = float(m0.eps_max)
Clamp.stress_array = lambda self, e: type(m0).stress_array(self, np.minimum(np.asarray(e, float), lim))
Clamp.stress = lambda self, e: type(m0).stress(self, min(float(e), lim))
object.__setattr__(t, "material", mc)
sv2, (e0, cx, cy, (N, Mx, My)) = cloud(sec)
zero = (np.abs(N) < 1e-6) & (np.abs(Mx) < 1e-6) & (np.abs(My) < 1e-6)
from gensec.solver.check import DomainChecker
dc2 = DomainChecker({"N": N, "Mx": Mx, "My": My})
print(f"   exact (0,0,0) points: {int(zero.sum())} | origin inside the corrected hull: {dc2.is_inside(0.0, 0.0, 0.0) if hasattr(dc2, 'is_inside') else dc2.eta_norm(0.0, 0.0, 0.0)}")
