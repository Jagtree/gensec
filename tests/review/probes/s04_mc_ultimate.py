"""Ultimate point and ductility of the moment-curvature curve (section of s03) against the
reviewer's integration.  Ultimate = first of: concrete extreme fibre at -3.5 permil, steel at 10 permil."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs, s03_moment_curvature as S
from scipy.optimize import brentq
res0, ctx = gs.verify(S.Y, n_points=60); nmg = ctx["nm_gen"]
for N in (0.0, -300e3, -600e3, -1200e3):
    mc = nmg.generate_moment_curvature(N)
    chi = np.asarray(mc["chi"]); M = np.asarray(mc["M"]); neg = chi < 0
    d = max(abs(abs(M[i]) - abs(S.ref_M(chi[i], N)[1])) / abs(S.ref_M(chi[i], N)[1]) for i in np.where(neg)[0][::16] if abs(chi[i]) > 2e-6)
    f = lambda c: min(S.ref_M(c, N)[3] + 0.0035, 0.01 - S.ref_M(c, N)[2])     # >0 while admissible
    cu = brentq(f, -6e-5, -1e-6); ru = S.ref_M(cu, N)
    cy = brentq(lambda c: S.ref_M(c, N)[2] - S.fyd / S.Es, cu, -1e-7) if S.ref_M(cu, N)[2] > S.fyd / S.Es else float("nan")
    print(f"N = {N/1e3:6.0f} kN | curve vs reference (sagging branch): max diff {d:.1e} | sweep ends at chi = {abs(chi.min()):.3e}"
          f" | reference ultimate chi = {abs(cu):.3e} (M = {abs(ru[1])/1e6:.1f} kNm), yield chi = {abs(cy):.3e}, ductility {cu/cy:.2f}"
          f" | gensec yield {mc['yield_chi_neg']}, ultimate {mc['ultimate_chi_neg']}, ductility {mc.get('ductility_neg')}")

print("--- polar ductility at N = 0 (direction of sagging and hogging about x)")
try:
    pc = nmg.generate_polar_curvature(0.0, n_angles=4, n_chi=100)
    print({k: (np.round(np.asarray(v, float), 8).tolist() if hasattr(v, "__len__") and not isinstance(v, (str, dict)) else v) for k, v in pc.items() if not isinstance(v, dict)})
except Exception as e:
    print("error:", type(e).__name__, str(e)[:300])
