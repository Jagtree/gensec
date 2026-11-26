"""Which moment is reported as 'ultimate' on the moment-curvature curve?
Section of s03.  Reference ultimate (first strain limit reached) from the reviewer's integration:
N = -300 kN: chi_u = 1.825e-5, M_u = 233.1 kNm ; N = -600 kN: chi_u = 1.324e-5, M_u = 251.2 kNm."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs, s03_moment_curvature as S
res0, ctx = gs.verify(S.Y, n_points=60); nmg = ctx["nm_gen"]
for N, Mu in ((-300e3, 233.1), (-600e3, 251.2), (-1200e3, 200.4)):
    mc = nmg.generate_moment_curvature(N)
    chi = np.asarray(mc["chi"]); M = np.asarray(mc["M"]); i = np.argmin(abs(chi - mc["ultimate_chi_neg"]))
    print(f"N = {N/1e3:.0f} kN: gensec ultimate chi {mc['ultimate_chi_neg']:.4e}, ultimate M {mc['ultimate_M_neg']/1e6:.1f} kNm | reference M_u {Mu} kNm | curve around it: "
          + ", ".join(f"({chi[j]:.3e}: {M[j]/1e6:.1f})" for j in range(max(i - 2, 0), min(i + 3, len(chi)))) + f" | peak |M| on the branch {abs(M[chi < 0]).max()/1e6:.1f}")
