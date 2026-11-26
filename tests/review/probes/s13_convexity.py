"""Concavity measure on synthetic clouds with a known answer.
(a) dense filled disc of radius 1 (convex): hull excess must be ~0, not flagged.
(b) square [-1,1]^2 with a triangular notch on the M > 0 side: for |N| < w, M <= 1 - d*(1 - |N|/w).
    Hull = square (M = 1 at N = 0); attained at N = 0 is 1 - d: true excess = d (as a fraction of M_ref = 1).
    Depths d = 0.02, 0.05, 0.20, widths w = 0.3 and 0.05."""
import warnings; warnings.simplefilter("ignore")
import numpy as np
from gensec.solver import convexity as C
print("constants:", {k: getattr(C, k) for k in ("N_SLICES", "BAND_FRAC", "FLAG_FRAC", "MIN_M_FRAC") if hasattr(C, k)})
rng = np.random.default_rng(0)
p = rng.uniform(-1, 1, (400000, 2)); disc = p[(p ** 2).sum(1) <= 1]
r = C.measure_concavity(disc[:, 0], disc[:, 1])
print(f"(a) disc: max_excess_frac = {r.max_excess_frac:.4f}, flagged = {r.flagged}")
for w in (0.3, 0.05):
    for d in (0.02, 0.05, 0.20):
        q = p[~((np.abs(p[:, 0]) < w) & (p[:, 1] > 1 - d * (1 - np.abs(p[:, 0]) / w)))]
        r = C.measure_concavity(q[:, 0], q[:, 1])
        print(f"(b) notch width {w}, depth {d:.2f}: max_excess_frac = {r.max_excess_frac:.4f} (true {d:.2f}), at N = {r.N_at}, flagged = {r.flagged}")
