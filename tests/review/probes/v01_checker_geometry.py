"""Every utilisation metric of DomainChecker on a domain whose geometry is known in closed form.

Domain: ellipsoid ((N - N0)/a)^2 + (Mx/b)^2 + (My/c)^2 <= 1 with N0 = -1000 kN, a = 2000 kN, b = 300 kNm, c = 150 kNm
(20 000 points on the surface).  The origin of the loads (0, 0, 0) is inside, 1000 kN from the centre.
Closed forms:
  ray from the origin through p:   t* > 0 with |((t p_N - N0)/a, t p_Mx/b, t p_My/c)| = 1;  eta_ray = 1/t*
  path from a base B to a target T: s* > 0 with B + s (T - B) on the surface;           eta_path = 1/s*
  inside test: the quadratic form <= 1."""
import warnings; warnings.simplefilter("ignore")
import numpy as np
from gensec.solver.check import DomainChecker
N0, a, b, c = -1000e3, 2000e3, 300e6, 150e6
rng = np.random.default_rng(1)
u = rng.normal(size=(20000, 3)); u /= np.linalg.norm(u, axis=1)[:, None]
cloud = {"N": N0 + a * u[:, 0], "Mx": b * u[:, 1], "My": c * u[:, 2]}
ck = DomainChecker(cloud)
S = np.array([a, b, c]); C = np.array([N0, 0.0, 0.0])
def exit_scale(B, T):
    B = (np.asarray(B, float) - C) / S; D = (np.asarray(T, float) - C) / S - B
    A_, B_, C_ = D @ D, 2 * B @ D, B @ B - 1
    return (-B_ + np.sqrt(B_ * B_ - 4 * A_ * C_)) / (2 * A_)
inside = lambda p: float((((np.asarray(p, float) - C) / S) ** 2).sum()) <= 1
P = {"origin": (0.0, 0.0, 0.0), "centre": (N0, 0.0, 0.0), "half way to +Mx": (N0, 150e6, 0.0), "0.9 on the origin ray": tuple(0.9 * exit_scale((0, 0, 0), (-500e3, 100e6, 40e6)) * np.array([-500e3, 100e6, 40e6])),
     "1.2 on the origin ray": tuple(1.2 * exit_scale((0, 0, 0), (-500e3, 100e6, 40e6)) * np.array([-500e3, 100e6, 40e6])), "2 x beyond +N": (2000e3 * 2, 0.0, 0.0), "3 x squash": (-9000e3, 0.0, 0.0)}
print(f"{'point':24s} inside(ref) is_inside  eta_ray(ref)  eta_norm_ray  eta_norm  eta_norm_beta   boundary_point ratio")
for k, p in P.items():
    ref = 1 / exit_scale((0, 0, 0), p) if any(p) else 0.0
    try: bp = ck.boundary_point_along_ray(*p)
    except Exception as e: bp = str(e)[:40]
    def f(m):
        try: return f"{getattr(ck, m)(*p):.4f}"
        except Exception as e: return type(e).__name__
    print(f"{k:24s} {str(inside(p)):11s} {str(ck.is_inside(*p)):9s} {ref:12.4f}  {f('eta_norm_ray'):>12s}  {f('eta_norm'):>8s}  {f('eta_norm_beta'):>13s}   {bp if not isinstance(bp, dict) else {kk: round(float(vv), 1) if isinstance(vv, (int, float, np.floating)) else vv for kk, vv in bp.items()}}")
print("--- path metrics: base B (a first stage), target T")
for lab, B, T in (("B = origin", (0, 0, 0), (-500e3, 200e6, 0)), ("B inside off-centre", (-1500e3, 100e6, 20e6), (-500e3, 250e6, 60e6)), ("B inside, T outside", (-1500e3, 100e6, 20e6), (-500e3, 400e6, 100e6)),
                  ("B outside, T inside", (1500e3, 0, 0), (-1000e3, 0, 0)), ("B outside, T outside, segment crosses", (1500e3, 0, 0), (-3500e3, 0, 0))):
    try: ref = f"{1 / exit_scale(B, T):.4f}"
    except Exception: ref = "n/a"
    out = []
    for m in ("eta_path_norm_ray", "eta_path_norm_beta"):
        try: out.append(f"{m} = {getattr(ck, m)(*B, *T):.4f}")
        except Exception as e: out.append(f"{m}: {type(e).__name__} {str(e)[:60]}")
    print(f"{lab:38s} B inside {inside(B)}, T inside {inside(T)} | exit ratio (ref) {ref} | " + " | ".join(out))
