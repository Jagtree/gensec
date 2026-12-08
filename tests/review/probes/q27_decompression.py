"""Decompression check (EN 1992-1-1 7.3.1(5): concrete within c_dec = 25 mm of a bonded
tendon stays in compression), by statics.

Square 300x300, E = 30000, bonded strand Ap = 1000 mm2 at the centroid, eps_pe = 0.005
(strain difference tendon/concrete, as verified by O-05).
Axial: the concrete is at zero stress when the section strain is zero, i.e. when the
tendon carries Ep*eps_pe*Ap = 975 kN:   N_dec = +975.0 kN.
Bending at N = 0: concrete at -10.223 MPa uniform (O-05).  Tendon at the centroid adds
nothing to I = 300^4/12 = 6.75e8 mm4.  Stress 25 mm from the tendon on the tension side:
    sigma = -10.223 + M*25/I = 0  ->  M_dec = 10.223*6.75e8/25 = 276.0 kNm."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs, q01_pretension_sls as P
from gensec.solver.timeline_run import run_sls
def run(N, M, extra=""):
    y = P.Y.replace("- {name: G, N_kN: -1.0, Mx_kNm: 0.0, My_kNm: 0.0}", "- {name: G, N_kN: %r, Mx_kNm: %r, My_kNm: 0.0}" % (N, M)).replace("decompression: false", "decompression: true" + extra)
    rec = run_sls(gs.load(y), n_points=30, biaxial=False)["combinations"][0]
    r = rec.get("result", rec); r = r if "stages" in r else next(iter(r["points"].values()))
    st = r["stages"][-1]
    dec = [c for c in st["checks"] if "decomp" in str(c.get("kind", c.get("name", ""))).lower()] if isinstance(st["checks"], list) else st["checks"]
    return r["verified"], dec, st
if __name__ == "__main__":
    for N, M in ((970.0, 0.0), (980.0, 0.0), (0.0, -270.0), (0.0, -282.0)):
        try:
            v, dec, st = run(N, M)
            print(f"N = {N:6.1f} kN, Mx = {M:7.1f} kNm -> verified {v}; decompression: {dec if len(str(dec)) < 400 else str(dec)[:400]}")
        except Exception as e:
            print(f"N = {N}, M = {M}: {type(e).__name__}: {str(e)[:300]}")
    print("hand: N_dec = +975.0 kN ; M_dec = 276.0 kNm")
