"""The 'domain not convex' verdict of the 2-D check, exercised on the lumped strand-only slab of y07 with coarse clouds.
Reviewer's M_Rd at N = +763.8 kN: 99.766 kNm (sagging).  A demand below it is attainable: any 'not verified' is a false
rejection (conservative); a demand above it must be rejected."""
import sys, os, warnings, io, contextlib
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs
with contextlib.redirect_stdout(io.StringIO()):
    import y07_true_uniaxial as Y7
from gensec.io_yaml import load_yaml
from gensec.solver import FiberSolver, NMDiagram, VerificationEngine
MREF = 99.766e6
def run(n_points, fracs=(0.90, 0.95, 0.975, 0.99, 1.005, 1.03)):
    sec = Y7.lump(load_yaml("examples/example_strand_only_slab.yaml")["section"], 40)
    sv, nmg, nm, eng = Y7.engine(sec, n_points)
    res = eng.check_demands([{"name": f"{f:.3f}", "N": 763.8e3, "Mx": -f * MREF, "My": 0.0} for f in fracs])
    return [(x["name"], x["inside"], x["verified"], (x.get("convexity_verdict") or "")[:120]) for x in res], len(np.asarray(nm["N"]))
if __name__ == "__main__":
    for n in (400, 200, 60, 30, 16, 8):
        rows, npts = run(n)
        print(f"n_points {n} ({npts} cloud points):")
        for r in rows: print("    demand at", r[0], "of M_Rd: inside hull", r[1], "| verified", r[2], "|", r[3])
