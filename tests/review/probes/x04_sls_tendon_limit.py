"""SLS tendon-stress check (never executed by the earlier passes), on the concentric tendon of p28:
tendon stress 1000 MPa at both anchor points (closed form), limit k5*fpk (EN 1992-1-1 7.2(5): k5 = 0.75).
  fpk = 1860 -> limit 1395 MPa -> ratio 1000/1395 = 0.7168, passes
  fpk = 1200 -> limit  900 MPa -> ratio 1.1111, fails
At the point 'jacked' the tendon is not bonded yet: what is checked there?"""
import sys, os, warnings, io, contextlib
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs
with contextlib.redirect_stdout(io.StringIO()):
    import p28_concentric_tendon as P
from gensec.solver.timeline_run import run_sls
def run(fpk, pt):
    y = P.Y.replace("limits: {kind: characteristic, fyk: 450.0, decompression: false}", f"limits: {{kind: characteristic, fyk: 450.0, fpk: {fpk}, decompression: false}}").replace("at: [jacked, grouted]", f"at: {pt}")
    rec = run_sls(gs.load(y), n_points=30, biaxial=False)["combinations"][0]
    r = rec["points"][pt]; st = r["stages"][-1]
    return r, [c for c in st["checks"] if "tendon" in c.get("name", c.get("check", ""))], st
if __name__ == "__main__":
    for fpk in (1860.0, 1200.0):
        for pt in ("jacked", "grouted"):
            r, ch, st = run(fpk, pt)
            print(f"fpk {fpk:.0f}, point {pt:8s}: verified {r['verified']} | tendon checks: {ch}")
    print("all checks of the last stage:", [(c.get('name', c.get('check')), c.get('value'), c.get('limit'), c.get('ratio'), c.get('skipped', c.get('status'))) for c in st["checks"]])
