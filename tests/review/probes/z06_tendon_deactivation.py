"""Deactivation of a bonded tendon in a staged ULS combination (never executed before; R-39 covered bars).
Section 300x500 of v16 + bonded tendon T1 (700 mm2 at y = 100, eps_pe = 5e-3 -> about 975 MPa, P ~ 680 kN).
  stage s1: G = (-300 kN, -60 kNm)       stage s2: T1 deactivated, no load change
Statics: the tendon and its prestress are internal; when the tendon is cut the EXTERNAL demand is still (-300, -60) and
it must be carried by the reinforced-concrete section alone (it is: M_Rd at -300 kN is about 270 kNm).
Reported: the increment and the resultant GenSec attaches to stage s2."""
import sys, os, warnings, io, contextlib
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs
with contextlib.redirect_stdout(io.StringIO()):
    import y11_loader_features as Y11
def run(ops, eps_pe="0.005"):
    y = Y11.Y(Y11.STR_C, "Ap: 700", f"        section_ops: {ops}", eps_pe=eps_pe)
    out, js, names, d = gs.run_cli(y, extra=("--n-points", "40"))
    if "Done." not in out or "[stderr]" in out: return "refused: " + next((l.strip() for l in reversed(out.strip().splitlines()) if l.strip().startswith(("ERROR", "ValueError", "NotImplementedError", "KeyError"))), out.strip().splitlines()[-1])[:200]
    c = js["combination_summary.json"]["combinations"][0]
    return {"resultant": c["resultant"], "verified": c["verified"], "eta": c.get("eta_governing"), "s2 increment": c["stages"][1]["increment"], "s2 eta_norm_beta": c["stages"][1].get("eta_norm_beta")}
if __name__ == "__main__":
    print("no operation      :", run("{}"))
    print("deactivate [T1]   :", run("{deactivate: [T1]}"))
    print("deactivate [T1], release: false:", run("{deactivate: [T1], release: false}"))
    print("deactivate unknown:", run("{deactivate: [T9]}"))
    print("statics: resultant N = -300 kN, Mx = -60 kNm in every case")
