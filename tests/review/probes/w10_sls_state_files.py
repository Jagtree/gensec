"""SLS state files (sls_state_plots.export_sls_state_plots) on the two-stage composite hand case of p30 (see there):
   end state by hand:  precast y = 0 -> +9.153 MPa, y = 600 -> -7.532 ; topping y = 600 -> -1.688, y = 800 -> -3.174 MPa.
   Fibre centres with a 10 mm mesh are 5 mm inside: precast y = 5 -> +9.014 ; y = 595 -> -7.393 ; topping 605 -> -1.725 ; 795 -> -3.137
   (linear in y within each part).  The file must also sum to the cumulative demand: N = 0, Mx = -210 kNm."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs, p30_two_stage_composite as P30
def run():
    out, js, names, d = gs.run_cli(P30.Y, extra=("--n-points", "40"))
    return out, js, names, d
def bulk(path):
    L = open(path).read().splitlines(); i = L.index("# REBAR LAYERS") if "# REBAR LAYERS" in L else len(L)
    return np.array([[float(v) for v in l.split(",")] for l in L[2:i] if l.strip()])
if __name__ == "__main__":
    out, js, names, d = run()
    fs = [n for n in names if n.startswith(("fibers_", "section_", "state_"))]; print("state files:", fs)
    for l in out.splitlines():
        if "SLS state plots" in l or "Traceback" in l or "Error" in l: print("stdout:", l.strip()[:200])
    for f in fs:
        if f.endswith(".csv"):
            b = bulk(os.path.join(d, "out", f)); y = b[:, 1]; s = b[:, 3]; A = b[:, 4]
            g = lambda yy: s[np.isclose(y, yy)].mean() if np.any(np.isclose(y, yy)) else np.nan
            print(f"{f}: rows {len(b)} | sigma at y=5: {g(5):+.3f}  y=595: {g(595):+.3f}  y=605: {g(605):+.3f}  y=795: {g(795):+.3f} MPa | sum F = {(s*A).sum()/1e3:.3f} kN | sum F(y-400) = {(s*A*(y-400)).sum()/1e6:.3f} kNm"
                  f" | eps at y=605: {b[np.isclose(y, 605), 2].mean():+.4e} (mechanical by hand sigma/E2 = {-1.725/20000:+.4e})")
