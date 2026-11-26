"""Diagnosis of the two-stage composite case: per stage, stresses at fibre rows
and the resultants of the reported stress field (reviewer's summation)."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs, p30_two_stage_composite as P
from gensec.solver.timeline_run import run_sls
from gensec.solver.timeline import ConstructionTimeline
d = gs.load(P.Y)
ddb = {x['name']: {'N': x.get('N', 0.0), 'Mx': x.get('Mx', 0.0), 'My': x.get('My', 0.0)} for x in d['demands']}
res = ConstructionTimeline.from_block(d['construction_history']).resolve(d['section'], ddb)
print("auto datum stored by the timeline:", res.datums, res.explicit_datums)
print("hand: substrate plane under G1 (ref y=400): eps0 = -5.5556e-05, chi_x = -5.5556e-07  -> datum = its negative")
r = run_sls(d, n_points=30, biaxial=False)["combinations"][0]["points"]["service"]
for st in r["stages"]:
    b = st["fiber_field"]["bulk"]; y = np.asarray(b["y"]); s = np.asarray(b["sigma"]); dA = np.asarray(b["dA"]); e = np.asarray(b["eps"])
    row = lambda yy: (float(s[np.isclose(y, yy)].mean()), float(e[np.isclose(y, yy)].mean())) if np.isclose(y, yy).any() else (float('nan'),) * 2
    print(f"{st['name']:16s} N={np.sum(s*dA)/1e3:8.3f} kN  Mx={np.sum(s*dA*(y-400))/1e6:9.3f} kNm | ext {st['cumulative']['N_kN']:.1f}, {st['cumulative']['Mx_kNm']:.1f} |"
          f" sigma(y=5)={row(5.0)[0]:+.4f} sigma(595)={row(595.0)[0]:+.4f} sigma(605)={row(605.0)[0]:+.4f} sigma(795)={row(795.0)[0]:+.4f} | eps(605)={row(605.0)[1]:+.4e} eps(795)={row(795.0)[1]:+.4e}  n_fibres={y.size}")
