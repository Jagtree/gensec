"""API (gensec.api, the GUI back end) against the CLI call sequence on the same input, and
against statics.  Section 300x500, fcd = 14.17 (fck 25), 3 phi 20 top and bottom at cover 40:
N_Rd (compression) = 14.17*(150000 - 1885) + 391.3*1885 = 2836 kN ; N_Rd (tension) = 1885*391.3 = 737.6 kN.
Demands: inside, just outside in bending, 3 x the squash load, 2 x the tensile resistance."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs
from gensec import api
As = 314.16
layers = [(40, 3 * As, [40, 150, 260]), (460, 3 * As, [40, 150, 260])]
dem = [("inside", -500.0, 80.0, 10.0), ("bend_out", -500.0, 400.0, 0.0), ("squash_x3", -8500.0, 0.0, 0.0), ("tension_x2", 1475.0, 0.0, 0.0), ("origin", 0.0, 0.0, 0.0)]
y = gs.rect_yaml(300.0, 500.0, layers, nfy=50, nfx=30, esu=0.01, demands=dem)
res, ctx = gs.verify(y, n_points=50)
a = api.analyze(yaml_text=y)
rows = {r.name: r for r in a.verification}
print("API meta:", a.meta)
for nm, N, Mx, My in dem:
    r = rows[nm]; c = res[nm]
    p = api.verify_point(N, Mx, My, yaml_text=y)
    print(f"{nm:11s} CLI verified {str(c.get('verified')):5s} inside {str(c.get('inside')):5s} eta_norm {c.get('eta_norm')} | API analyze status {r.status:4s} eta_3D {r.eta_3D} eta_2D {r.eta_2D} | API verify_point status {p.status:4s} eta_3D {p.eta_3D} eta_2D {p.eta_2D}")
