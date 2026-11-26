"""Hull vertices of the uniaxial N-M domains of the shipped examples
against the reviewer's admissibility predicate (oracles/admiss.py)."""
import sys, os, warnings
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs
from scipy.spatial import ConvexHull
from admiss import plane_violations
from gensec.io_yaml import load_yaml
from gensec.solver import FiberSolver, NMDiagram
warnings.simplefilter("ignore")
EX=["example_input","biaxial_column","example_biaxial_column","example_tee","example_annulus","example_custom","vcaslu_1","test_exotic","example_strand_only_slab","example_external_tendon","P60-60_1_update","Pannello_187x30","example_v2_1","example_staged_construction","example_aci318"]
for name in EX:
    d=load_yaml(f"examples/{name}.yaml"); s=d["section"]; sv=FiberSolver(s); nm=NMDiagram(sv)
    line=f"{name:30s}"
    for direction in ("x","y"):
        if direction=="y" and not (s.n_fibers_x>1 and s.n_fibers_y>1): continue
        out=nm.generate(n_points=50,direction=direction)
        P=np.column_stack([out["N"],out["M"]]); hv=ConvexHull(P).vertices
        nbad=0; worst=None
        for i in hv:
            cx,cy=(out["chi"][i],0.0) if direction=="x" else (0.0,out["chi"][i])
            v=plane_violations(s,sv.x_ref,sv.y_ref,out["eps0"][i],cx,cy)
            if v:
                nbad+=1
                ex=max(abs(a-b) for _w,a,b in v)
                if worst is None or ex>worst[0]: worst=(ex,v[0],P[i]/np.array([1e3,1e6]))
        line+=f" | dir {direction}: {len(hv)} vertices, {nbad} inadmissible"+(f" (worst {worst[1][0]}: {worst[1][1]:+.5f} vs {worst[1][2]:+.5f} at N={worst[2][0]:.0f} kN M={worst[2][1]:.1f} kNm)" if worst else "")
    print(line)
