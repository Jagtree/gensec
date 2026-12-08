"""Demand with My != 0 on sections GenSec classifies as uniaxial."""
import sys, os, warnings
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs
warnings.simplefilter("ignore")
B,H=400.,600.; A1=np.pi/4*20**2
xy=[(50,50),(200,50),(350,50),(50,300),(350,300),(50,550),(200,550),(350,550)]
rb="\n".join(f"    - {{y: {q[1]!r}, x: {q[0]!r}, As: {A1!r}, material: s, embedded: true}}" for q in xy)
dem=[("Mx_only",-1000.0,100.0,0.0),("My_huge",-1000.0,100.0,2000.0),("My_only",-1000.0,0.0,2000.0)]
base=gs.rect_yaml(B,H,[],fck=30.0,esu=0.01,demands=dem)
a=base.index("section:"); b=base.index("demands:")
def sec(kind):
    if kind=="triangle":
        return f"section:\n  shape: custom\n  params:\n    exterior:\n      - [0, 0]\n      - [{B}, 0]\n      - [{B}, {H}]\n      - [0, {H}]\n  bulk_material: c\n  mesh_size: 20\n  mesh_method: triangle\n  rebars:\n{rb}\n"
    if kind=="legacy_nfx1":
        return f"section:\n  B: {B}\n  H: {H}\n  bulk_material: c\n  n_fibers_y: 60\n  n_fibers_x: 1\n  rebars:\n{rb}\n"
    if kind=="legacy_auto":
        return f"section:\n  B: {B}\n  H: {H}\n  bulk_material: c\n  n_fibers_y: 60\n  rebars:\n{rb}\n"
for kind in ("legacy_auto","legacy_nfx1","triangle"):
    y=base[:a]+sec(kind)+base[b:]
    try:
        res,ctx=gs.verify(y,n_points=50)
    except Exception as e:
        print(kind,"-> refused:",str(e)[:200]); continue
    s=ctx["data"]["section"]
    print(f"{kind}: n_fibers_x={s.n_fibers_x} n_fibers_y={s.n_fibers_y} fibres={len(s.x_fibers)} domain ndim={ctx['engine'].domain.ndim}")
    for k,r in res.items(): print("    ",k,{q:r[q] for q in ("N_kN","Mx_kNm","My_kNm","inside","verified","eta_norm")})
    open(f"tests/review/probes/R_my_{kind}.yaml","w").write(y)
