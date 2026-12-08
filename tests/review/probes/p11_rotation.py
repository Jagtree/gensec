"""Invariant: rotating the section by theta rotates the Mx-My domain by
theta (N unchanged).  Rectangle 400x600, 8 phi20, as a custom polygon;
capacity along 12 moment directions at 3 axial levels, read off the 3-D
hull (ray from (N,0,0)), mesh 'grid' and 'triangle'."""
import sys, os, warnings
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs
warnings.simplefilter("ignore")
B,H=400.,600.; A1=np.pi/4*20**2
xy=np.array([(50,50),(200,50),(350,50),(50,300),(350,300),(50,550),(200,550),(350,550)],float)
corn=np.array([(0,0),(B,0),(B,H),(0,H)],float)
def build(theta,mesh,ms):
    c,s=np.cos(theta),np.sin(theta); R=np.array([[c,-s],[s,c]])
    ctr=np.array([B/2,H/2])
    P=(corn-ctr)@R.T+ctr+1000; Q=(xy-ctr)@R.T+ctr+1000
    ext="\n".join(f"      - [{p[0]!r}, {p[1]!r}]" for p in P.tolist())
    rb="\n".join(f"    - {{y: {q[1]!r}, x: {q[0]!r}, As: {A1!r}, material: s, embedded: true}}" for q in Q.tolist())
    y=gs.rect_yaml(B,H,[],fck=30.0,esu=0.01)
    a=y.index("section:"); b=y.index("demands:")
    sec=f"section:\n  shape: custom\n  params:\n    exterior:\n{ext}\n  bulk_material: c\n  mesh_size: {ms}\n  mesh_method: {mesh}\n  rebars:\n{rb}\n"
    return y[:a]+sec+y[b:]
phis=np.deg2rad(np.arange(0,360,30))
for mesh,ms in (("grid",15),("grid",7.5),("triangle",15)):
    caps={}
    for th_deg in (0,30,45):
        th=np.deg2rad(th_deg)
        try:
            res,ctx=gs.verify(build(th,mesh,ms),n_points=50)
        except Exception as e:
            print(mesh,ms,th_deg,"FAILED:",repr(e)[:200]); continue
        dom=ctx["engine"].domain; s=ctx["data"]["section"]
        area=float(np.sum(s.A_fibers)) if hasattr(s,"A_fibers") else float('nan')
        row=[]
        for Nk in (-3000,-1000,0):
            for p in phis:
                e=dom.eta_path_norm_ray(Nk*1e3,0,0,Nk*1e3,np.cos(p+th)*1e8,np.sin(p+th)*1e8)
                row.append(1e8/e)
        caps[th_deg]=np.array(row)
        print(f"mesh={mesh} size={ms} theta={th_deg:2d}: fibres={len(s.x_fibers)} fibre area/true={area/(B*H):.5f} N range [{ctx['nm_3d']['N'].min()/1e3:.1f},{ctx['nm_3d']['N'].max()/1e3:.1f}] kN")
    for th_deg in (30,45):
        if th_deg in caps and 0 in caps:
            r=caps[th_deg]/caps[0]
            print(f"    capacity(theta={th_deg})/capacity(0): min {r.min():.4f} max {r.max():.4f} mean {r.mean():.4f}")
