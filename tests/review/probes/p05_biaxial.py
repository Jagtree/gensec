"""Biaxial capacity at fixed N: GenSec (eta_2D contour and 3-D hull)
vs independent fibre reference (RectRCBiax, 240x240 midpoint grid,
own admissibility predicate)."""
import sys, os, time
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs
from scipy.spatial import ConvexHull
from ref_rc import Conc, Steel, RectRCBiax
B,H=400.,600.; A1=np.pi/4*20**2
fcd=0.85*30/1.5; fyd=450/1.15
xy=[(50,50),(200,50),(350,50),(50,300),(350,300),(50,550),(200,550),(350,550)]
st=Steel(fyd,eps_ud=0.0675)
ref=RectRCBiax(B,H,Conc(fcd),[(x,y,A1,st) for x,y in xy],embedded=True,nx=240,ny=240)
rb="\n".join(f"    - {{y: {y}, x: {x}, As: {A1!r}, material: s, embedded: true}}" for x,y in xy)
def yaml(nf,dem):
    y=gs.rect_yaml(B,H,[],fck=30.0,nfy=nf,nfx=nf*2//3,demands=dem)
    return y.replace("  rebars:\n","  rebars:\n"+rb+"\n")
# sign convention check on one arbitrary plane (boundary check, not an oracle)
from gensec.solver import FiberSolver
d=gs.load(yaml(60,None)); sv=FiberSolver(d["section"])
print("ref point:",sv.x_ref,sv.y_ref)
e0,kx,ky=-0.0008,4e-6,-2.5e-6
print("gensec integrate:",[float(v) for v in sv.integrate(e0,kx,ky)])
print("oracle          :",[float(v) for v in ref.resultants(e0,kx,ky)])
phis=np.deg2rad([0,15,30,45,60,75,90,135,200,290])
for Nk in (-3000,-1500,0):
    t0=time.time(); cloud=ref.contour(Nk*1e3,n_theta=48,n_k=100); hull=ConvexHull(cloud)
    A=hull.equations[:,:2]; c=hull.equations[:,2]
    def cap(phi):
        dvec=np.array([np.cos(phi),np.sin(phi)]); den=A@dvec; t=np.where(den>1e-12,-c/den,np.inf); return t.min()
    caps=np.array([cap(p) for p in phis])
    print(f"\nN={Nk} kN  (oracle {len(cloud)} pts, {time.time()-t0:.0f}s)")
    for nf,npts in ((30,50),(60,200)):
        dem=[(f"D{i}",Nk,float(np.cos(p)*100),float(np.sin(p)*100)) for i,p in enumerate(phis)]
        res,ctx=gs.verify(yaml(nf,dem),n_points=npts,flags={"eta_2D":True,"eta_norm_ray":True})
        eng=ctx["engine"]
        r2=[]; r3=[]
        for i,p in enumerate(phis):
            e2=res[f"D{i}"].get("eta_2D")
            c2=100e6/e2 if e2 else np.nan
            e3=eng.domain.eta_path_norm_ray(Nk*1e3,0,0,Nk*1e3,np.cos(p)*100e6,np.sin(p)*100e6)
            r2.append(c2/caps[i]); r3.append(100e6/e3/caps[i])
        print(f"  mesh {nf}x{nf*2//3}, n_points={npts}:")
        print("    phi[deg]      :"," ".join(f"{np.rad2deg(p):7.0f}" for p in phis))
        print("    oracle M [kNm]:"," ".join(f"{v/1e6:7.1f}" for v in caps))
        print("    eta_2D/oracle :"," ".join(f"{v:7.4f}" for v in r2))
        print("    hull3D/oracle :"," ".join(f"{v:7.4f}" for v in r3))
