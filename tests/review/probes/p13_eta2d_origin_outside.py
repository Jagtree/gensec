"""eta_2D when (Mx,My)=(0,0) is NOT inside the Mx-My contour at the
demand's N (asymmetric reinforcement, high compression)."""
import sys, os, warnings
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs
from ref_rc import Conc, Steel, RectRC
warnings.simplefilter("ignore")
B,H=300.,500.; As=3000.
fcd=0.85*25/1.5; fyd=450/1.15
ref=RectRC(B,H,Conc(fcd),[(40,As,Steel(fyd,eps_ud=0.01))],embedded=True)
refm=RectRC(B,H,Conc(fcd),[(460,As,Steel(fyd,eps_ud=0.01))],embedded=True)   # mirrored: gives the other side
Nc,Nt=ref.n_limits(); print("oracle N_min=%.1f kN"%(Nc/1e3))
rows=[]
for frac in (0.90,0.95,0.98):
    Nk=frac*Nc/1e3
    Mtop,_=ref.m_rd(Nk*1e3,n_scan=3000)       # max M, top compressed  (GenSec Mx = -M)
    Mbot,_=refm.m_rd(Nk*1e3,n_scan=3000)      # max M, bottom compressed (GenSec Mx = +M)
    print(f"N={Nk:.1f} kN: admissible GenSec Mx in [{-Mtop/1e6:.2f}, {Mbot/1e6:.2f}] kNm")
    rows.append((Nk,-Mtop/1e6,Mbot/1e6))
dem=[]
for k,(Nk,lo,hi) in enumerate(rows):
    # demands on the far side of the origin from the admissible interval, and inside it
    out_pt = 0.5*lo if lo>0 else 0.5*hi           # between origin and interval -> OUTSIDE
    dem += [(f"OUT{k}",round(Nk,2),round(out_pt,3),0.0),(f"IN{k}",round(Nk,2),round(0.5*(lo+hi),3),0.0)]
y=gs.rect_yaml(B,H,[(40,As,[60,150,240])],nfy=50,nfx=30,esu=0.01,demands=dem)
for flags,lab in (({"eta_norm":False,"eta_norm_beta":False,"eta_2D":True},"only eta_2D"),({"eta_2D":True},"defaults + eta_2D")):
    res,ctx=gs.verify(y,n_points=50,flags=flags)
    print(lab)
    for n,r in res.items(): print("   ",n,{q:r.get(q) for q in ("N_kN","Mx_kNm","inside","verified","eta_2D","eta_norm")})
open("tests/review/probes/R_eta2d_origin.yaml","w").write(y)
