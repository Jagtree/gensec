"""Brittle-tension concrete, lightly reinforced: true N-M domain is not
convex.  Hand reference (uncracked, elastic, EN 1992 linear tension
branch declared by the input):  M_el(N) = W (fct - N/A_h)  -- and the
cracked ultimate branch from the independent oracle (no tension).
Compare verdicts on a uniaxial mesh (2-D domain) and a biaxial mesh
(3-D domain) for the SAME demand."""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs
from ref_rc import Conc, Steel, RectRC
B,H=300.,500.; As=157.08   # 2 phi 10 per face
fct, Ec = 1.2, 31000.0
fcd=0.85*25/1.5; fyd=450/1.15
def yaml(nfx, demands):
    y = gs.rect_yaml(B,H,[(40,As,[75,225]),(460,As,[75,225])],nfy=50,nfx=nfx,demands=demands)
    return y.replace("fctm: 0.0","fctm: %r"%fct).replace("Ec: 0.0","Ec: %r"%Ec)
# reference
n = 200000/Ec
Ah = B*H + 2*As*(n-1); Ih = B*H**3/12 + 2*As*(n-1)*210**2; W = Ih/(H/2)
ref = RectRC(B,H,Conc(fcd),[(40,As,Steel(fyd,eps_ud=0.0675)),(460,As,Steel(fyd,eps_ud=0.0675))],embedded=True)
print("N[kN]  M_uncracked  M_cracked_ult  M_true=max")
rows=[]
for Nk in (0,40,80,100,120,140,160):
    Mel = W*(fct - Nk*1e3/Ah)/1e6
    Mcr,_ = ref.m_rd(Nk*1e3, n_scan=3000); Mcr = Mcr/1e6 if np.isfinite(Mcr) else float('nan')
    Mtrue = np.nanmax([Mel,Mcr]); rows.append((Nk,Mtrue))
    print(f"{Nk:5d}  {Mel:9.3f}  {Mcr:9.3f}  {Mtrue:9.3f}")
dem=[(f"N{Nk}_x{f}", Nk, round(f*Mt,3), 0.0) for Nk,Mt in rows for f in (0.95,1.15,1.4)]
for nfx,label in ((1,"uniaxial mesh (2-D domain)"),(20,"biaxial mesh (3-D domain)")):
    res,ctx = gs.verify(yaml(nfx,dem), n_points=50)
    print("\n",label)
    for (Nk,Mt) in rows:
        for f in (0.95,1.15,1.4):
            r=res[f"N{Nk}_x{f}"]
            print(f"  N={Nk:4d} M={f*Mt:7.3f} (= {f:.2f} x true)  inside={r['inside']} verified={r['verified']} eta_norm={r.get('eta_norm')} {'| '+r['convexity_verdict'][:60] if 'convexity_verdict' in r else ''}")
