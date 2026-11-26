"""Strand-only slab (geometry of examples/example_strand_only_slab.yaml):
independent admissible cloud vs its convex hull -> where is the true
N-M domain non-convex, and what does GenSec answer there on a uniaxial
mesh (2-D domain) and on a biaxial mesh (3-D domain)?

Reference laws typed from EN 1992-1-1: C45 parabola-rectangle
(fcd = 1.0*45/1.5, French NA alpha_cc = 1), Y1860S7 design diagram
3.3.6(7) inclined branch: fpd = 1600/1.15, fpk/gamma_s = 1860/1.15 at
eps_uk = 0.035, eps_ud = 0.9 eps_uk, Ep = 195000; prestrain 0.006;
strand slack in compression (declared)."""
import sys, os, warnings
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs
from scipy.spatial import ConvexHull
from ref_rc import Conc, Steel, RectRC
B,H=1200.,200.
tend=Steel(1600/1.15,Es=195000.,eps_ud=0.9*0.035,k=1860/1600,eps_uk=0.035,compression=False)
ref=RectRC(B,H,Conc(45/1.5),[(40.,700.,tend,0.006)],embedded=False)
cl=ref.cloud(n=420,e_hi=0.03)
N,M=cl[:,0],cl[:,1]
print("oracle cloud:",len(cl),"admissible planes; N range [%.1f, %.1f] kN, M range [%.1f, %.1f] kNm"%(N.min()/1e3,N.max()/1e3,M.min()/1e6,M.max()/1e6))
hull=ConvexHull(np.column_stack([N,M]))
band=0.004*(N.max()-N.min())
rows=[]
for Nq in np.linspace(N.min()+3*band,N.max()-3*band,60):
    sel=np.abs(N-Nq)<=band
    if sel.sum()<8: continue
    lo,hi=gs.hull_m_at_n(N,M,Nq)
    rows.append((Nq,M[sel].max(),hi,M[sel].min(),lo))
rows=np.array(rows); Mref=np.abs(M).max()
exc_hi=(rows[:,2]-rows[:,1])/Mref; exc_lo=(rows[:,3]-rows[:,4])/Mref
i=int(np.argmax(exc_hi)); j=int(np.argmax(exc_lo))
print("largest hull excess, +M side (top compressed): %.2f %% of Mref at N=%.1f kN: attained %.2f, hull %.2f kNm"%(100*exc_hi[i],rows[i,0]/1e3,rows[i,1]/1e6,rows[i,2]/1e6))
print("largest hull excess, -M side: %.2f %% of Mref at N=%.1f kN: attained %.2f, hull %.2f kNm"%(100*exc_lo[j],rows[j,0]/1e3,rows[j,3]/1e6,rows[j,4]/1e6))
np.save(os.path.join(os.path.dirname(__file__),"p07_rows.npy"),rows)
