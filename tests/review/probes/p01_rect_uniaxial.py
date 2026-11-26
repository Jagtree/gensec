"""Doubly reinforced rectangle: GenSec N-Mx vs independent oracle."""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np
from ref_rc import Conc, Steel, RectRC
import gs
from gensec.solver import FiberSolver, NMDiagram
B,H=300.,500.; As=3*np.pi/4*16**2
fcd=0.85*25/1.5; fyd=450/1.15
for emb in (True, False):
  ref = RectRC(B,H,Conc(fcd),[(40,As,Steel(fyd,eps_ud=0.0675)),(460,As,Steel(fyd,eps_ud=0.0675))],embedded=emb)
  for nfy in (50,200):
    d = gs.load(gs.rect_yaml(B,H,[(40,As,[40,150,260]),(460,As,[40,150,260])],nfy=nfy,embedded=emb))
    sec=d["section"]; nm=NMDiagram(FiberSolver(sec))
    out=nm.generate(n_points=200)
    Nc,Nt=ref.n_limits()
    print(f"\nembedded={emb} nfy={nfy}: N range gensec [{out['N'].min()/1e3:.2f},{out['N'].max()/1e3:.2f}] kN  oracle [{Nc/1e3:.2f},{Nt/1e3:.2f}]")
    for Nk in (-2000,-1500,-1000,-500,0,200,400):
        Mref,pl=ref.m_rd(Nk*1e3, n_scan=1500)
        lo,hi=gs.hull_m_at_n(out['N'],out['M'],Nk*1e3)
        att=[nm.attained_moment(Nk*1e3,'x',s,n_chi=200) for s in (1,-1)]
        print(f"  N={Nk:6d}  oracle M={Mref/1e6:8.3f}  hull[{lo/1e6:8.3f},{hi/1e6:8.3f}]  hull/oracle={max(-lo,hi)/Mref:.5f}  attained(+,-)=({att[0]/1e6:.3f},{att[1]/1e6:.3f}) att/oracle={max(att)/Mref:.5f}")
