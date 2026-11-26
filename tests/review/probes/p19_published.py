"""Published benchmarks: ECP 'Eurocode 2 Worked Examples' (2008) Ex. 6.1
and Mosley/Bungey/Hulse 6th ed. Ex. 4.2 -- oracle and GenSec."""
import sys, os, warnings
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs
from ref_rc import Conc, Steel, RectRC
from gensec.solver import FiberSolver, NMDiagram
warnings.simplefilter("ignore")
# ECP Example 6.1
B,H,As=500.,1000.,5000.; fcd=0.85*30/1.5; fyd=450/1.15
for emb in (False,True):
    ref=RectRC(B,H,Conc(fcd),[(50,As,Steel(fyd,eps_ud=0.0675)),(950,As,Steel(fyd,eps_ud=0.0675))],embedded=emb)
    for npts in (50,200):
        d=gs.load(gs.rect_yaml(B,H,[(50,As,[50,150,250,350,450]),(950,As,[50,150,250,350,450])],fck=30.0,nfy=100,embedded=emb))
        nm=NMDiagram(FiberSolver(d["section"])); out=nm.generate(n_points=npts)
        print(f"ECP 6.1 embedded={emb} n_points={npts}")
        for Ned,Mpub in ((600,2031),(2000,2524),(5000,2606),(10000,1000)):
            Mo,_=ref.m_rd(-Ned*1e3,n_scan=4000); lo,hi=gs.hull_m_at_n(out["N"],out["M"],-Ned*1e3)
            att=nm.attained_moment(-Ned*1e3,'x',1)
            print(f"   NEd={Ned:6d}: published {Mpub}  oracle {Mo/1e6:8.1f} ({Mo/1e6/Mpub-1:+.2%})  gensec hull {hi/1e6:8.1f} ({hi/Mo-1:+.2%} vs oracle, {hi/1e6/Mpub-1:+.2%} vs published)  attained {att/1e6:8.1f}")
# Mosley Ex 4.2
b,d_,As=300.,520.,1470.; fcd=0.85*25/1.5; fyd=500/1.15
x=As*fyd/(0.8*b*fcd); print("Mosley 4.2 rectangular block: M=%.1f kNm (published 284)"%(As*fyd*(d_-0.4*x)/1e6))
Hh=570.
ref=RectRC(b,Hh,Conc(fcd),[(Hh-d_,As,Steel(fyd,eps_ud=0.0675))],embedded=False)
Mo,_=ref.m_rd(0.0,n_scan=4000)
dd=gs.load(gs.rect_yaml(b,Hh,[(Hh-d_,As,[60,150,240])],fyk=500.0,nfy=114,embedded=False))
nm=NMDiagram(FiberSolver(dd["section"]))
for npts in (50,200):
    out=nm.generate(n_points=npts); lo,hi=gs.hull_m_at_n(out["N"],out["M"],0.0)
    print(f"   parabola-rectangle oracle {Mo/1e6:.2f} kNm; gensec hull n_points={npts}: {max(-lo,hi)/1e6:.2f} kNm; attained {nm.attained_moment(0.0,'x',-1)/1e6:.2f}")
