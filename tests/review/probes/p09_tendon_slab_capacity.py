"""Strand-only slab: M capacity at fixed N, both sides: oracle (tendon
embedded) vs GenSec hull and attained_moment."""
import sys, os, warnings
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs
from ref_rc import Conc, Steel, RectRC
from gensec.solver import FiberSolver, NMDiagram
B,H=1200.,200.
tend=Steel(1600/1.15,Es=195000.,eps_ud=0.9*0.035,k=1860/1600,eps_uk=0.035,compression=False)
def mk(flip):   # flip: mirror section so that the oracle's "top compressed" maximisation covers the other side
    y=160. if flip else 40.
    return RectRC(B,H,Conc(45/1.5),[(y,700.,tend,0.006)],embedded=True)
d=gs.load(open("examples/example_strand_only_slab.yaml").read())
nm=NMDiagram(FiberSolver(d["section"])); out=nm.generate(n_points=200)
c=d["section"].bulk_material; t=d["section"].tendons[0].material if hasattr(d["section"],"tendons") else None
print("gensec concrete: fcd=%.3f ec2=%g ecu=%g n=%g"%(c.fcd,c.eps_c2,c.eps_cu2,c.n_parabola))
print("N[kN]   side  oracle M   plane(eb,et)                 gensec hull   attained   hull/oracle")
for Nk in (-5800,-5000,-4250,-2500,-1000,-400,0,400,800):
    for flip,side,lab in ((False,-1,"sag(top C)"),(True,1,"hog(bot C)")):
        Mo,pl=mk(flip).m_rd(Nk*1e3,n_scan=2500)
        lo,hi=gs.hull_m_at_n(out['N'],out['M'],Nk*1e3)
        g=-lo if side==-1 else hi
        with warnings.catch_warnings():
            warnings.simplefilter("ignore"); att=nm.attained_moment(Nk*1e3,'x',side)
        print(f"{Nk:6d} {lab:11s} {Mo/1e6:9.2f}  ({pl[0]:+.5f},{pl[1]:+.5f})   {g/1e6:9.2f}  {att/1e6 if att is not None else float('nan'):9.2f}   {g/Mo:.4f}")
