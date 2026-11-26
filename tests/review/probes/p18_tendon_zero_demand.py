"""Strand-only slab at zero external demand and at a service-like
demand: strain plane and tendon stress, oracle (own equilibrium solve
on ref_rc.RectRC) vs GenSec solve_equilibrium."""
import sys, os, warnings
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs
from scipy.optimize import fsolve
from ref_rc import Conc, Steel, RectRC
from gensec.solver import FiberSolver
warnings.simplefilter("ignore")
B,H=1200.,200.
tend=Steel(1600/1.15,Es=195000.,eps_ud=0.9*0.035,k=1860/1600,eps_uk=0.035,compression=False)
ref=RectRC(B,H,Conc(45/1.5),[(40.,700.,tend,0.006)],embedded=True)
d=gs.load(open("examples/example_strand_only_slab.yaml").read()); sv=FiberSolver(d["section"])
for (Nk,Mk) in ((0.0,0.0),(0.0,-40.0),(-200.0,-60.0)):
    # oracle M>0 top compressed == GenSec Mx<0
    f=lambda v: [ (ref.resultants(v[0]*1e-3,v[1]*1e-3)[0]-Nk*1e3)/1e3, (ref.resultants(v[0]*1e-3,v[1]*1e-3)[1]-(-Mk)*1e6)/1e6 ]
    sol=fsolve(f,[-0.1,-0.1],xtol=1e-13)*1e-3; eb,et=sol
    e_t=eb+(et-eb)*40/H; sig_o=float(tend.sig(e_t+0.006))
    g=sv.solve_equilibrium(Nk*1e3,Mk*1e6,0.0)
    e0,cx=g["eps0"],g["chi_x"]; eg=e0+cx*(40-sv.y_ref); 
    fr=sv.get_fiber_results(e0,cx,0.0)
    keys=list(fr.keys()) if isinstance(fr,dict) else type(fr)
    print(f"N={Nk} kN Mx={Mk} kNm: oracle eb={eb:+.6e} et={et:+.6e} tendon sec.strain={e_t:+.6e} sigma_p={sig_o:.2f} MPa | gensec conv={g['converged']} bot={e0+cx*(0-sv.y_ref):+.6e} top={e0+cx*(H-sv.y_ref):+.6e} tendon sec.strain={eg:+.6e} sigma_p(law)={float(d['section'].tendons[0].material.stress(eg+0.006)):.2f}")
print("fiber result keys:",keys)
