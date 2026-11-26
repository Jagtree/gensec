"""Diagnosis of s09: what the solver integrates for the steel zone, and which planes the domain keeps."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs, s09_steel_zone as S
from gensec.solver import FiberSolver, NMDiagram
d = gs.load(S.Y); sec = d["section"]; sv = FiberSolver(sec)
for e in (0.002, 0.01, -0.002):
    print(f"uniform strain {e:+.3f}: N = {sv.integrate(e, 0.0, 0.0)[0]/1e3:9.2f} kN (hand: +532.5 / +532.5 / -(17*64500 + 355*1500)/1e3 = -1629.0)")
nmg = NMDiagram(sv)
for a in ("_exg", "_emb", "_eps_max_global", "_eps_min_bulk"):
    if hasattr(nmg, a): print(a, "=", getattr(nmg, a))
# admissibility of the hand ultimate plane: top fibre -3.5 permil, neutral axis 129 mm from the top
chi = -3.5e-3 / 129.0; e0 = -3.5e-3 - chi * (220 - sv.y_ref)
r = sv.integrate(e0, chi, 0.0)
print(f"hand ultimate plane: N = {r[0]/1e3:.2f} kN, M = {r[1]/1e6:.2f} kNm, strains_within_limits = {sv.strains_within_limits(e0, chi, 0.0)}, _admissible = {nmg._admissible(np.array([e0]), np.array([chi]), np.array([0.0])) if hasattr(nmg, '_admissible') else 'n/a'}")
pl = (0.01, 0.0)
print(f"uniform +10 permil: strains_within_limits = {sv.strains_within_limits(0.01, 0.0, 0.0)}")
