"""Tendon / rebar spec: unknown keys and silent defaults; effect on M_Rd."""
import sys, os, warnings
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import gs
from gensec.solver import FiberSolver, NMDiagram
warnings.simplefilter("ignore")
src=open("examples/example_strand_only_slab.yaml").read()
def mrd(text,label):
    try:
        d=gs.load(text)
    except Exception as e:
        print(f"{label:55s} refused: {str(e).splitlines()[0][:110]}"); return
    t=d["section"].tendons[0]; nm=NMDiagram(FiberSolver(d["section"])); out=nm.generate(n_points=100)
    lo,hi=gs.hull_m_at_n(out["N"],out["M"],0.0)
    print(f"{label:55s} accepted: bonded={t.bonded} eps_pe={t.eps_pe} embedded={t.embedded}  M_Rd(N=0) sagging = {-lo/1e6:.2f} kNm")
mrd(src,"as shipped (bonded: true, eps_pe: 0.0060)")
mrd(src.replace("bonded: true","bonded: false"),"bonded: false")
mrd(src.replace("bonded: true","bounded: false"),"typo 'bounded: false'")
mrd(src.replace("eps_pe: 0.0060","eps_p: 0.0060"),"typo 'eps_p: 0.0060'")
mrd(src.replace("      eps_pe: 0.0060      # effective prestrain after losses (tension +)\n",""),"eps_pe omitted")
mrd(src.replace("eps_pe: 0.0060","eps_pe: 6.0"),"eps_pe: 6.0 (per-mille typed as number)")
mrd(src.replace("Ap: 700","Ap: 700\n      sigma_pe: 1170"),"extra key sigma_pe: 1170")
