"""A reinforcing bar placed outside the concrete outline (section of s03, 300x500): A1 moved from y = 50 to y = 900
(a plausible typing error for 90).  Sagging resistance at N = 0 from GenSec, with and without the error."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs, s03_moment_curvature as S
for lab, y in (("as declared (all bars at y = 50)", S.Y), ("A1 at y = 900, outside the 500 mm deep section", S.Y.replace("{name: A1, x: 50,  y: 50, diameter: 20,", "{name: A1, x: 50,  y: 900, diameter: 20,", 1)),
               ("B = -300", S.Y.replace("  B: 300\n", "  B: -300\n", 1))):
    try:
        res, ctx = gs.verify(y, n_points=100)
        a = [ctx["nm_gen"].attained_moment(0.0, direction='x', side=s) for s in (-1, 1)]; a = [x[0] if isinstance(x, (tuple, list)) else x for x in a]
        sec = ctx["data"]["section"]
        print(f"{lab}: accepted; attained moments at N = 0: {a[0]/1e6:.1f} / {a[1]/1e6:.1f} kNm; x range of fibres [{np.min(sec.x_fibers):.0f}, {np.max(sec.x_fibers):.0f}]")
    except Exception as e:
        print(f"{lab}: {type(e).__name__}: {str(e)[:200]}")
