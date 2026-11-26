"""TabulatedRheologicalModel: a compliance table J(t, t') declared by the user.
Table built from J = (1 + 2*(1 - exp(-(t - t')/100)))/30000 on t' = [7, 28, 90], t = [7, 28, 90, 365, 3650, 36500].
At the nodes the model must return the table; between nodes an interpolation (reported, compared with the
generating function); outside the table a refusal unless `extrapolate` is declared."""
import warnings, inspect; warnings.simplefilter("ignore")
import numpy as np
from gensec.materials.rheology import TabulatedRheologicalModel
tp = np.array([7.0, 28.0, 90.0]); t = np.array([7.0, 28.0, 90.0, 365.0, 3650.0, 36500.0])
f = lambda tt, a: (1 + 2 * (1 - np.exp(-(tt - a) / 100.0))) / 30000.0 if tt >= a else np.nan
tab = np.array([[f(tt, a) for tt in t] for a in tp])
print("table shape (t' x t):", tab.shape)
for shape_lab, T_ in (("rows = t'", tab), ("rows = t", tab.T)):
    try:
        m = TabulatedRheologicalModel(tp, t, T_)
        print(f"accepted with {shape_lab}")
        for (tt, a) in ((365.0, 28.0), (3650.0, 90.0), (200.0, 28.0), (365.0, 50.0), (50000.0, 28.0), (20.0, 28.0)):
            try: print(f"   J({tt}, {a}) = {float(m.J(tt, a)):.6e} | generating function {f(tt, a):.6e}")
            except Exception as e: print(f"   J({tt}, {a}): {type(e).__name__}: {str(e)[:120]}")
        break
    except Exception as e:
        print(f"refused with {shape_lab}: {type(e).__name__}: {str(e)[:200]}")
