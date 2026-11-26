"""R-54 evidence: area of each material zone after meshing (fibres take the zone of their centroid)."""
import sys, os, io, contextlib, warnings
H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, H); sys.path.insert(0, os.path.join(H, "..", "oracles"))
import numpy as np, gs
with contextlib.redirect_stdout(io.StringIO()):
    import q22_interval_composite as C
for mesh, top in ((10, 770), (50, 770), (50, 790), (100, 760), (100, 780)):
    y = C.Y.replace("mesh_size: 10", f"mesh_size: {mesh}").replace("[[0, 600], [300, 600], [300, 800], [0, 800]]", f"[[0, {top}], [300, {top}], [300, 800], [0, 800]]")
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always"); s = gs.load(y)["section"]
    A = [float(s.A_fibers[s.mat_indices == z].sum()) for z in (0, 1)]
    print(f"mesh {mesh:3d}, topping {800 - top:2d} mm: fibres per zone {np.bincount(s.mat_indices, minlength=2).tolist()}, area {A} (exact {[300.0 * top, 300.0 * (800 - top)]}), warnings {len(w)}")
