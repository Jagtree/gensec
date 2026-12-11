"""(1) Section-property report (print_section_properties / write_section_report / info box of plot_section_properties)
    on an L-shaped concrete section (no reinforcement), against hand values.
    L: 300x500 rectangle minus the 200x300 upper-right block -> vertices (0,0)(300,0)(300,200)(100,200)(100,500)(0,500).
      A = 300*200 + 100*300 = 90000 mm2
      x_G = (60000*150 + 30000*50)/90000 = 116.667 ; y_G = (60000*100 + 30000*350)/90000 = 183.333
      Ix_G = 300*200^3/12 + 60000*83.333^2 + 100*300^3/12 + 30000*166.667^2 = 2.0000e8+4.1667e8+2.2500e8+8.3333e8 = 1.6750e9
      Iy_G = 200*300^3/12 + 60000*33.333^2 + 300*100^3/12 + 30000*66.667^2 = 4.5000e8+0.6667e8+0.2500e8+1.3333e8 = 6.7500e8
      Ixy_G = 60000*(33.333)(-83.333) + 30000*(-66.667)(166.667) = -1.6667e8 - 3.3333e8 = -5.0000e8
      principal: I1,2 = (Ix+Iy)/2 +- sqrt(((Ix-Iy)/2)^2 + Ixy^2) = 1.175e9 +- 7.0711e8 -> 1.8821e9, 4.6789e8
      angle of axis 1 from x: 0.5*atan2(-2*Ixy, Ix-Iy) = 0.5*atan2(1e9, 1e9) = 22.5 deg
      radii of gyration: sqrt(1.675e9/9e4) = 136.42 ; sqrt(6.75e8/9e4) = 86.60
(2) _polydraw.polygon_to_path on a polygon with a hole: the filled area of the compound path (even-odd by orientation)
    must be outer - hole: 300x500 with a 100x100 hole -> 140000 mm2 (path sampled on a 1 mm grid)."""
import sys, os, warnings, io, contextlib, tempfile
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from gensec.output import geometry_plot as G, _polydraw as PD
Y = """
code: ec2
output:
  domain_resolution:
    n_points: 50
    n_angles: 36
    n_angles_mx_my: 144
materials:
  conc: {type: concrete, fck: 30.0, gamma_c: 1.5, long_term_reduction_factor: 0.85, n_parabola: 2.0, eps_c2: -0.002, eps_cu2: -0.0035, fctm: 0.0, Ec: 30000.0}
section:
  shape: custom
  params: {exterior: [[0, 0], [300, 0], [300, 200], [100, 200], [100, 500], [0, 500]]}
  bulk_material: conc
  mesh_size: 10
  mesh_method: grid
demands:
  - {name: D, N_kN: -100.0, Mx_kNm: 0.0, My_kNm: 0.0}
"""
if __name__ == "__main__":
    sec = gs.load(Y)["section"]
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        G.print_section_properties(sec)
    txt = buf.getvalue(); print(txt[:3800])
    p = os.path.join(tempfile.mkdtemp(), "rep.txt"); G.write_section_report(sec, p); print("report file equals printed text:", open(p).read().strip() == txt.strip(), "| length", len(open(p).read()))
    fig = G.plot_section_properties(sec); fig = fig if hasattr(fig, "axes") else plt.gcf()
    for ax in fig.axes:
        for t in ax.texts: 
            s = t.get_text()
            if len(s) > 40: print("INFO BOX:", s.replace("\n", " | ")[:900])
        for l in ax.lines:
            x = np.asarray(l.get_xdata(), float); y = np.asarray(l.get_ydata(), float)
            if x.size == 2: print(f"   line ({x[0]:.1f},{y[0]:.1f})-({x[1]:.1f},{y[1]:.1f}) angle {np.degrees(np.arctan2(y[1]-y[0], x[1]-x[0])):.2f} deg label '{l.get_label()[:30]}'")
    from shapely.geometry import Polygon
    from matplotlib.path import Path
    poly = Polygon([(0, 0), (300, 0), (300, 500), (0, 500)], [[(100, 200), (200, 200), (200, 300), (100, 300)]])
    for lab, g in (("hole ccw", poly), ("hole cw", Polygon(poly.exterior.coords, [list(poly.interiors[0].coords)[::-1]])), ("exterior cw", Polygon(list(poly.exterior.coords)[::-1], [poly.interiors[0].coords]))):
        path = PD.polygon_to_path(g)
        xs, ys = np.meshgrid(np.arange(0.5, 300), np.arange(0.5, 500)); pts = np.column_stack([xs.ravel(), ys.ravel()])
        # filled area under matplotlib's non-zero winding rule: signed winding via orientation of sub-paths
        from matplotlib.patches import PathPatch
        fig2, ax2 = plt.subplots(figsize=(3, 5), dpi=100); ax2.set_xlim(0, 300); ax2.set_ylim(0, 500); ax2.axis("off"); fig2.subplots_adjust(0, 0, 1, 1)
        ax2.add_patch(PathPatch(path, fc="k", ec="none", antialiased=False)); fig2.canvas.draw()
        img = np.asarray(fig2.canvas.buffer_rgba())[:, :, 0]; frac = (img < 128).mean(); plt.close(fig2)
        print(f"polygon_to_path ({lab}): rendered filled area = {frac*150000:.0f} mm2 (hand 140000)")
