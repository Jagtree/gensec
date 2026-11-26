"""Section properties against closed forms (all lengths mm).

rect 300x500:  A = 150000; Ix = 300*500^3/12 = 3.125e9; Iy = 500*300^3/12 = 1.125e9;
               W_x = Ix/250 = 1.25e7; Z_x = b h^2/4 = 1.875e7; Z_y = h b^2/4 = 1.125e7;
               kern = rhombus with half-diagonals b/6 = 50 and h/6 = 83.33;
               I_t = b^3 h [1/3 - 0.21 (b/h)(1 - b^4/(12 h^4))] = 2.818e9 (Roark / Timoshenko)
tee  bf=600 hf=100 bw=200 hw=400 (flange on top):  A = 140000; yg = (80000*200 + 60000*450)/140000 = 307.143;
               Ix = 200*400^3/12 + 80000*107.143^2 + 600*100^3/12 + 60000*142.857^2 = 3.2595e9;
               plastic axis at y = 350 (A/2 = 70000 = flange 60000 + 50 mm of web);
               Z_x = 60000*100 + 200*50*25 + 200*350*175 = 1.850e7
L 200x200x20 (custom): A = 7600; xg = yg = 57.368; Ix = Iy = 2.88007e7; Ixy = -1.70527e7;
               principal I = Ix -/+ Ixy = 4.5853e7 / 1.1748e7 at 45 degrees
circle D = 400: A = pi*200^2 = 125663.7; I = pi*400^4/64 = 1.256637e9; Z = D^3/6 = 1.0667e7
annulus 400/300: A = pi*(400^2-300^2)/4 = 54977.9; I = pi*(400^4-300^4)/64 = 8.59029e8
box B=400 H=600 tw=50 tf=80: A = 400*600 - 300*440 = 108000; Ix = 400*600^3/12 - 300*440^3/12 = 5.0704e9"""
import sys, os, warnings
warnings.simplefilter("ignore")
import numpy as np
from gensec.geometry import primitives as prim
from gensec.geometry.properties import compute_section_properties, compute_kern_polygon
rows = []
def chk(name, got, exp, tol=1e-6):
    rows.append((name, got, exp, abs(got - exp) <= tol * max(1.0, abs(exp))))
p = compute_section_properties(prim.rect_poly(300, 500), compute_plastic=True)
for k, e in (("area", 150000), ("Ix", 3.125e9), ("Iy", 1.125e9), ("W_x_top", 1.25e7), ("W_y_left", 7.5e6), ("Z_x", 1.875e7), ("Z_y", 1.125e7), ("yg", 250), ("xg", 150)):
    chk("rect." + k, getattr(p, k), e)
chk("rect.I_t", p.I_t if p.I_t is not None else float("nan"), 300 ** 3 * 500 * (1 / 3 - 0.21 * 0.6 * (1 - 0.6 ** 4 / 12)), 5e-3)
kern = compute_kern_polygon(prim.rect_poly(300, 500), p)
kc = np.asarray(kern.exterior.coords if hasattr(kern, "exterior") else kern)
chk("rect.kern half-diagonal x", float(np.max(kc[:, 0]) - p.xg), 50.0); chk("rect.kern half-diagonal y", float(np.max(kc[:, 1]) - p.yg), 500 / 6)
chk("rect.kern area", float(0.5 * abs(np.dot(kc[:-1, 0], kc[1:, 1]) - np.dot(kc[1:, 0], kc[:-1, 1]))), 2 * 50 * 500 / 6)
p = compute_section_properties(prim.tee_poly(600, 100, 200, 400), compute_plastic=True)
Ix = 200 * 400 ** 3 / 12 + 80000 * (307.142857 - 200) ** 2 + 600 * 100 ** 3 / 12 + 60000 * (450 - 307.142857) ** 2
ys = [c[1] for c in prim.tee_poly(600, 100, 200, 400).exterior.coords]
print("tee y range:", min(ys), max(ys), "| flange at top:", max(c[0] for c in prim.tee_poly(600, 100, 200, 400).exterior.coords if c[1] == max(ys)) - min(c[0] for c in prim.tee_poly(600, 100, 200, 400).exterior.coords if c[1] == max(ys)))
for k, e in (("area", 140000), ("yg", min(ys) + 307.142857), ("Ix", Ix), ("Z_x", 1.85e7), ("W_x_bot", Ix / 307.142857), ("W_x_top", Ix / 192.857143)):
    chk("tee." + k, getattr(p, k), e)
L = prim.custom_poly([[0, 0], [200, 0], [200, 20], [20, 20], [20, 200], [0, 200]])
p = compute_section_properties(L, compute_plastic=True)
for k, e in (("area", 7600), ("xg", 57.368421), ("yg", 57.368421), ("Ix", 2.880070e7), ("Ixy", -1.705263e7), ("I_xi", 4.585333e7), ("I_eta", 1.174807e7)):
    chk("L." + k, getattr(p, k), e, 2e-6)
print("L alpha [deg]:", np.degrees(p.alpha), "| is_convex:", p.is_convex)
for n in (8, 32):
    p = compute_section_properties(prim.circle_poly(400, segments_per_quadrant=n), compute_plastic=True)
    print(f"circle D=400, {n} segments/quadrant: A = {p.area:.1f} (pi r^2 = 125663.7, ratio {p.area/125663.706:.5f}); Ix = {p.Ix:.5e} (1.256637e9, ratio {p.Ix/1.2566371e9:.5f}); Z_x = {p.Z_x:.4e} (1.0667e7, ratio {p.Z_x/(400**3/6):.5f})")
p = compute_section_properties(prim.annulus_poly(400, 300, segments_per_quadrant=32))
print(f"annulus 400/300, 32 seg: A ratio {p.area/54977.871:.5f}, I ratio {p.Ix/8.590292e8:.5f}")
p = compute_section_properties(prim.box_poly(400, 600, 50, 80), compute_plastic=True)
chk("box.area", p.area, 108000); chk("box.Ix", p.Ix, 400 * 600 ** 3 / 12 - 300 * 440 ** 3 / 12)
chk("box.Z_x", p.Z_x, 400 * 600 ** 2 / 4 - 300 * 440 ** 2 / 4)
for r in rows:
    print(f"{'ok ' if r[3] else 'BAD'} {r[0]:28s} gensec {r[1]:.6e}  closed form {r[2]:.6e}")
