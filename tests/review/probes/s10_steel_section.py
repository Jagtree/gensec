"""All-steel sections (bulk material = steel), closed-form plastic resistance.
(a) plate 150 x 10, fy = 355, gamma = 1: N_pl = +/-532.5 kN ; M_pl = fy*b*h^2/4 = 355*150*100/4 = 1.331 kNm
(b) I section via shape 'h': bf = 200, tf = 15 (top and bottom), web 9 x 270 (h = 300):
    A = 2*3000 + 2430 = 8430 mm2 -> N_pl = 2992.7 kN
    W_pl = 200*15*285 + 9*270^2/4 = 855000 + 164025 = 1.019025e6 mm3 -> M_pl = 361.75 kNm
    interaction at N = 0.5 N_pl (axial force taken by the web first: web capacity 862.7 kN < 1496.3,
    so the neutral axis is in the flange) -- reference from the reviewer's strip integration below."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs
MAT = "plate: {type: steel, fyk: 355.0, gamma_s: 1.0, Es: 210000.0, k_hardening: 1.0, eps_su: 0.05, eps_uk: 0.05, works_in_compression: true}"
def Y(shape, params, mesh):
    return f"""
code: ec2
output:
  domain_resolution:
    n_points: 50
    n_angles: 36
    n_angles_mx_my: 144
materials:
  {MAT}
section:
  shape: {shape}
  params: {params}
  bulk_material: plate
  mesh_size: {mesh}
  mesh_method: grid
demands:
  - {{name: D, N_kN: 0.0, Mx_kNm: 1.0, My_kNm: 0.0}}
"""
def ref_I(N):
    # rigid-plastic: stress +/- fy about a plastic neutral axis at depth y0; strips of the I section
    ys = (np.arange(30000) + 0.5) * 0.01; w = np.where((ys < 15) | (ys > 285), 200.0, 9.0); dA = w * 0.01
    best = None
    for y0 in np.linspace(0, 300, 30001):
        s = np.where(ys > y0, -355.0, 355.0)
        n = np.sum(s * dA)
        if best is None or abs(n - N) < best[0]:
            best = (abs(n - N), abs(np.sum(s * dA * (ys - 150.0))))
    return best[1]
if __name__ == "__main__":
    for lab, y, Npl, Mpl in (("plate 150x10", Y("rect", "{B: 150, H: 10}", 0.5), 532.5e3, 1.33125e6),
                             ("I 200x300", Y("h", "{bf: 200, hf_top: 15, hf_bot: 15, bw: 9, hw: 270}", 3), 8430 * 355.0, 1.019025e6 * 355.0)):
        try:
            res, ctx = gs.verify(y, n_points=200)
            N = np.asarray(ctx["nm"]["N"]); M = np.asarray(ctx["nm"]["M"])
            a = ctx["nm_gen"].attained_moment(0.0, direction='x', side=1); a = a[0] if isinstance(a, (tuple, list)) else a
            print(f"{lab}: N range [{N.min()/1e3:.1f}, {N.max()/1e3:.1f}] kN (hand +/-{Npl/1e3:.1f}) | hull max |M| {np.abs(M).max()/1e6:.3f} kNm, attained at N=0 {a/1e6:.3f} (hand M_pl {Mpl/1e6:.3f})")
            if lab.startswith("I"):
                Nq = -0.5 * Npl
                a2 = ctx["nm_gen"].attained_moment(Nq, direction='x', side=1); a2 = a2[0] if isinstance(a2, (tuple, list)) else a2
                print(f"   at N = -0.5 N_pl: attained {a2/1e6:.2f} kNm | rigid-plastic reference {ref_I(Nq)/1e6:.2f} kNm")
        except Exception as e:
            print(f"{lab}: error {type(e).__name__}: {str(e)[:400]}")
