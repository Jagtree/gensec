"""Physically impossible input values: is each refused, or silently turned into a result?"""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs, s03_moment_curvature as S
base = S.Y
CASES = {
 "negative width B":              ("  B: 300\n", "  B: -300\n"),
 "zero height H":                 ("  H: 500\n", "  H: 0\n"),
 "negative fck":                  ("fck: 30.0", "fck: -30.0"),
 "gamma_c = 0":                   ("gamma_c: 1.5", "gamma_c: 0.0"),
 "gamma_c negative":              ("gamma_c: 1.5", "gamma_c: -1.5"),
 "eps_cu2 positive":              ("eps_cu2: -0.0035", "eps_cu2: 0.0035"),
 "eps_c2 beyond eps_cu2":         ("eps_c2: -0.002", "eps_c2: -0.005"),
 "negative steel fyk":            ("fyk: 450.0", "fyk: -450.0"),
 "Es = 0":                        ("Es: 200000.0", "Es: 0.0"),
 "negative bar diameter":         ("{name: A1, x: 50,  y: 50, diameter: 20,", "{name: A1, x: 50,  y: 50, diameter: -20,"),
 "bar outside the section":       ("{name: A1, x: 50,  y: 50, diameter: 20,", "{name: A1, x: 50,  y: 900, diameter: 20,"),
 "two bars at the same point":    ("{name: A2, x: 117, y: 50,", "{name: A2, x: 50, y: 50,"),
 "k_hardening < 1":               ("k_hardening: 1.0", "k_hardening: 0.5"),
 "eps_su = 0":                    ("eps_su: 0.01", "eps_su: 0.0"),
 "n_fibers_y = 1":                ("n_fibers_y: 250", "n_fibers_y: 1"),
 "demand N = .nan":               ("N_kN: 0.0", "N_kN: .nan"),
 "long_term factor 2.0":          ("long_term_reduction_factor: 0.85", "long_term_reduction_factor: 2.0"),
Mx_kNm: 0.0, My_kNm: 0.0}
for lab, (a, b) in CASES.items():
    assert a in base, lab
    y = base.replace(a, b, 1)
    try:
        res, ctx = gs.verify(y, n_points=40)
        N = np.asarray(ctx["nm"]["N"], float)
        r = res["D"]
        print(f"ACCEPTED  {lab:28s} -> domain N in [{np.nanmin(N)/1e3:.1f}, {np.nanmax(N)/1e3:.1f}] kN, demand verified = {r.get('verified')}")
    except Exception as e:
        print(f"refused   {lab:28s} -> {type(e).__name__}: {str(e)[:110]}")
