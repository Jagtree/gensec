"""attained_moment on the MONOLITHIC plain-concrete section 300x800 (fcd = 17, no tension, no steel)
against statics.  Rectangular-parabolic block at eps_cu2: resultant 0.8095*fcd*b*x at 0.416*x from the
compressed face:  x = N/(0.8095*17*300),  M = N*(400 - 0.416*x)."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs, q30_staged_uls as Q
i = Q.Y.index("construction_history:")
res0, ctx = gs.verify(Q.Y[:i].replace("schema_version: 1\n", ""), n_points=200)
nmg = ctx["nm_gen"]
print("chi_max attributes:", {a: getattr(nmg, a) for a in dir(nmg) if "chi" in a.lower() and not callable(getattr(nmg, a))})
for N in (200e3, 500e3, 1000e3, 2000e3):
    x = N / (0.8095 * 17 * 300); Mh = N * (400 - 0.416 * x)
    out = []
    for n_chi in (200, 2000):
        a = nmg.attained_moment(-N, direction='x', side=1, n_chi=n_chi)
        out.append(a[0] if isinstance(a, (tuple, list)) else a)
    print(f"N = -{N/1e3:.0f} kN: statics M = {Mh/1e6:7.1f} kNm (x = {x:.0f} mm, chi_u = {3.5e-3/x:.2e}) | attained n_chi=200: {out[0]/1e6:7.1f}, n_chi=2000: {out[1]/1e6:7.1f} | ratio {out[0]/Mh:.3f}")
