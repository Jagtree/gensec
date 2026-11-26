"""Cracked service state with the engine's own cracking law injected through the
Python API (the YAML accepts numbers only), against the reviewer's integration (q09)."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs, q09_cracked_sls as Q
from gensec.solver.timeline_run import run_sls
from gensec.materials.service_concrete import ServiceConcrete
law = ServiceConcrete(fcm=Q.fcm, Ecm=Q.Ecm, eps_c1=Q.ec1, eps_cu1=0.0035, fct_eff=Q.fctm, reference_age=28.0)
e = np.array([-1e-3, -2e-4, 5e-5, 8e-5, 1e-4, 5e-4])
print("law check  eps      :", e)
print("  gensec ServiceConcrete:", np.round(law.stress_array(e), 4))
print("  reviewer (3.14)+brittle:", np.round(Q.sig_c(e), 4))
for M in (100.0,):
    d = gs.load((Q.Y % {"moduli": "moduli: {base: %r}" % Q.Ecm}).replace("Mx_kNm: -100.0", "Mx_kNm: -%r" % M))
    d["combinations"][0]["sls"]["moduli"]["base"] = law
    out = run_sls(d, n_points=30, biaxial=False)
    rec = out["combinations"][0]; r = next(iter(rec["points"].values())) if "points" in rec else rec
    st = r["stages"][-1]; c = st["concrete"]
    ref = Q.reference(M * 1e6)
    print(f"M = {M:5.1f} kNm: gensec concrete min {c['sigma_min_MPa']:.3f} MPa, rebars {sorted(set(round(x['sigma_MPa'], 2) for x in st['elements']))} | reference sigma_c {ref['sigma_c']:.3f}, sigma_s {ref['sigma_s']:.2f}, x = {ref['x']:.1f} mm | verified {r['verified']}")
