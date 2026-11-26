"""q09 section through run_sls with the only form the YAML accepts (a number per zone)."""
import sys, os, warnings, pprint
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import gs, q09_cracked_sls as Q
from gensec.solver.timeline_run import run_sls
ref = Q.reference()
out = run_sls(gs.load(Q.Y % {"moduli": "moduli: {base: %r}" % Q.Ecm}), n_points=30, biaxial=False)
rec = out["combinations"][0]
r = next(iter(rec["points"].values())) if "points" in rec else rec
st = r["stages"][-1]; c = st["concrete"]
print(f"reference cracked state : sigma_c = {ref['sigma_c']:.2f} MPa, sigma_s = {ref['sigma_s']:.1f} MPa (Mcr = 36 kNm, M = 100 kNm)")
print(f"gensec                  : concrete [{c['sigma_min_MPa']:.2f}, {c['sigma_max_MPa']:.2f}] MPa, rebars {sorted(set(round(e['sigma_MPa'], 1) for e in st['elements']))} MPa, verified = {r['verified']}, eta = {r.get('eta')}")
pprint.pprint(st["checks"], width=170)
print("warnings/flags:", {k: v for k, v in r.items() if k not in ("stages",) and not isinstance(v, (list, dict))})
