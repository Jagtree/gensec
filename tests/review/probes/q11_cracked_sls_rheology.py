"""Same cracked section with a construction history and a declared rheology:
does the SLS walk then use a cracking law?"""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import gs, q09_cracked_sls as Q
from gensec.solver.timeline_run import run_sls
y = Q.Y % {"moduli": "moduli: {base: %r}" % Q.Ecm}
y = y.replace("code: ec2\n", "code: ec2\nschema_version: 1\n", 1)
y = y.replace("demands:\n", """losses_models:
  rheo: {provider: ec2, fck: 30.0, cement_class: N, RH: 70.0, relaxation_class: 2}
zone_rheology:
  base: {model: rheo, age: 28, curing: 3}
demands:
""").replace("combinations:\n  - name: S\n    components: [{ref: G, factor: 1.0}]", """construction_history:
  - load:  {demand: G}
  - point: service
combinations:
  - name: S
    at: service
    history_factors: {G: 1.0}
    components: []""")
try:
    r = run_sls(gs.load(y), n_points=30, biaxial=False)["combinations"][0]["points"]["service"]
    st = r["stages"][-1]; c = st["concrete"]
    print(f"gensec (history + rheology): concrete [{c['sigma_min_MPa']:.2f}, {c['sigma_max_MPa']:.2f}] MPa, rebars {sorted(set(round(e['sigma_MPa'], 1) for e in st['elements']))} MPa, verified = {r['verified']}")
except Exception as e:
    print("refused:", type(e).__name__, str(e)[:600])
ref = Q.reference()
print(f"reference cracked state    : sigma_c = {ref['sigma_c']:.2f} MPa, sigma_s = {ref['sigma_s']:.1f} MPa")
