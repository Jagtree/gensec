"""Pass 12 — last reachable statement: ec2_stress_limits refuses the retired keys 'fck' / 'sigma_c_comp'."""
import sys, os, warnings
warnings.simplefilter("ignore")
H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, H); sys.path.insert(0, os.path.join(H, "..", "oracles"))
from closer import case, save
from gensec.materials.verification_limits import ec2_stress_limits
P = "c24_last"
def _msg(k):
    try: ec2_stress_limits("characteristic", fyk=500.0, **{k: 30.0})
    except ValueError as e: return str(e)
    return ""
for k in ("fck", "sigma_c_comp"):
    case(P, f"ec2_stress_limits with the retired override '{k}' refused", lambda k=k: ec2_stress_limits("characteristic", fyk=500.0, **{k: 30.0}), lambda r: False) if False else case(P, f"ec2_stress_limits with the retired override {k!r} refused (message names it)", lambda k=k: _msg(k), lambda r: "no longer an input" in r)
save(P)
