"""(1) Tolerances.from_mapping: unknown keys, non-positive and non-numeric values.
(2) Early-age concrete, EN 1992-1-1 3.1.2(5)-(6): fcm(t) = beta_cc(t) fcm, beta_cc = exp(s(1 - sqrt(28/t))), s = 0.25 (class N);
    fck(t) = fcm(t) - 8 for 3 < t < 28 d ; 3.1.3(3): Ecm(t) = (fcm(t)/fcm)^0.3 Ecm.  C40 at t = 7 d:
    beta_cc = exp(0.25*(1-2)) = 0.7788 ; fcm(7) = 37.38 ; fck(7) = 29.38 ; Ecm(7) = 0.7788^0.3 * 35220 = 32675 MPa."""
import warnings; warnings.simplefilter("ignore")
import numpy as np
from gensec import tolerances as T
for m in ({"prestress": {"grout_readback_rel": 1e-6}}, {"prestress": {"grout_readback_rell": 1e-6}}, {"prestress": {"grout_readback_rel": -1.0}}, {"prestress": {"grout_readback_rel": 0.0}},
          {"prestress": {"grout_readback_rel": "abc"}}, {"equilibrium": {"max_iter": 0}}, {"equilibrium": {"force_rel": 0.5}}, {"equilibrium": {"force_rel": float("nan")}}):
    try:
        t = T.Tolerances.from_mapping(m); k = list(m)[0] + "_" + list(m[list(m)[0]])[0]
        print(m, "-> accepted:", getattr(t, k, "?"))
    except Exception as e: print(m, "-> refused:", str(e)[:130])
from gensec.materials import ec2_properties as P
for cls in ("EC2EarlyAgeConcrete",):
    try:
        c = P.EC2EarlyAgeConcrete(7.0, fck=40.0)
        print({k: (round(float(v), 3) if isinstance(v, (int, float, np.floating)) else v) for k, v in vars(c).items() if not k.startswith("_")})
    except Exception as e:
        print("EC2EarlyAgeConcrete(7, fck=40):", type(e).__name__, str(e)[:300])
print("hand: fcm(7) = 37.38, fck(7) = 29.38, Ecm(7) = 32675")
