"""Closed-form helpers of solver/prestress_transfer.py against the reviewer's hand calculations.
(1) elastic_shortening_loss: one tendon, Ap = 1000 mm2 at e = 100 mm, in a 300x600 concrete section (gross Ac = 180000,
    Ic = 5.4e9), Ec = 35000, Ep = 195000, sigma_p0 = 1300.  Exact transformed-section result, bonded steel replacing concrete:
        k = 1/Ac + e^2/Ic ; F = P0/(1 + (Ep - Ec)*Ap*k/Ec) ; d_sigma = Ep*F*k/Ec
(2) sequential_posttension_loss on the staged-injection section (400x1200, Ecm = 35220.46, tendons 1500 mm2 at
    e = 450, 400, 350 mm below the centroid, jacked to 1300 MPa one at a time, each bonded before the next):
    hand (tests/review/probes/p35_step_losses.py, bars neglected here): see the linear staged model below."""
import inspect, warnings, numpy as np
warnings.simplefilter("ignore")
from gensec.solver import prestress_transfer as PT
print(inspect.signature(PT.elastic_shortening_loss)); print(inspect.signature(PT.sequential_posttension_loss))
Ec, Ep, Ac, Ic, Ap, e, s0 = 35000.0, 195000.0, 180000.0, 5.4e9, 1000.0, 100.0, 1300.0
k = 1 / Ac + e * e / Ic; F = s0 * Ap / (1 + (Ep - Ec) * Ap * k / Ec); hand = Ep * F * k / Ec
r = PT.elastic_shortening_loss(Ec, Ep, Ac, Ic, Ap, e, s0)
print("(1) gensec:", r, "| hand loss", round(hand, 4), "MPa, sigma after", round(s0 - hand, 4))

# (2) staged injection, bars neglected; hand: linear transformed section about the concrete centroid
Ecm = 22000 * 4.8 ** 0.3; A, I = 400.0 * 1200.0, 400.0 * 1200.0 ** 3 / 12; yt = np.array([-450.0, -400.0, -350.0]); Apt = 1500.0
def K(bonded):
    EA = Ecm * A; ES = 0.0; EI = Ecm * I
    for j in bonded:
        EA += (Ep - Ecm) * Apt; ES += (Ep - Ecm) * Apt * yt[j]; EI += (Ep - Ecm) * Apt * yt[j] ** 2
    return np.array([[EA, ES], [ES, EI]])
sig = np.array([s0, 0.0, 0.0])
for j in (1, 2):
    a_, b_ = np.linalg.solve(K(range(j)), [-s0 * Apt, -s0 * Apt * yt[j]])
    for i in range(j): sig[i] += Ep * (a_ + b_ * yt[i])
    sig[j] = s0
print("(2) hand, each tendon bonded before the next jack:", np.round(sig, 3))
try:
    tend = [dict(y=float(y_), Ap=Apt, sigma_p0=s0, bonded_before=(i + 1 if i < 2 else None)) for i, y_ in enumerate(yt)]
    r2 = PT.sequential_posttension_loss(Ecm, 200000.0, Ep, Ac=A, Sc=0.0, Ic=I, tendons=tend)
    print("    gensec:", r2 if not isinstance(r2, dict) else {k_: (np.round(v, 3).tolist() if hasattr(v, "__len__") and not isinstance(v, (str, dict)) else v) for k_, v in r2.items()})
except Exception as ex:
    print("    call failed:", type(ex).__name__, str(ex)[:400])
