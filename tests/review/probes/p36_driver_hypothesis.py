"""R-19, cause.  Hypothesis: in the driver an earlier-grouted tendon enters the
resisting view at zero total strain (eps_init = -plane), so a later jack puts it
at negative strain, where a tendon declared `works_in_compression: false` has no
stiffness; only the displaced concrete (-Ec*Ap) remains.  Hand model: bonded
tendon j contributes (k*Ep - Ec)*Ap, with k = 0 (hypothesis) or k = 1 (physical)."""
import numpy as np
Ec = 22000.0 * 4.8 ** 0.3; Es = 200000.0; Ep = 195000.0
B, H, yr = 400.0, 1200.0, 600.0
yt = np.array([150.0, 200.0, 250.0]); Ap = 1500.0; s0 = 1300.0
def stiff(bonded, k):
    EA = Ec * B * H; ES = 0.0; EI = Ec * B * H ** 3 / 12
    for (y, A, E) in [(1140.0, 628.0, Es - Ec)] + [(yt[j], Ap, k * Ep - Ec) for j in bonded]:
        EA += E * A; ES += E * A * (y - yr); EI += E * A * (y - yr) ** 2
    return np.array([[EA, ES], [ES, EI]])
def dplane(K, j):
    P = s0 * Ap; a, b = np.linalg.solve(K, [-P, -P * (yt[j] - yr)]); return lambda y: a + b * (y - yr)
for k, lab in ((0.0, "bonded tendon = hole only (hypothesis)"), (1.0, "bonded tendon = Ep - Ec (physical)   ")):
    d2 = dplane(stiff([0], k), 1); d3 = dplane(stiff([0, 1], k), 2)
    p1a = s0 + Ep * d2(yt[0])
    print(f"{lab}: P1 after P2 jack {p1a:8.2f} | final P1 {p1a + Ep * d3(yt[0]):8.2f}  P2 {s0 + Ep * d3(yt[1]):8.2f}")
print("GenSec driver (ledger)                : P1 after P2 jack  1243.41 | final P1  1190.64  P2  1250.56")
