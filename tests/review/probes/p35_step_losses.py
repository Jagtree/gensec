"""Step-by-step hand values of the staged injection (linear, transformed section):
stress of P1 after P2 is jacked, and after P3 is jacked; two variants for the
bonded steel (displacing concrete or not) and two for what resists a jack
(earlier grouted tendons bonded = physical; or absent)."""
import sys, os
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
Ec = 22000.0 * 4.8 ** 0.3; Es = 200000.0; Ep = 195000.0
B, H, yr = 400.0, 1200.0, 600.0
yt = np.array([150.0, 200.0, 250.0]); Ap = 1500.0; s0 = 1300.0
def stiff(bonded, deduct):
    EA = Ec * B * H; ES = 0.0; EI = Ec * B * H ** 3 / 12
    for (y, A, E) in [(1140.0, 628.0, Es)] + [(yt[j], Ap, Ep) for j in bonded]:
        e = E - (Ec if deduct else 0.0); EA += e * A; ES += e * A * (y - yr); EI += e * A * (y - yr) ** 2
    return np.array([[EA, ES], [ES, EI]])
def dplane(K, j):
    P = s0 * Ap; a, b = np.linalg.solve(K, [-P, -P * (yt[j] - yr)]); return lambda y: a + b * (y - yr)
for deduct in (True, False):
    for resist in ("bonded", "absent"):
        d2 = dplane(stiff([0] if resist == "bonded" else [], deduct), 1)
        d3 = dplane(stiff([0, 1] if resist == "bonded" else [], deduct), 2)
        p1a = s0 + Ep * d2(yt[0]); p1b = p1a + Ep * d3(yt[0]); p2b = s0 + Ep * d3(yt[1])
        print(f"deduct={deduct!s:5} earlier tendons {resist:6}: P1 after P2 jack {p1a:8.2f} | final P1 {p1b:8.2f} P2 {p2b:8.2f}")
print("GenSec driver (ledger):                P1 after P2 jack  1243.41 | final P1  1190.64 P2  1250.56")
print("GenSec bonded view after the fix:                                 | final P1  1195.94 P2  1253.75")
