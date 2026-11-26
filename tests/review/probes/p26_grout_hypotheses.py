"""Linear-elastic independent model of the staged injection example.
Section: 400x1200 concrete Ec (EN 1992-1-1 Table 3.1, fck=40), 628 mm2 bars at
y=1140 (Es=200000), tendons 1500 mm2 at y=150/200/250 (Ep=195000).
G1: N=-420 kN, Mx=-640 kNm about y_ref=600 with Mx = sum F*(y - y_ref).
Strain plane eps(y) = a + b*(y-600).  Two candidate models for the plane on
which tendon k is locked at its grout."""
import numpy as np
Ec = 22000.0 * 4.8 ** 0.3; Es = 200000.0; Ep = 195000.0
B, H, yr = 400.0, 1200.0, 600.0
yt = np.array([150.0, 200.0, 250.0]); Ap = 1500.0; s0 = 1300.0
N_G, M_G = -420e3, -640e6

def stiff(bonded, deduct=True):
    EA = Ec * B * H; ES = 0.0; EI = Ec * B * H ** 3 / 12
    for (y, A, E) in [(1140.0, 628.0, Es)] + [(yt[j], Ap, Ep) for j in bonded]:
        e = E - (Ec if deduct else 0.0)
        EA += e * A; ES += e * A * (y - yr); EI += e * A * (y - yr) ** 2
    return np.array([[EA, ES], [ES, EI]])

def plane(K, N, M):
    a, b = np.linalg.solve(K, [N, M]); return lambda y: a + b * (y - yr)

def force(j, sig):            # compressive action of tendon j on the concrete
    P = sig * Ap; return np.array([-P, -P * (yt[j] - yr)])

for deduct in (True, False):
    print(f"--- bonded steel displaces concrete: {deduct}")
    # physical staged history (increment form)
    sig = np.zeros(3); eps = lambda y: 0.0
    p = plane(stiff([], deduct), *(np.array([N_G, M_G]) + force(0, s0)))   # G1 + P1 jacked, P1 unbonded
    sig[0] = s0; ein = [s0 / Ep - p(yt[0])]
    d = plane(stiff([0], deduct), *force(1, s0))                           # jack P2 against section with P1 bonded
    sig[0] += Ep * d(yt[0]); sig[1] = s0
    p2 = lambda y, p=p, d=d: p(y) + d(y); ein.append(s0 / Ep - p2(yt[1]))
    d3 = plane(stiff([0, 1], deduct), *force(2, s0))                       # jack P3 against section with P1, P2 bonded
    sig[0] += Ep * d3(yt[0]); sig[1] += Ep * d3(yt[1]); sig[2] = s0
    p3 = lambda y: p2(y) + d3(y); ein.append(s0 / Ep - p3(yt[2]))
    print("  physical history : sigma_final", np.round(sig, 2), " eps_init [permil]", np.round(np.array(ein) * 1e3, 5))
    # read-back check of the physical eps_init: all bonded, external = G1 only
    K = stiff([0, 1, 2], deduct)
    rhs = np.array([N_G, M_G]) + sum(force(j, Ep * ein[j]) for j in range(3))
    pr = plane(K, *rhs)
    print("  read-back (physical eps_init, G1 only)   :", np.round([Ep * (ein[j] + pr(yt[j])) for j in range(3)], 2))
    # same read-back with GenSec's eps_init
    g = np.array([6.8616442146526326e-3, 7.384689245775931e-3, 7.77838902215869e-3])
    rhs = np.array([N_G, M_G]) + sum(force(j, Ep * g[j]) for j in range(3))
    pr = plane(K, *rhs)
    print("  read-back (GenSec eps_init,  G1 only)    :", np.round([Ep * (g[j] + pr(yt[j])) for j in range(3)], 2))
    # hypothesis 'double count': at grout k the earlier tendons are in the section with
    # their prestrain AND their effective force is also applied as external demand
    se = [np.array([s0]), np.array([1243.41, s0]), np.array([1190.64, 1250.56, s0])]
    hyp = [ein[0]]
    for k in (1, 2):
        K = stiff(list(range(k + 1)), deduct)
        # unknown: eps_init[k] such that tendon k reads s0;  earlier tendons: prestrain hyp[j] + external force se[k][j]
        x = s0 / Ep
        for _ in range(60):
            rhs = np.array([N_G, M_G]) + sum(force(j, se[k][j]) for j in range(k)) \
                + sum(force(j, Ep * hyp[j]) for j in range(k)) + force(k, Ep * x)
            pk = plane(K, *rhs); x = s0 / Ep - pk(yt[k])
        hyp.append(x)
    print("  'double count' hypothesis eps_init [permil]:", np.round(np.array(hyp) * 1e3, 5))
print("GenSec eps_init [permil]: [6.86164 7.38469 7.77839]   GenSec sigma_eff at last grout: [1190.64 1250.56 1300.]")
