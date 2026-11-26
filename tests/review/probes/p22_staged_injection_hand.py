"""Staged injection (stress/grout one tendon at a time): linear-elastic hand
calculation on the transformed section vs GenSec's ledger and vs the
read-back of the tendon stress in the final bonded section."""
import warnings, numpy as np
warnings.simplefilter("ignore")
from gensec.io_yaml import load_yaml
from gensec.solver.timeline import ConstructionTimeline

Ec = 22000.0 * ((40 + 8) / 10) ** 0.3       # EN 1992-1-1 Table 3.1
Es, Ep = 200000.0, 195000.0
B, H = 400.0, 1200.0
bars = [(1140.0, 628.0, Es)]
tend = {"P1": 150.0, "P2": 200.0, "P3": 250.0}; Ap = 1500.0; s0 = 1300.0

def props(bonded, deduct):
    """EA, ES (about y=0), EI of the transformed section."""
    EA = Ec * B * H; ES = Ec * B * H * H / 2; EI = Ec * B * H ** 3 / 3
    for y, A, E in bars:
        EA += (E - Ec) * A; ES += (E - Ec) * A * y; EI += (E - Ec) * A * y * y
    for n, y in tend.items():
        if n in bonded:
            e = Ep - (Ec if deduct else 0.0)
            EA += e * Ap; ES += e * Ap * y; EI += e * Ap * y * y
    return EA, ES, EI

def dstrain(F_at, bonded, deduct):
    """strain increment eps(y)=a+b*y for a compressive force s0*Ap at y=F_at."""
    EA, ES, EI = props(bonded, deduct)
    Nn = -s0 * Ap; Mo = Nn * F_at            # moment about y=0
    a, b = np.linalg.solve([[EA, ES], [ES, EI]], [Nn, Mo])
    return lambda y: a + b * y

for deduct in (True, False):
    d2 = dstrain(tend["P2"], {"P1"}, deduct)
    d3 = dstrain(tend["P3"], {"P1", "P2"}, deduct)
    hand = {"P1": s0 + Ep * (d2(150.0) + d3(150.0)),
            "P2": s0 + Ep * d3(200.0), "P3": s0}
    print(f"hand (bonded tendon displaces concrete={deduct}):",
          {k: round(v, 3) for k, v in hand.items()})

d = load_yaml("examples/example_staged_injection.yaml")
ddb = {x['name']: {'N': x.get('N', 0.0), 'Mx': x.get('Mx', 0.0), 'My': x.get('My', 0.0)} for x in d['demands']}
tl = ConstructionTimeline.from_block(d['construction_history'])
res = tl.resolve(d['section'], ddb)
led = res.ledger
print([a for a in dir(led) if not a.startswith('_')])
for ev in range(0, 10):
    for t in tend:
        c = led.at(ev, t)
        if c is not None:
            print(ev, t, {k: getattr(c, k) for k in dir(c) if not k.startswith('_') and not callable(getattr(c, k))})
