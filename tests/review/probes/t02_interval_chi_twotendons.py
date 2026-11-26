"""(1) Ageing coefficient options on the concentric case: chi = lump (0.8), from_J, 1.0, 0.5; hand (5.46) generalised:
    d_sigma = [eps_cs*Ep + 0.8*d_pr + alpha*phi*|sigma_c|] / [1 + alpha*(Ap/Ac)*(1 + chi*phi)]
(2) Two tendons of 500 mm2 at y = 100 and y = 200 (symmetric about the centroid) stressed and grouted together:
    no curvature, so each must lose exactly what the single centred 1000 mm2 tendon loses."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs, q02_interval as Q
from gensec.solver.timeline import ConstructionTimeline
from q04_interval_hand import HAND, ecs, dpr, phi, Ep, Ecm
def run(y):
    d = gs.load(y); sec = d["section"]
    ddb = {x['name']: {'N': x.get('N', 0.0), 'Mx': x.get('Mx', 0.0), 'My': x.get('My', 0.0)} for x in d['demands']}
    tl = ConstructionTimeline.from_block(d['construction_history'], losses_models=d.get('losses_models'), zone_rheology=d.get('zone_rheology'))
    res = tl.resolve(sec, ddb)
    return [res.losses_trace[k][0] for k in sorted(res.losses_trace)][-1]
base = Q.Y % {"wic": "false"}
for chi in ("lump", "from_J", "1.0", "0.5"):
    try:
        tr = run(base.replace("chi: lump", f"chi: {chi}"))
        sc = abs(tr.sigma_c_tendon["P1"]); c = tr.chi[0] if hasattr(tr, "chi") else float("nan")
        hand = (ecs * Ep + 0.8 * dpr + (Ep / Ecm) * phi * sc) / (1 + (Ep / Ecm) * (1000 / 89000) * (1 + c * phi))
        print(f"chi = {chi:7s}: gensec chi used {c}, loss {-tr.d_sigma_p['P1']:.2f} MPa | (5.46) with that chi and gensec's sigma_c: {hand:.2f}")
    except Exception as e:
        print(f"chi = {chi}: {type(e).__name__}: {str(e)[:200]}")
two = base.replace("    - {name: P1, y: 150, x: 150, Ap: 1000, material: strand, eps_pe: 0.0, bonded: true, embedded: true}",
                   "    - {name: P1, y: 100, x: 150, Ap: 500, material: strand, eps_pe: 0.0, bonded: true, embedded: true}\n    - {name: P2, y: 200, x: 150, Ap: 500, material: strand, eps_pe: 0.0, bonded: true, embedded: true}")
two = two.replace("{tendons: [P1], sigma_p0: 1300.0}", "{tendons: [P1, P2], sigma_p0: 1300.0}").replace("grout:  {tendons: [P1]}", "grout:  {tendons: [P1, P2]}")
tr = run(two)
print("two symmetric tendons: losses", {k: round(-v, 3) for k, v in tr.d_sigma_p.items()}, "| single centred tendon: 187.17 | curvature increment:", tr.u[1] if hasattr(tr, "u") else None)
print("stresses at the start of the interval:", {k: round(v, 2) for k, v in tr.sigma_p0.items()},
      "| hand, P1 jacked first then shortened by the P2 jack (tendon-free section, Ecm): 1300 - 195000*(650e3/90000 - 650e3*50*50/6.75e8)/35220 = %.2f" % (1300 - 195000 * (650e3 / 90000 - 650e3 * 50 * 50 / 6.75e8) / 35220.46))
