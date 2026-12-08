"""Pass 12 — coverage closure of solver/losses.py.
Refusals are checked against the stated condition; the reachable physics branches (uncast zone during an
interval, history solve) are checked against the documented behaviour; guards the timeline cannot reach are
reached by fault injection and listed as such."""
import sys, os, io, copy, contextlib, warnings, types, dataclasses as dc
warnings.simplefilter("ignore")
H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, H); sys.path.insert(0, os.path.join(H, "..", "oracles"))
import numpy as np, gs
from closer import case, save
with contextlib.redirect_stdout(io.StringIO()):
    import q02_interval as Q, q22_interval_composite as C22
import gensec.solver.losses as ls
import gensec.solver.timeline as tlm
from gensec.solver.timeline import ConstructionTimeline
P = "c07_losses"

def run(y):
    d = gs.load(y); sec = d["section"]
    ddb = {x['name']: {'N': x.get('N', 0.0), 'Mx': x.get('Mx', 0.0), 'My': x.get('My', 0.0)} for x in d['demands']}
    tl = ConstructionTimeline.from_block(d['construction_history'], losses_models=d.get('losses_models'),
                                         zone_rheology=d.get('zone_rheology'))
    return tl.resolve(sec, ddb)

Y0 = Q.Y % {"wic": "false"}
d0 = gs.load(Y0); sec0 = d0["section"]
lm0 = next(iter(d0["losses_models"].values()))
lm0 = lm0 if isinstance(lm0, ls.LossModel) else None
if lm0 is None:
    tl0 = ConstructionTimeline.from_block(d0['construction_history'], losses_models=d0.get('losses_models'),
                                          zone_rheology=d0.get('zone_rheology'))
    lm0 = next(v for v in vars(tl0).values() if isinstance(v, dict) and v and isinstance(next(iter(v.values())), ls.LossModel))
    lm0 = next(iter(lm0.values()))

# ---- LossModel validation -------------------------------------------------------------------------------
case(P, "LossModel: provider that is not a RheologicalModel is refused", lambda: dc.replace(lm0, provider="ec2"), "raises:ValueError")
case(P, "LossModel: explicit chi = 2.0 outside (0, 1.5] is refused", lambda: dc.replace(lm0, chi=2.0), "raises:ValueError")
case(P, "LossModel: explicit chi = 0.8 accepted", lambda: dc.replace(lm0, chi=0.8).chi, ("eq", 0.8, 0.0))
case(P, "LossModel: steps not strictly increasing are refused", lambda: dc.replace(lm0, steps=[30.0, 7.0]), "raises:ValueError")

# ---- linearity / sub-quantum helpers --------------------------------------------------------------------
rule = types.SimpleNamespace(covers=lambda t: True, source="test rule")
fake = types.SimpleNamespace(linearity_limit=lambda t: 10.0, declared={"linearity_limit": rule})
case(P, "_check_linearity: zero compression returns without asking the provider", lambda: ls._check_linearity(None, "z", 28.0, 0.0), lambda r: r is None)
case(P, "_check_linearity: provider without a linearity limit returns", lambda: ls._check_linearity(types.SimpleNamespace(linearity_limit=lambda t: None), "z", 28.0, -20.0), lambda r: r is None)
def _lin():
    try: ls._check_linearity(fake, "z", 28.0, -20.0)
    except ValueError as e: return str(e)
    return ""
case(P, "_check_linearity: 20 MPa > declared limit 10 MPa refused, message names the declared rule", _lin, lambda r: "declared by the analyst: test rule" in r)
case(P, "_check_subquantum: empty increment list returns", lambda: ls._check_subquantum([], "x"), lambda r: r is None)

# ---- zone / tendon look-ups -----------------------------------------------------------------------------
d22 = gs.load(C22.Y); sec22 = d22["section"]
case(P, "_zone_material(1) returns the topping material (c2, fck 30)", lambda: ls._zone_material(sec22, 1), lambda r: r is sec22.bulk_materials[0][1])
case(P, "_zone_material(0) returns the bulk material", lambda: ls._zone_material(sec22, 0), lambda r: r is sec22.bulk_material)
case(P, "_fpk_by_name of an unknown tendon returns None", lambda: ls._fpk_by_name(sec0, "nope"), lambda r: r is None)
case(P, "_apply_bulk_delta with an all-zero delta returns the same state object", lambda: ls._apply_bulk_delta("STATE", np.zeros((2, 3))), lambda r: r == "STATE")

# ---- timeline-level refusals ---------------------------------------------------------------------------
case(P, "interval with an ungrouted (unbonded) tendon -> NotImplementedError (beam-level quantity)",
     lambda: run(Y0.replace("  - grout:  {tendons: [P1]}\n", "")), "raises:NotImplementedError")
Ysteps = Y0.replace("    relaxation_reduction: 0.8", "    relaxation_reduction: 0.8\n    steps: [10, 20000]")
case(P, "interval steps outside (0, T) are refused", lambda: run(Ysteps), "raises:ValueError")
Ytop = C22.Y.replace("        topping: {model: r2, age: 7, curing: 3}\n", "")
case(P, "two-zone interval, topping cast but given no loss model -> refused (it restrains the creeping zone)",
     lambda: run(Ytop), "raises:ValueError")
Yuncast = Ytop.replace("  - cast:  {zone: topping, datum: auto}\n  - point: t0\n", "  - point: t0\n").replace(
    "  - point: t1\n", "  - point: t1\n  - cast:  {zone: topping, datum: auto}\n")
def _uncast():
    r = run(Yuncast); trs = [t for v in r.losses_trace.values() for t in v]; return len(trs)
case(P, "two-zone interval before the topping is cast: base creeps, topping placeholder (runs)", _uncast, lambda r: r >= 1)

# ---- rebar not embedded / inactive skipped in the AAEM element list -------------------------------------
Yreb = Y0.replace("  tendons:\n", "  rebars:\n    - {name: Rx, y: 40, x: 150, As: 500, material: bs, embedded: false}\n  tendons:\n").replace(
    "materials:\n", "materials:\n  bs: {type: steel, fyk: 450.0, gamma_s: 1.15, Es: 200000.0, k_hardening: 1.0, eps_su: 0.01, eps_uk: 0.01, works_in_compression: true}\n")
case(P, "interval with a non-embedded rebar: rebar skipped by the AAEM element list (runs)", lambda: len(run(Yreb).losses_trace), lambda r: r >= 1)

# ---- fault injection: guards the loader / timeline cannot reach -----------------------------------------
def inject(attr, repl, thunk, mod=ls):
    old = getattr(mod, attr); setattr(mod, attr, repl)
    try: return thunk()
    finally: setattr(mod, attr, old)
ts = ls._tendon_steel
case(P, "[fault] tendon steel with Ep = 0 -> refused", lambda: inject("_tendon_steel", lambda t: {**ts(t), "Ep": 0.0}, lambda: run(Y0)), "raises:ValueError")
case(P, "[fault] tendon steel without f_pk -> refused", lambda: inject("_tendon_steel", lambda t: {**ts(t), "f_pk": None}, lambda: run(Y0)), "raises:ValueError")
el = ls.expand_losses
def drop_age(*a, **k):
    k = dict(k); k["zone_ages_t0"] = {}; return el(*a, **k)
case(P, "[fault] zone with a loss model but no age at t0 -> refused", lambda: inject("expand_losses", drop_age, lambda: run(Y0)), "raises:ValueError")
cil = ls.compute_interval_losses
def future_hist(*a, **k):
    k = dict(k); k["history"] = {0: [(1e6, np.zeros(3))]}; return cil(*a, **k)
case(P, "[fault] stress history dated after the interval start -> refused (causality)", lambda: inject("compute_interval_losses", future_hist, lambda: run(Y0)), "raises:ValueError")
class NoConv(ls.FiberSolver):
    def solve_equilibrium(self, *a, **k):
        r = super().solve_equilibrium(*a, **k); r = dict(r); r["converged"] = False; return r
case(P, "[fault] service solve at the interval start not converged -> refused", lambda: inject("FiberSolver", NoConv, lambda: run(Y0)), "raises:ValueError")
def hist_fail():
    n = {"k": 0}
    class Second(ls.FiberSolver):
        def solve_equilibrium(self, *a, **k):
            r = dict(super().solve_equilibrium(*a, **k)); n["k"] += 1
            if n["k"] >= 2 and abs(a[0] - (-1e3)) < 1.0: r["converged"] = False
            return r
    try: inject("FiberSolver", Second, lambda: X06g(True))
    except ValueError as e: return str(e)
    return ""
with contextlib.redirect_stdout(io.StringIO()):
    import x06_load_between_intervals as X06
X06g = X06.gensec
case(P, "[fault] history-demand solve not converged -> refused (load cannot be dated)", hist_fail, lambda r: "last synchronised" in r)
def unb(*a, **k):
    st = a[1]; b = np.array(st.bonded, dtype=bool).copy(); b[:] = False
    try: st2 = dc.replace(st, bonded=b)
    except Exception: st2 = copy.copy(st); object.__setattr__(st2, "bonded", b)
    return cil(a[0], st2, *a[2:], **k)
case(P, "[fault] active tendon unbonded at the interval (timeline refuses earlier) -> NotImplementedError", lambda: inject("compute_interval_losses", unb, lambda: run(Y0)), "raises:NotImplementedError")
def with_mod(*a, **k):
    k = dict(k); k["moduli"] = {("zone", 0): 30000.0}; return el(*a, **k)
def _cov():
    r = inject("expand_losses", with_mod, lambda: run(Y0)); return [float(t.d_sigma_p["P1"]) for v in r.losses_trace.values() for t in v]
case(P, "[API] explicit modulus for the creeping zone (timeline never passes 'moduli'): zone skipped from the derived set (runs)", _cov, lambda r: len(r) >= 1 and all(np.isfinite(r)))
save(P)
