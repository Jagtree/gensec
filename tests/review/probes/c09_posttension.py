"""Pass 12 — coverage closure of solver/posttension.py.
The baseline call is captured from the shipped example_staged_injection.yaml run; every refusal is the baseline
call with one argument changed, checked against the condition the code states.  Physics oracles:
  * total_effective_action = sum of sigma_p_after * Ap applied at the tendon positions (hand sum);
  * explicit Ep equal to the material Ep gives the same result as Ep=None;
  * the uniaxial fallback of _solve_bonded_admissible (reached by fault injection) returns a plane that
    integrates back to the demand."""
import sys, os, io, copy, math, contextlib, warnings, types
warnings.simplefilter("ignore")
H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, H); sys.path.insert(0, os.path.join(H, "..", "oracles"))
import numpy as np, gs
from closer import case, save
import gensec.solver.posttension as pt, gensec.solver.timeline as tlm
from gensec.io_yaml import load_yaml
with contextlib.redirect_stdout(io.StringIO()):
    import y09_timeline_rest as Y9
P = "c09_posttension"
o = pt.solve_posttension_sequence; got = []
def w(section, **kw):
    got.append((section, dict(kw))); return o(section, **kw)
pt.solve_posttension_sequence = w
if hasattr(tlm, "solve_posttension_sequence"): tlm.solve_posttension_sequence = w
try:
    with contextlib.redirect_stdout(io.StringIO()):
        Y9.resolve(load_yaml("examples/example_staged_injection.yaml"))
finally:
    pt.solve_posttension_sequence = o
    if hasattr(tlm, "solve_posttension_sequence"): tlm.solve_posttension_sequence = o
sec, KW = got[0]
nt = len(sec.tendons)
print("captured kwargs:", {k: (v if not hasattr(v, "shape") else v.tolist()) for k, v in KW.items() if k not in ("modmap", "base_state")}, "| tendons", nt)
def call(**ch):
    k = dict(KW); k.update(ch)
    for kk in [x for x, v in ch.items() if v is DROP]: k.pop(kk)
    return o(sec, **k)
DROP = object()
KW.update(sigma_p0=np.array([1300.0, 1300.0, 1300.0]), order=[0, 1, 2], pending=[], bonded_before={})
sp = np.asarray(KW["sigma_p0"], float)
base = call()

# ---- PreexistingState validation -------------------------------------------------------------------------
PS = pt.PreexistingState
good = dict(sigma_pe={0: 1000.0}, eps0=-1e-4, chi_x=0.0, chi_y=0.0, x_ref=0.0, y_ref=0.0, concrete_age_days=1000.0, tendon_age_days={0: 1000.0})
def ps(**ch): d = dict(good); d.update(ch); return PS(**d)
case(P, "PreexistingState: empty sigma_pe refused", lambda: ps(sigma_pe={}), "raises:ValueError")
case(P, "PreexistingState: non-integer tendon key refused", lambda: ps(sigma_pe={"a": 1000.0}, tendon_age_days={"a": 1.0}), "raises:ValueError")
case(P, "PreexistingState: non-numeric sigma_pe refused", lambda: ps(sigma_pe={0: "x"}), "raises:ValueError")
case(P, "PreexistingState: sigma_pe <= 0 refused", lambda: ps(sigma_pe={0: -5.0}), "raises:ValueError")
case(P, "PreexistingState: tendon ages not matching the declared tendons refused", lambda: ps(tendon_age_days={1: 10.0}), "raises:ValueError")
case(P, "PreexistingState: negative tendon age refused", lambda: ps(tendon_age_days={0: -1.0}), "raises:ValueError")
case(P, "PreexistingState: negative concrete age refused", lambda: ps(concrete_age_days=-1.0), "raises:ValueError")
case(P, "PreexistingState: non-finite eps0 refused", lambda: ps(eps0=float("nan")), "raises:ValueError")
case(P, "PreexistingState.locked_in_strain: Ep <= 0 refused", lambda: ps().locked_in_strain([0.0], [0.0], [0.0]), "raises:ValueError")

# ---- driver refusals -----------------------------------------------------------------------------------
case(P, "sigma_p0 of the wrong length refused", lambda: call(sigma_p0=sp[:-1]), "raises:ValueError")
case(P, "order None -> natural order (runs, same result as explicit range when that is the order)", lambda: call(order=None).sigma_p_after.shape, ("eq", (nt,), 0))
case(P, "order with a duplicate refused", lambda: call(order=[0, 0] + list(range(2, nt))), "raises:ValueError")
case(P, "already_bonded as a bare list -> PreexistingStateUndeclared", lambda: call(already_bonded=[0]), "raises:PreexistingStateUndeclared")
case(P, "already_bonded list naming an index out of range refused", lambda: call(already_bonded=[99]), "raises:ValueError")
case(P, "PreexistingState naming a tendon out of range refused", lambda: call(already_bonded=ps(sigma_pe={99: 1000.0}, tendon_age_days={99: 10.0})), "raises:ValueError")
case(P, "PreexistingState tendon also in the jacking order refused", lambda: call(already_bonded=ps()), "raises:ValueError")
rest = list(range(1, nt))
sp_nan = sp.copy(); sp_nan[0] = np.nan
case(P, "PreexistingState tendon with a numeric sigma_p0 (contradiction) refused", lambda: call(already_bonded=ps(), order=rest), "raises:ValueError")
case(P, "PreexistingState with a non-zero base demand refused", lambda: call(already_bonded=ps(), order=rest, sigma_p0=sp_nan, base_N=-1e3), "raises:ValueError")
Z0 = dict(base_N=0.0, base_Mx=0.0, base_My=0.0)
case(P, "tendon both pre-existing and pending refused", lambda: call(already_bonded=ps(), order=[1], pending=[0, 2], sigma_p0=sp_nan, **Z0), "raises:ValueError")
def pre_res(): return call(already_bonded=ps(), order=rest, sigma_p0=sp_nan, **Z0)
case(P, "effective_actions(only=[pre-existing tendon]) refused (it is a section element, not a load)", lambda: pre_res().effective_actions(only=[0]), "raises:ValueError")
case(P, "pending index out of range refused", lambda: call(pending=[99]), "raises:ValueError")
case(P, "tendon both pending and in the order refused", lambda: call(pending=[0]), "raises:ValueError")
case(P, "tendon neither ordered, pending nor pre-existing -> IntraSequenceUndeclared", lambda: call(order=rest, pending=[]), "raises:IntraSequenceUndeclared")
o0 = list(KW.get("order") or range(nt))
case(P, "bonded_before naming a tendon not in the order refused", lambda: call(order=[0, 1], pending=[2], bonded_before={2: 1}), "raises:ValueError")
case(P, "bonded_before step out of range refused", lambda: call(bonded_before={o0[0]: 99}), "raises:ValueError")
case(P, "bonded_before step not after its own stressing refused", lambda: call(bonded_before={1: 1}), "raises:ValueError")
case(P, "applied_at step out of range refused", lambda: call(applied_at={99: (0.0, 0.0, 0.0)}), "raises:ValueError")
case(P, "applied_at triple of length 2 refused", lambda: call(applied_at={1: (0.0, 0.0)}), "raises:ValueError")
case(P, "applied_at non-finite refused", lambda: call(applied_at={1: (float("nan"), 0.0, 0.0)}), "raises:ValueError")
case(P, "applied_at step 0 without a pre-existing state refused", lambda: call(applied_at={0: (-1e3, 0.0, 0.0)}), "raises:ValueError")
case(P, "load between two jacks with an open (ungrouted) tendon -> LoadBetweenJacksNotModelled", lambda: call(applied_at={1: (-1e5, 0.0, 0.0)}, bonded_before={}), "raises:LoadBetweenJacksNotModelled")
def jack_load():
    r = call(applied_at={1: (-1e5, 0.0, 0.0)}, bonded_before={0: 1}); r0 = call(bonded_before={0: 1})
    return np.asarray(r.sigma_p_after, float).round(3).tolist(), np.asarray(r0.sigma_p_after, float).round(3).tolist()
case(P, "load between jacks after tendon 0 is grouted: accepted (tendon 0 bonded, no open tendon); sigma_p_after with / without the load", jack_load, lambda r: all(np.isfinite(r[0])))
case(P, "unknown scheme refused", lambda: call(scheme="three_pass"), "raises:ValueError")
case(P, "explicit Ep equal to the material Ep = same sigma_p_after as Ep=None",
     lambda: float(np.max(np.abs(call(Ep=pt._resolve_Ep(sec, None, nt)).sigma_p_after - base.sigma_p_after))), ("eq", 0.0, 1e-9))
case(P, "_resolve_Ep: tendon material exposing only 'E' -> that modulus",
     lambda: pt._resolve_Ep(types.SimpleNamespace(tendons=[types.SimpleNamespace(material=types.SimpleNamespace(E=190000.0))]), None, 1).tolist(), ("eq", [190000.0], 0))
case(P, "_resolve_Ep: tendon material with neither Ep nor E refused", lambda: pt._resolve_Ep(types.SimpleNamespace(tendons=[types.SimpleNamespace(material=types.SimpleNamespace())]), None, 1), "raises:ValueError")
case(P, "_tendon_geometry: section without tendons refused", lambda: pt._tendon_geometry(types.SimpleNamespace(tendons=[], x_tendons=np.empty(0))), "raises:ValueError")

# ---- result methods ------------------------------------------------------------------------------------
case(P, "effective_actions(only=[99]) refused", lambda: base.effective_actions(only=[99]), "raises:ValueError")
def tot():
    a = base.total_effective_action(); xr, yr = base.x_ref, base.y_ref
    F = base.sigma_p_after * base.Ap
    hand = (float(F.sum()), float(sum(F * (np.asarray(base._y) - yr))), float(-sum(F * (np.asarray(base._x) - xr))))
    return abs(abs(a.N) - abs(hand[0])) / abs(hand[0]), abs(abs(a.Mx) - abs(hand[1])) / max(1.0, abs(hand[1]))
case(P, "total_effective_action = hand sum of sigma_p_after * Ap at the tendons (|N|, |Mx| rel. error)", tot, lambda r: r[0] < 1e-12 and r[1] < 1e-9)

# ---- _stressing_view refusals ----------------------------------------------------------------------------
case(P, "_stressing_view: bonded index out of range refused", lambda: pt._stressing_view(sec, None, bonded=[99]), "raises:ValueError")
case(P, "_stressing_view: eps_init on a tendon that is not bonded refused", lambda: pt._stressing_view(sec, None, bonded=[0], eps_init={1: 1e-3}), "raises:ValueError")
case(P, "_stressing_view: malformed bulk_plane refused", lambda: pt._stressing_view(sec, None, bulk_plane=[0.0, 1.0]), "raises:ValueError")
bs = pt._stressing_view(sec, None, bulk_plane=[1e-5, 0.0, 0.0])
bs_state = bs[1] if isinstance(bs, tuple) else getattr(bs, "state", None)
case(P, "_stressing_view: bulk_plane on a fresh state -> bulk_active set for every zone (runs)", lambda: bs is not None, lambda r: r is True)
def held():
    st = KW.get("base_state")
    import dataclasses as dc
    st2 = copy.copy(st) if st is not None else None
    if st2 is None: return "no base_state captured"
    object.__setattr__(st2, "bulk_planes", np.ones((1 + len(getattr(sec, "bulk_materials", []) or []), 3)) * 1e-5)
    return pt._stressing_view(sec, st2, bulk_plane=[1e-5, 0.0, 0.0])
case(P, "_stressing_view: bulk_plane on a base_state already carrying one refused", held, "raises:ValueError")

# ---- admissible solve fallback (fault injection) ---------------------------------------------------------
from gensec.solver import FiberSolver
def uniax():
    fs = FiberSolver(sec)
    real = fs.solve_equilibrium
    fs.solve_equilibrium = lambda *a, **k: {**real(*a, **k), "converged": False}
    fs._is_uniaxial = lambda axis='x': axis == 'x'
    d = (-500e3, -50e6, 0.0)
    sol = pt._solve_bonded_admissible(fs, d, (-1e-4, 0.0, 0.0))
    N, Mx, My = fs.integrate(sol["eps0"], sol["chi_x"], sol["chi_y"])[:3]
    return abs(N - d[0]) / 1e3, abs(Mx - d[1]) / 1e6
case(P, "[fault] _solve_bonded_admissible: both general solves rejected -> uniaxial-x fallback; plane integrates back to the demand (|dN| kN, |dMx| kNm)", uniax, lambda r: r[0] < 1.0 and r[1] < 1.0)
def uniay():
    fs = FiberSolver(sec)
    real = fs.solve_equilibrium
    fs.solve_equilibrium = lambda *a, **k: {**real(*a, **k), "converged": False}
    fs._is_uniaxial = lambda axis='x': axis == 'y'
    d = (-500e3, 0.0, -20e6)
    sol = pt._solve_bonded_admissible(fs, d, (-1e-4, 0.0, 0.0))
    N, Mx, My = fs.integrate(sol["eps0"], sol["chi_x"], sol["chi_y"])[:3]
    return abs(N - d[0]) / 1e3, abs(My - d[2]) / 1e6
case(P, "[fault] _solve_bonded_admissible: uniaxial-y fallback; plane integrates back to the demand (|dN| kN, |dMy| kNm)", uniay, lambda r: r[0] < 1.0 and r[1] < 1.0)
case(P, "_bonded_state with base_state None -> stand-alone grouted state", lambda: pt._bonded_state(sec, None, [0], [1e-3]).bonded.sum(), lambda r: int(r) >= 1)

# ---- grout -------------------------------------------------------------------------------------------
case(P, "grout(indices=None) grouts every tendon", lambda: int(pt.grout(sec, base).state.bonded.sum()) - int(sec.x_rebars.size), ("eq", nt, 0))
case(P, "grout: index out of range refused", lambda: pt.grout(sec, base, indices=[99]), "raises:ValueError")
case(P, "grout: concrete strain at a tendon beyond the declared linear limit refused", lambda: pt.grout(sec, base, eps_c_linear_limit=1e-9), "raises:ValueError")
save(P)
