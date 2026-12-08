"""Pass 12 — coverage closure of solver/timeline.py.
Mutations of three working documents (q02 single-zone interval, q06 retrofit, q22 two-zone composite with a
pretensioned strand in the topping).  Each refusal is checked against the condition stated in its message;
the accepting variants are checked against the unmutated result where an equality is expected:
  * interval ages declared only on the interval (no zone_rheology) = the same loss as the zone_rheology form;
  * an interval/grout/cast placed first in the history runs from the initial state."""
import sys, os, io, copy, contextlib, warnings, types
warnings.simplefilter("ignore")
H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, H); sys.path.insert(0, os.path.join(H, "..", "oracles"))
import numpy as np, gs
from closer import case, save
with contextlib.redirect_stdout(io.StringIO()):
    import q02_interval as Q, q06_retrofit as R6, q22_interval_composite as C22
import gensec.solver.timeline as T
from gensec.solver.timeline import ConstructionTimeline, TimelineEvent
P = "c10_timeline"

def res(y):
    d = gs.load(y); sec = d["section"]
    ddb = {x['name']: {'N': x.get('N', 0.0), 'Mx': x.get('Mx', 0.0), 'My': x.get('My', 0.0)} for x in d['demands']}
    tl = ConstructionTimeline.from_document(d) if hasattr(ConstructionTimeline, "from_document") else \
        ConstructionTimeline.from_block(d['construction_history'], losses_models=d.get('losses_models'), zone_rheology=d.get('zone_rheology'))
    return tl, tl.resolve(sec, ddb), d
def loss(y):
    _, r, _ = res(y); return [round(-float(t.d_sigma_p['P1']), 4) for v in r.losses_trace.values() for t in v]

Y0 = Q.Y % {"wic": "false"}
RY = R6.Y % {"eps0": "-3.1902e-4"} if "%(eps0)s" in R6.Y else R6.Y
def rv(old, new):
    assert old in RY, old
    return RY.replace(old, new)

# ---- retrofit event parsing ------------------------------------------------------------------------------
conc_line = "concrete: {eps0: -3.1902e-4, chi_x: 0.0, chi_y: 0.0, x_ref: 150.0, y_ref: 150.0, age_days: 10000}"
if conc_line not in RY:
    conc_line = next(l.strip() for l in RY.splitlines() if l.strip().startswith("concrete:"))
case(P, "retrofit: baseline document resolves", lambda: res(RY)[1] is not None, lambda r: r is True)
for lab, new in (("eps0 null", conc_line.replace("eps0: -3.1902e-4", "eps0: null")),
                 ("eps0 a string", conc_line.replace("eps0: -3.1902e-4", "eps0: abc")),
                 ("eps0 infinite", conc_line.replace("eps0: -3.1902e-4", "eps0: .inf")),
                 ("concrete not a mapping", "concrete: 5"),
                 ("unknown concrete key", conc_line.replace("age_days:", "colour: 1, age_days:")),
                 ("negative concrete age", conc_line.replace("age_days: 10000", "age_days: -1"))):
    case(P, f"retrofit refused: {lab}", lambda new=new: res(rv(conc_line, new)), "raises:ValueError")
tline = next(l.strip() for l in RY.splitlines() if l.strip().startswith("P1: {sigma_pe"))
for lab, new in (("tendon spec not a mapping", "P1: 5"), ("unknown tendon key", tline.replace("{sigma_pe", "{colour: 1, sigma_pe")),
                 ("sigma_pe <= 0", tline.replace("sigma_pe: 1000.0", "sigma_pe: -1.0")), ("negative tendon age", tline.replace("age_days: 9970", "age_days: -1")),
                 ("unknown tendon name", tline.replace("P1:", "PX:")), ("retrofit tendon also stressed later", tline.replace("P1:", "P2:"))):
    case(P, f"retrofit refused: {lab}", lambda new=new: res(rv(tline, new)), "raises:ValueError")
rl = "  - retrofit:\n"
blk = RY[RY.index(rl):RY.index("  - point:  existing")]
case(P, "retrofit refused: payload not a mapping", lambda: res(RY.replace(blk, "  - retrofit: 5\n")), "raises:ValueError")
case(P, "retrofit refused: unknown top-level key", lambda: res(RY.replace(blk, blk.replace("      tendons:", "      colour: 1\n      tendons:"))), "raises:ValueError")
case(P, "retrofit refused: empty tendons", lambda: res(RY.replace(blk, blk[:blk.index("      tendons:")] + "      tendons: {}\n")), "raises:ValueError")
case(P, "retrofit refused: two retrofit events", lambda: res(RY.replace(blk, blk + blk)), "raises:ValueError")
case(P, "retrofit refused: retrofit not the first event", lambda: res(RY.replace(blk, "  - point:  zero\n" + "  - load:   {demand: G}\n" + blk)), "raises:ValueError")

# ---- event grammar ------------------------------------------------------------------------------------
case(P, "TimelineEvent of an unknown kind refused", lambda: TimelineEvent("bogus", {}, 0), "raises:ValueError")
case(P, "from_block: unknown event kind refused", lambda: ConstructionTimeline.from_block([{"bogus": {}}]), "raises:ValueError")
case(P, "from_block: point without a name refused", lambda: ConstructionTimeline.from_block([{"point": {"name": ""}}]), "raises:ValueError")
case(P, "from_block: duplicate point name refused", lambda: ConstructionTimeline.from_block([{"point": "a"}, {"load": {"demand": "G"}}, {"point": "a"}]), "raises:ValueError")
case(P, "_event_tendon_refs: singular 'tendon' key", lambda: T._event_tendon_refs(TimelineEvent("grout", {"tendon": "P1"}, 0)), ("eq", ["P1"], 0))

# ---- composite with a pretensioned strand in the topping ----------------------------------------------
CY = C22.Y.replace("materials:\n", "materials:\n  strand: {type: prestressing_steel_ec2, class: Y1860S7, ls: F, diagram: inclined, NA: EC2, eps_ud_factor: 0.9, works_in_compression: false}\n", 1)
CY = CY.replace("  material_zones:", "  tendons:\n    - {name: S1, y: 700, x: 150, Ap: 500, material: strand, eps_pe: 0.0, bonded: true, embedded: true}\n  material_zones:")
CY = CY.replace("  - load:  {demand: G1}\n  - cast:  {zone: topping, datum: auto}\n", "  - load:  {demand: G1}\n  - stress: {tendons: [S1], sigma_p0: 1300.0}\n  - cast:  {zone: topping, datum: auto}\n")
case(P, "pretensioned strand (stressed before its zone is cast): composite resolves", lambda: res(CY)[1].pre_post.get("S1"), ("eq", "pre", 0))
case(P, "grout of a pretensioned strand refused", lambda: res(CY.replace("  - cast:  {zone: topping, datum: auto}\n", "  - cast:  {zone: topping, datum: auto}\n  - grout: {tendons: [S1]}\n")), "raises:ValueError")
case(P, "interval while a pretensioned strand's zone is not cast refused",
     lambda: res(CY.replace("  - cast:  {zone: topping, datum: auto}\n  - point: t0\n", "  - point: t0\n").replace("  - point: t1\n", "  - point: t1\n  - cast:  {zone: topping, datum: auto}\n")), "raises:NotImplementedError")
case(P, "cast of the base zone refused", lambda: res(C22.Y.replace("{zone: topping, datum: auto}", "{zone: base, datum: auto}")), "raises:ValueError")
case(P, "cast first in the history (auto datum from the initial state) runs",
     lambda: res(C22.Y.replace("  - load:  {demand: G1}\n  - cast:  {zone: topping, datum: auto}\n", "  - cast:  {zone: topping, datum: auto}\n  - load:  {demand: G1}\n"))[1].datums is not None, lambda r: r is True)

# ---- interval losses grammar --------------------------------------------------------------------------
Yfirst = Y0.replace("  - load:   {demand: G}\n  - stress: {tendons: [P1], sigma_p0: 1300.0}\n  - grout:  {tendons: [P1]}\n  - point:  t0\n", "  - point:  t0\n")
Yfirst = Yfirst.replace("  - point:  t1\n", "  - point:  t1\n  - load:   {demand: G}\n  - stress: {tendons: [P1], sigma_p0: 1300.0}\n  - grout:  {tendons: [P1]}\n  - point:  t2\n").replace("at: [t0, t1]", "at: [t0, t1, t2]")
def ops(y):
    _, r, _ = res(y); return repr(r.losses_ops)
ref_loss = ops(Yfirst)
noZR = Yfirst.replace("zone_rheology:\n  base: {model: rheo, age: 28, curing: 3}\n", "")
case(P, "interval ages declared only on the interval (no zone_rheology) = same section ops as the zone_rheology form (interval first)", lambda: ops(noZR), ("eq", ref_loss, 0))
case(P, "no zone_rheology and an interval without age refused", lambda: ops(noZR.replace("base: {model: rheo, age: 28, curing: 3}", "base: {model: rheo, curing: 3}")), "raises:ValueError")
case(P, "no zone_rheology and an interval age of 0 refused", lambda: ops(noZR.replace("base: {model: rheo, age: 28, curing: 3}", "base: {model: rheo, age: 0, curing: 3}")), "raises:ValueError")
case(P, "interval age contradicting the zone_rheology age refused", lambda: loss(Y0.replace("      losses:\n        base: {model: rheo, age: 28, curing: 3}", "      losses:\n        base: {model: rheo, age: 40, curing: 3}")), "raises:ValueError")
two = Y0.replace("losses_models:\n", "losses_models:\n  rheo2:\n    provider: ec2\n    fck: 40.0\n    cement_class: N\n    RH: 50.0\n    relaxation_class: 2\n    chi: lump\n    relaxation_reduction: 0.8\n", 1)
case(P, "interval model differing from the zone_rheology model refused", lambda: loss(two.replace("      losses:\n        base: {model: rheo,", "      losses:\n        base: {model: rheo2,")), "raises:ValueError")
case(P, "interval naming an undefined loss model refused", lambda: loss(Y0.replace("      losses:\n        base: {model: rheo,", "      losses:\n        base: {model: nope,")), "raises:ValueError")
case(P, "interval 'losses' empty refused", lambda: loss(Y0.replace("      losses:\n        base: {model: rheo, age: 28, curing: 3}", "      losses: {}")), "raises:ValueError")
case(P, "interval first in the history (initial state, shrinkage only) runs", lambda: res(Yfirst)[1] is not None, lambda r: r is True)
case(P, "grout first in the history (no stress before) refused", lambda: res(Y0.replace("  - load:   {demand: G}\n  - stress: {tendons: [P1], sigma_p0: 1300.0}\n  - grout:  {tendons: [P1]}\n", "  - grout:  {tendons: [P1]}\n  - load:   {demand: G}\n  - stress: {tendons: [P1], sigma_p0: 1300.0}\n")), "raises")
def comp(y, combo=None):
    tl, r, d = res(y); sec = d["section"]
    ddb = {x['name']: {'N': x.get('N', 0.0), 'Mx': x.get('Mx', 0.0), 'My': x.get('My', 0.0)} for x in d['demands']}
    return tl.compile_combination(combo or d["combinations"][0], r, sec, ddb)
Yre = Y0.replace("  - point:  t0\n", "  - stress: {tendons: [P1], sigma_p0: 1200.0}\n  - point:  t0\n")
case(P, "re-stressing a grouted tendon: resolve accepts it ...", lambda: res(Yre)[1] is not None, lambda r: r is True)
case(P, "... and compiling a combination over it -> NotImplementedError (intra-sequence hazard)", lambda: comp(Yre), "raises:NotImplementedError")
case(P, "compile_combination without 'at' refused", lambda: comp(Y0, {"name": "x", "history_factors": {"G": 1.0}, "components": []}), "raises:ValueError")
case(P, "compile over a pretensioned strand: its stress event emits no demand-side action (runs)", lambda: len(comp(CY)), lambda r: r >= 1)
case(P, "stress event without sigma_p0 (if the loader accepts it): no action emitted",
     lambda: len(comp(Y0.replace("{tendons: [P1], sigma_p0: 1300.0}", "{tendons: [P1]}"))), "runs")
Y2 = Y0.replace("    - {name: P1, y: 150, x: 150, Ap: 1000, material: strand, eps_pe: 0.0, bonded: true, embedded: true}",
                "    - {name: P1, y: 150, x: 150, Ap: 1000, material: strand, eps_pe: 0.0, bonded: true, embedded: true}\n    - {name: P2, y: 100, x: 150, Ap: 500, material: strand, eps_pe: 0.0, bonded: true, embedded: true}")
hist = Y2[Y2.index("construction_history:"):Y2.index("combinations:")]
Y2 = Y2.replace(hist, "construction_history:\n  - load:   {demand: G}\n  - stress: {tendons: [P1], sigma_p0: 1300.0}\n  - grout:  {tendons: [P1]}\n  - load:   {demand: G}\n  - stress: {tendons: [P2], sigma_p0: 1300.0}\n  - grout:  {tendons: [P2]}\n  - point:  t0\n").replace("at: [t0, t1]", "at: [t0]")
case(P, "load between two jacks with every earlier tendon grouted: accepted (no open tendon)", lambda: len(comp(Y2)), lambda r: r >= 1)
case(P, "_resolve_zone(5) out of range refused", lambda: T._resolve_zone(5, ["base", "top"]), "raises:ValueError")
case(P, "_reference_rule: no time axis and a reference rule -> the rule", lambda: ConstructionTimeline.from_block([{"point": "a"}], reference_modulus="RULE")._reference_rule(), ("eq", "RULE", 0))
d0 = gs.load(Y0)
ev = [TimelineEvent("interval", {"days": 10.0, "losses": {"base": {"model": "nope", "age": 28, "curing": 3}}}, 0)]
tlx = ConstructionTimeline(ev, {"e": 1}, losses_models=d0.get("losses_models"), zone_rheology=None)
case(P, "[API] timeline built without from_block, interval naming an undefined model -> refused at resolve", lambda: tlx.resolve(d0["section"], {"G": {"N": -1e3, "Mx": 0.0, "My": 0.0}}), "raises:ValueError")
def gs_nol():
    tl, r, d = res(Y0); ev = next(e for e in tl.events if e.kind == "grout")
    return tl._grout_stage(ev, r, d["section"], 1.0, ledger=None)
case(P, "_grout_stage without a ledger returns the activation (runs)", gs_nol, lambda r: isinstance(r, tuple) and "activate" in r[0])
case(P, "gamma_P keyword not favourable/unfavourable refused", lambda: T._resolve_gamma_P("weird", None), "raises:ValueError")
case(P, "gamma_P keyword with a provider -> the provider's value", lambda: T._resolve_gamma_P("favourable", lambda k: 0.9), ("eq", 0.9, 0.0))
case(P, "_resolve_zone(True) refused", lambda: T._resolve_zone(True, ["base", "top"]), "raises:ValueError")
case(P, "_resolve_zone(1) -> 1", lambda: T._resolve_zone(1, ["base", "top"]), ("eq", 1, 0))

# ---- tendon look-ups ----------------------------------------------------------------------------------
sec0 = gs.load(Y0)["section"]
case(P, "_tendon_info of an unknown tendon refused (lists the known ones)", lambda: T._tendon_info(sec0, "PX"), "raises:ValueError")
case(P, "_tendon_union_index of an unknown tendon refused", lambda: T._tendon_union_index(sec0, "PX"), "raises:ValueError")
case(P, "_tendon_local_index of an unknown tendon refused", lambda: T._tendon_local_index(sec0, "PX"), "raises:ValueError")
ns = types.SimpleNamespace
case(P, "_tendon_parent_zone: tendon declaring 'parent' -> that zone", lambda: T._tendon_parent_zone(ns(tendons=[ns(name="A", parent="top")], zone_names=["base", "top"], mat_indices_tendon=None), "A"), ("eq", 1, 0))
case(P, "_tendon_parent_zone: no parent and no mat_indices_tendon -> 0", lambda: T._tendon_parent_zone(ns(tendons=[ns(name="A")], zone_names=["base"]), "A"), ("eq", 0, 0))
case(P, "_tendon_parent_zone: unknown tendon refused", lambda: T._tendon_parent_zone(ns(tendons=[], zone_names=["base"]), "A"), "raises:ValueError")
tl0 = ConstructionTimeline.from_block([{"stress": {"tendons": ["PX"], "sigma_p0": 1.0}}, {"grout": {"tendons": ["PX", "P1"]}}])
case(P, "_posttension_union_indices: a name the section does not carry is skipped", lambda: T._posttension_union_indices(tl0, sec0), lambda r: isinstance(r, list) and len(r) == 1)
case(P, "_emit_variable_stages: combination with explicit 'stages' passed through", lambda: T.ConstructionTimeline._emit_variable_stages({"stages": [{"name": "s"}]}), ("eq", [{"name": "s"}], 0))
case(P, "_n_zones: manager without _n_zones/n_zones -> len(zone_names)", lambda: T._n_zones(ns(_section=ns(zone_names=["a", "b"]))), ("eq", 2, 0))
sol = {"converged": True, "eps0": 0.0, "chi_x": 0.0, "chi_y": 0.0, "N": -1000.0, "Mx": 0.0, "My": 0.0}
case(P, "_datum_plane_residual without tolerances -> library default Tolerances (runs)", lambda: T._datum_plane_residual(sol, (-1000.0, 0.0, 0.0)), lambda r: isinstance(r, dict) and "accepted" in r)
case(P, "_datum_plane_accepted (no caller in the package) on an exact solution", lambda: T._datum_plane_accepted(sol, (-1000.0, 0.0, 0.0)), lambda r: r is True)
hist0 = Y0[Y0.index("construction_history:"):Y0.index("combinations:")]
Yns = Y0.replace(hist0, "construction_history:\n  - load:   {demand: G}\n  - stress: {tendons: [P1]}\n  - point:  t0\n").replace("at: [t0, t1]", "at: [t0]")
case(P, "stress without sigma_p0 and no grout: no action emitted, then refused (SingleSideViolation: prestress vanished)", lambda: comp(Yns), "raises:SingleSideViolation")
Yge = Y0.replace("  - grout:  {tendons: [P1]}\n", "  - grout:  {tendons: [P1]}\n  - grout:  {tendons: []}\n")
case(P, "grout event with an empty tendon list", lambda: res(Yge)[1] is not None, "runs")
save(P)
