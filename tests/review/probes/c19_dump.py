"""Pass 12 — coverage closure of output/timeline_dump.py.
The dump's stated contract: every fact it cannot state is listed in `absences` with its path and a cause; a
malformed dump is refused by `load_dump`.  Each case checks that the absence is recorded at the expected path (or
the refusal raised).  Facts the timeline always writes are removed by fault injection to reach the recording."""
import sys, os, io, copy, json, contextlib, warnings, types
warnings.simplefilter("ignore")
H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, H); sys.path.insert(0, os.path.join(H, "..", "oracles"))
import numpy as np, gs
from closer import case, save
with contextlib.redirect_stdout(io.StringIO()):
    import q02_interval as Q, y14_dump_rest as Y14
from gensec.output import timeline_dump as TD
from gensec.solver.timeline import ConstructionTimeline
P = "c19_dump"
QY = Q.Y % {"wic": "false"}
def parts(y):
    d = gs.load(y); sec = d["section"]
    ddb = {x['name']: {'N': x.get('N', 0.0), 'Mx': x.get('Mx', 0.0), 'My': x.get('My', 0.0)} for x in d['demands']}
    tl = ConstructionTimeline.from_document(d); res = tl.resolve(sec, ddb)
    return d, sec, ddb, tl, res
def absent(dump, frag): return [r["path"] for r in dump["absences"] if frag in r["path"]]
Y2 = QY.replace("    - {name: P1, y: 150, x: 150, Ap: 1000, material: strand, eps_pe: 0.0, bonded: true, embedded: true}",
                "    - {name: P1, y: 150, x: 150, Ap: 1000, material: strand, eps_pe: 0.0, bonded: true, embedded: true}\n    - {name: P2, y: 100, x: 150, Ap: 500, material: strand, eps_pe: 0.0, bonded: true, embedded: true}")
Y2 = Y2.replace("    components: []", "    components: []\n  - name: D\n    components: [{ref: G, factor: 1.0}]")
d, sec, ddb, tl, res = parts(Y2)
dump = TD.build_timeline_dump(tl, res, sec, ddb, combinations=d["combinations"], verification={"C": {"per_point": {"t0": {"eta_governing": 0.5, "verified": True}, "t1": {"eta_governing": 0.6, "verified": None}}}})
case(P, "tendon P2 never stressed nor grouted: pre_post, stressed step, sigma_p0 and grout step recorded as absent", lambda: absent(dump, "tendons[1]"), lambda r: len(r) >= 4)
case(P, "component-only combination D: anchor point recorded as absent", lambda: absent(dump, "combinations[1]"), lambda r: any("at" in p for p in r))
case(P, "verification supplied: per-point eta and verdict copied (None verdict kept as None)", lambda: [c.get("per_point") for c in dump["combinations"] if c.get("name") == "C"][0], lambda r: r["t0"]["eta_governing"] == 0.5 and r["t1"]["verified"] is None)
txt = TD.dump_json(dump)
case(P, "load_dump of the JSON text -> the same schema version", lambda: TD.load_dump(txt)["schema_version"], ("eq", dump["schema_version"], 0))
case(P, "load_dump of a list refused", lambda: TD.load_dump("[1, 2]"), "raises:DumpContractViolation")
case(P, "load_dump with another schema name refused", lambda: TD.load_dump({"schema": "x", "schema_version": "1.0"}), "raises:DumpContractViolation")
case(P, "load_dump without a schema version refused", lambda: TD.load_dump({"schema": TD.SCHEMA_NAME}), "raises:DumpContractViolation")
case(P, "load_dump with a non-numeric version refused", lambda: TD.load_dump({"schema": TD.SCHEMA_NAME, "schema_version": "abc"}), "raises:DumpContractViolation")
case(P, "_callable_name of a lambda -> None (not reproducible)", lambda: TD._callable_name(lambda x: x), lambda r: r is None)
case(P, "_callable_name of an object without __qualname__ -> None", lambda: TD._callable_name(3.0), lambda r: r is None)
ab = TD._Absences()
case(P, "_material_entry(None) -> None and an absence row", lambda: (TD._material_entry(None, "m", ab), len(ab.rows)), ("eq", (None, 1), 0))
case(P, "_convergence_entry(None) -> None and an absence row", lambda: (TD._convergence_entry(None, "c", ab), len(ab.rows)), ("eq", (None, 2), 0))
ns = types.SimpleNamespace
case(P, "_rebar_zone: bar declaring a parent zone -> that zone", lambda: TD._rebar_zone(ns(zone_index=lambda p: 1), 0, ns(parent="top")), ("eq", 1, 0))
case(P, "_rebar_zone: no parent and no containment map -> 0", lambda: TD._rebar_zone(ns(), 0, ns()), ("eq", 0, 0))
# declared rule with an infinite domain bound and a callable value
yr = QY.replace("relaxation_reduction: 0.8", "relaxation_reduction: 0.8\n    declared: {linearity_limit: {value: 25.0, source: 'test report', domain: [0, .inf]}}")
d3, s3, db3, tl3, r3 = parts(yr)
dump3 = TD.build_timeline_dump(tl3, r3, s3, db3, combinations=d3["combinations"])
case(P, "declared rule with an unbounded domain: the null bound recorded as absent", lambda: absent(dump3, "declared"), lambda r: any("linearity_limit" in p for p in r))
lm = next(iter(tl3.losses_models.values())); prov = lm.provider
rule = prov.declared["linearity_limit"]
def callable_rule():
    o = rule.value; object.__setattr__(rule, "value", lambda t: 25.0)
    try: return absent(TD.build_timeline_dump(tl3, r3, s3, db3, combinations=d3["combinations"]), "linearity_limit")
    finally: object.__setattr__(rule, "value", o)
case(P, "[fault] declared rule whose value is a lambda: callable name recorded as absent", callable_rule, lambda r: len(r) >= 1)
def no_domain():
    o = type(prov).domain
    type(prov).domain = lambda self, q: None
    try: return len(TD.build_timeline_dump(tl3, r3, s3, db3, combinations=d3["combinations"])["declared"]["providers"])
    finally: type(prov).domain = o
case(P, "[fault] provider stating no domain interval: quantity skipped (runs)", no_domain, lambda r: r >= 1)
# faults on the resolution ledger
led = res.ledger
def fact_missing():
    sf = led.step_facts; k = sorted(sf)[0]; saved = sf.pop(k)
    try: return absent(TD.build_timeline_dump(tl, res, sec, ddb, combinations=d["combinations"]), f"steps[{k}]")
    finally: sf[k] = saved
case(P, "[fault] a step without recorded facts: the step recorded as absent", fact_missing, lambda r: len(r) >= 1)
def rheo_none():
    sf = led.step_facts; ks = [k for k in sf if sf[k].get("rheology")]
    if not ks: return "no rheology facts"
    k = ks[0]; z = sorted(sf[k]["rheology"])[0]; saved = copy.deepcopy(sf[k]["rheology"][z])
    sf[k]["rheology"][z]["age_declared"] = None; sf[k]["rheology"][z].pop("cause", None)
    try: return absent(TD.build_timeline_dump(tl, res, sec, ddb, combinations=d["combinations"]), "rheology")
    finally: sf[k]["rheology"][z] = saved
case(P, "[fault] zone rheology entry with a missing age and no cause: recorded as absent", rheo_none, lambda r: isinstance(r, list) and len(r) >= 1)
def sigma_none():
    o = TD._latest_cell
    def lc(ledger, name, upto):
        c = o(ledger, name, upto)
        if c is None: return c
        c2 = copy.copy(c); c2.sigma = None; return c2
    TD._latest_cell = lc
    try: return absent(TD.build_timeline_dump(tl, res, sec, ddb, combinations=d["combinations"]), "sigma")
    finally: TD._latest_cell = o
case(P, "[fault] step tendon fact without sigma: recorded as absent", sigma_none, lambda r: isinstance(r, list) and len(r) >= 1)
import gensec.solver.prestress_ledger as PL
def single_pass():
    o = PL.PrestressLedger.at
    def at(self, ei, nm):
        c = o(self, ei, nm)
        if c is not None and c.closure is not None:
            c2 = copy.copy(c); c2.closure = dict(c.closure, kind="single_pass"); return c2
        return c
    PL.PrestressLedger.at = at
    try: return TD.build_timeline_dump(tl, res, sec, ddb, combinations=d["combinations"])
    finally: PL.PrestressLedger.at = o
case(P, "[fault] grout closure of kind 'single_pass' -> DumpContractViolation", single_pass, "raises:DumpContractViolation")
def eps_none():
    o = PL.PrestressLedger.at
    def at(self, ei, nm):
        c = o(self, ei, nm)
        if c is not None and c.closure is not None:
            c2 = copy.copy(c); c2.eps_init = None; return c2
        return c
    PL.PrestressLedger.at = at
    try: return absent(TD.build_timeline_dump(tl, res, sec, ddb, combinations=d["combinations"]), "eps_init")
    finally: PL.PrestressLedger.at = o
case(P, "[fault] grouted tendon without eps_init: recorded as absent", eps_none, lambda r: len(r) >= 1)
def x_none():
    t = sec.tendons[0]; o = t.x; object.__setattr__(t, "x", None)
    try: return absent(TD.build_timeline_dump(tl, res, sec, ddb, combinations=d["combinations"]), ".x")
    finally: object.__setattr__(t, "x", o)
case(P, "[fault] tendon without x: recorded as absent", x_none, lambda r: len(r) >= 1)
case(P, "_convergence_entry of an unsolved record -> None, cause recorded", lambda: (TD._convergence_entry({"solved": False, "cause": "diverged"}, "c2", ab), ab.rows[-1]["cause"]), ("eq", (None, "diverged"), 0))
Y3 = QY.replace("    - {name: P1, y: 150, x: 150, Ap: 1000, material: strand, eps_pe: 0.0, bonded: true, embedded: true}",
                "    - {name: P1, y: 150, x: 150, Ap: 1000, material: strand, eps_pe: 0.0, bonded: true, embedded: true}\n    - {name: P2, y: 100, x: 150, Ap: 500, material: strand, eps_pe: 0.0, bonded: true, embedded: true}")
Y3 = Y3.replace("  - grout:  {tendons: [P1]}\n", "  - grout:  {tendons: [P1]}\n  - stress: {tendons: [P2], sigma_p0: 1200.0}\n  - grout:  {tendons: [P2]}\n")
Y3 = Y3[:Y3.index("  - interval:")] + Y3[Y3.index("  - point:  t1"):]
def emis():
    dd, s_, db_, tl_, r_ = parts(Y3)
    for c in dd["combinations"]:
        if "at" in c: tl_.compile_combination(c, r_, s_, db_)
    dmp = TD.build_timeline_dump(tl_, r_, s_, db_, combinations=dd["combinations"])
    return [list(c.get("emissions", {}) or {}) for c in dmp["combinations"]]
case(P, "two tendons stressed at different steps, combination compiled: emission tables present", emis, lambda r: any(len(x) > 0 for x in r))
def eps_missing():
    saved = dict(res.grout_eps_init); res.grout_eps_init.clear()
    try: return absent(TD.build_timeline_dump(tl, res, sec, ddb, combinations=d["combinations"]), "eps_init")
    finally: res.grout_eps_init.update(saved)
case(P, "[fault] grouted tendon whose reconciled eps_init is missing from the resolution: recorded as absent", eps_missing, lambda r: len(r) >= 1)
save(P)
