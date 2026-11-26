"""Timeline-dump branches never executed before.
(1) A losses model with a declared rule (constant and table): the dump must record the rule (value, source, domain) and
    its digest must change when the declared value changes.
(2) Emission entries (compiled ledgers of the anchored combinations): the action recorded for a jacked, ungrouted tendon
    must be its force: sigma_p0*Ap = 1300*1000 = 1.3e6 N at the tendon level (q02 case, point between stress and grout).
(3) CLI run of examples/example_composite_timeline.yaml: section figure with zones coloured by casting step (no error)."""
import sys, os, warnings, io, contextlib, json
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs
with contextlib.redirect_stdout(io.StringIO()):
    import q02_interval as Q
from gensec.solver.timeline import ConstructionTimeline
from gensec.output import timeline_dump as TD
def build(y):
    d = gs.load(y); sec = d["section"]
    ddb = {x['name']: {'N': x.get('N', 0.0), 'Mx': x.get('Mx', 0.0), 'My': x.get('My', 0.0)} for x in d['demands']}
    tl = ConstructionTimeline.from_document(d); res = tl.resolve(sec, ddb)
    ledgers = {}
    for c in d.get("combinations", []):
        if "at" in c:
            try:
                comp = tl.compile_combination(c, res, sec, ddb) if hasattr(tl, "compile_combination") else None
                led = getattr(comp, "ledger", None) or (comp.get("ledger") if isinstance(comp, dict) else None)
                if led is not None: ledgers[c["name"]] = led
            except Exception as ex: ledgers["__error__"] = str(ex)[:200]
    try: dump = TD.build_timeline_dump(tl, res, sec, ddb, combinations=d.get("combinations", ()), ledgers=ledgers if ledgers and "__error__" not in ledgers else None)
    except TypeError: dump = TD.build_timeline_dump(tl, res, sec, ddb, combinations=d.get("combinations", ()))
    return dump, ledgers
def with_rule(rule):
    return (Q.Y % {"wic": "false"}).replace("relaxation_reduction: 0.8", "relaxation_reduction: 0.8\n    declared: " + rule)
if __name__ == "__main__":
    base, _ = build(Q.Y % {"wic": "false"})
    d1, _ = build(with_rule("{linearity_limit: {value: 25.0, source: 'test report', domain: [0, 20000]}}"))
    d2, _ = build(with_rule("{linearity_limit: {value: 26.0, source: 'test report', domain: [0, 20000]}}"))
    d3, _ = build(with_rule("{linearity_limit: {value: [[0, 20.0], [1000, 25.0], [20000, 25.0]], source: 'test report', domain: [0, 20000]}}"))
    def find(o, key, path=""):
        if isinstance(o, dict):
            for k, v in o.items():
                if k == key: yield path + "/" + k, v
                yield from find(v, key, path + "/" + str(k))
        elif isinstance(o, list):
            for i, v in enumerate(o): yield from find(v, key, path + f"[{i}]")
    print("(1) declared block, constant:", list(find(d1, "linearity_limit"))[:1])
    print("    declared block, table   :", list(find(d3, "linearity_limit"))[:1])
    print("    digests: none", base["content_digest"][:12], "| 25:", d1["content_digest"][:12], "| 26:", d2["content_digest"][:12], "| table:", d3["content_digest"][:12])
    print("    absences mentioning the rule:", [a for a in json.dumps(d3.get("absences", "")).split('"') if "callable" in a or "declared" in a][:3])
    y2 = (Q.Y % {"wic": "false"}); dd, led = build(y2)
    em = list(find(dd, "emissions")) + list(find(dd, "emitted"))
    print("(2) ledgers passed:", list(led), "| emission entries in the dump:", json.dumps(em)[:600] if em else "none")
    out, js, names, d = gs.run_cli(open("examples/example_composite_timeline.yaml").read(), extra=("--n-points", "30"))
    print("(3) composite timeline run: Done", "Done." in out, "| section figures:", [n for n in names if n.startswith("section")][:4], "| errors:", [l.strip()[:120] for l in out.splitlines() if "Traceback" in l or "ERROR" in l][:2])
