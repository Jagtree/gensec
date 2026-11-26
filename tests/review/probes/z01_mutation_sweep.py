"""Mutation sweep of the loader: every leaf of five valid documents is (a) deleted, (b) replaced by NaN, (c) by the string
'bogus', (d) negated (numbers), and an unknown key is added to every mapping.  Each mutated document is loaded
(`load_yaml`); timeline documents are also resolved.  Outcome per mutation: refused (an exception) or accepted.
Accepted deletions are silent defaults; accepted NaN / 'bogus' are missing validations.  Negations are listed only
when accepted for quantities that cannot be negative (areas, strengths, moduli, factors, ages)."""
import sys, os, warnings, io, contextlib, copy, json, math
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs, yaml
with contextlib.redirect_stdout(io.StringIO()):
    import v16_exports as V, q02_interval as Q, p30_two_stage_composite as P30, v13_activate_bulk as V13, x02_envelopes as X2
from gensec.solver.timeline import ConstructionTimeline
DOCS = {
 "rc_biaxial": V.Y,
 "timeline_losses": Q.Y % {"wic": "false"},
 "composite_sls": P30.Y,
 "staged_cast": V13.Y(5.858e-4, -100.0, 0.0),
 "strand_slab": open("examples/example_strand_only_slab.yaml").read(),
 "envelopes": X2.Y("".join(X2.ENV[k] for k in ("E_ok", "E_fact"))),
}
def leaves(o, path=()):
    if isinstance(o, dict):
        for k, v in o.items(): yield from leaves(v, path + (k,))
    elif isinstance(o, list):
        if o and all(not isinstance(x, (dict, list)) for x in o): yield path, o
        for i, v in enumerate(o):
            if isinstance(v, (dict, list)): yield from leaves(v, path + (i,))
    else: yield path, o
def maps(o, path=()):
    if isinstance(o, dict):
        yield path
        for k, v in o.items(): yield from maps(v, path + (k,))
    elif isinstance(o, list):
        for i, v in enumerate(o): yield from maps(v, path + (i,))
def get(o, path):
    for p in path: o = o[p]
    return o
def attempt(doc):
    try:
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            d = gs.load(yaml.safe_dump(doc, sort_keys=False))
            if d.get("construction_history"):
                ddb = {x['name']: {'N': x.get('N', 0.0), 'Mx': x.get('Mx', 0.0), 'My': x.get('My', 0.0)} for x in d['demands']}
                ConstructionTimeline.from_document(d).resolve(d['section'], ddb)
        return None
    except BaseException as ex:
        return f"{type(ex).__name__}"
def sweep():
    acc = {"delete": [], "nan": [], "bogus": [], "negate": [], "unknown_key": []}; n = {k: 0 for k in acc}; crashes = []
    for name, text in DOCS.items():
        base = yaml.safe_load(text)
        assert attempt(base) is None, f"base document {name} does not load"
        for path, val in leaves(base):
            lab = name + ":" + "/".join(str(p) for p in path)
            muts = [("delete", None)]
            if isinstance(val, bool): muts += [("bogus", "bogus")]
            elif isinstance(val, (int, float)): muts += [("nan", float("nan")), ("bogus", "bogus"), ("negate", -val if val != 0 else -1.0)]
            elif isinstance(val, str): muts += [("bogus", "bogus_" + val)]
            for kind, new in muts:
                doc = copy.deepcopy(base); parent = get(doc, path[:-1])
                if kind == "delete":
                    if isinstance(parent, dict): del parent[path[-1]]
                    else: continue
                else: parent[path[-1]] = new
                n[kind] += 1; r = attempt(doc)
                if r is None: acc[kind].append(lab + (f" = {val!r}" if kind != "delete" else ""))
                elif r not in ("ValueError", "KeyError", "TypeError", "NotImplementedError") and not r.endswith("Error") : crashes.append((lab, kind, r))
                elif r in ("AttributeError", "IndexError", "ZeroDivisionError", "UnboundLocalError", "RecursionError", "AssertionError"): crashes.append((lab, kind, r))
        for path in maps(base):
            doc = copy.deepcopy(base); get(doc, path)["zz_unknown_key"] = 1; n["unknown_key"] += 1
            if attempt(doc) is None: acc["unknown_key"].append(name + ":" + "/".join(str(p) for p in path))
    return acc, n, crashes
if __name__ == "__main__":
    acc, n, crashes = sweep()
    json.dump({"accepted": acc, "tried": n, "crashes": crashes}, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "z01_mutation_sweep.json"), "w"), indent=1)
    for k in acc:
        print(f"== {k}: {len(acc[k])} accepted of {n[k]} tried")
        for x in acc[k]: print("    ", x)
    print("== exceptions that are not a deliberate refusal:", len(crashes))
    for c in crashes[:40]: print("    ", c)
