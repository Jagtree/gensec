"""The timeline dump (prestress ledger as a record) of example_staged_injection.yaml:
tendon entries against the linear staged hand values 1197.45 / 1254.54 / 1300.00 MPa."""
import warnings, inspect, json; warnings.simplefilter("ignore")
from gensec.io_yaml import load_yaml
from gensec.solver.timeline import ConstructionTimeline
from gensec.output import timeline_dump as TD
print(inspect.signature(TD.build_timeline_dump))
d = load_yaml("examples/example_staged_injection.yaml"); sec = d["section"]
ddb = {x['name']: {'N': x.get('N', 0.0), 'Mx': x.get('Mx', 0.0), 'My': x.get('My', 0.0)} for x in d['demands']}
tl = ConstructionTimeline.from_block(d['construction_history']); res = tl.resolve(sec, ddb)
dump = TD.build_timeline_dump(tl, res, sec, ddb)
print("top-level keys:", list(dump.keys()))
for t in dump.get("tendons", []):
    print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in t.items() if not isinstance(v, (dict, list))})
steps = dump.get("steps", [])
print("n steps:", len(steps)); 
for s in steps:
    te = s.get("tendons") or s.get("tendon_states") or []
    print(s.get("index"), s.get("kind"), [(x.get("name"), x.get("state"), round(x["sigma_p"], 2) if isinstance(x.get("sigma_p"), float) else x.get("sigma_p")) for x in te] if te and isinstance(te, list) else list(s.keys()))
print("absences:", dump.get("absences"))
print("--- tendon records per step")
for s in steps:
    print(s["index"], s["kind"], json.dumps(s["tendons"])[:420])
