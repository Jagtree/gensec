"""Inspect what run_timeline returns for the staged-injection example."""
import sys, warnings, json, pprint
warnings.simplefilter("ignore")
from gensec.io_yaml import load_yaml
from gensec.solver.timeline_run import run_timeline
d = load_yaml("examples/example_staged_injection.yaml")
out = run_timeline(d, n_points=50, biaxial=False)
res = out["resolution"]
print(type(res)); print([a for a in dir(res) if not a.startswith("__")])
for k, v in out["anchored"].items():
    print("==", k)
    pprint.pprint(v, width=150, depth=6)
