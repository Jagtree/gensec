"""Dump the TimelineResolution of the staged-injection example."""
import warnings, pprint
warnings.simplefilter("ignore")
from gensec.io_yaml import load_yaml
from gensec.solver.timeline import ConstructionTimeline
d = load_yaml("examples/example_staged_injection.yaml")
ddb = {x['name']: {'N': x.get('N', 0.0), 'Mx': x.get('Mx', 0.0), 'My': x.get('My', 0.0)} for x in d['demands']}
tl = ConstructionTimeline.from_block(d['construction_history'])
res = tl.resolve(d['section'], ddb)
for a in ['grout_eps_init', 'stress_sigma', 'stressed', 'grouted', 'pre_post', 'datums', 'explicit_datums', 'ledger', 'emission_ledgers']:
    print("==", a); pprint.pprint(getattr(res, a), width=160, depth=5)
