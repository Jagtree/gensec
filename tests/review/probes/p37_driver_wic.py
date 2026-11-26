"""R-19, confirmation on GenSec itself: same example, strand declared
`works_in_compression: true` (input copy only).  If the hypothesis of p36 holds the
driver must return the physical values 1245.93 | 1197.45 / 1254.54 MPa."""
import sys, os, warnings, numpy as np
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import gs, gensec.solver.posttension as pt
from gensec.solver.timeline import ConstructionTimeline
src = open("examples/example_staged_injection.yaml").read()
i = src.index("works_in_compression: false")
for lab, y in (("as shipped (false)", src), ("works_in_compression: true", src[:i] + "works_in_compression: true" + src[i + len("works_in_compression: false"):])):
    out = []
    o = pt.grout_selfconsistent
    def w(section, result, indices, _o=o, **kw):
        out.append(np.round(np.asarray(result.eps_pe_eff) * 195000, 2)); return _o(section, result, indices, **kw)
    pt.grout_selfconsistent = w
    d = gs.load(y)
    ddb = {x['name']: {'N': x.get('N', 0.0), 'Mx': x.get('Mx', 0.0), 'My': x.get('My', 0.0)} for x in d['demands']}
    res = ConstructionTimeline.from_block(d['construction_history']).resolve(d['section'], ddb)
    pt.grout_selfconsistent = o
    print(f"{lab:28s}: P1 after P2 jack {out[1][0]:8.2f} | final P1 {out[2][0]:8.2f}  P2 {out[2][1]:8.2f}")
