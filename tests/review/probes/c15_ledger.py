"""Pass 12 — coverage closure of solver/prestress_ledger.py (unit level: the ledger is bookkeeping, checked
against the invariant it states — one live side per tendon — and against its own flat dump)."""
import sys, os, io, contextlib, warnings
warnings.simplefilter("ignore")
H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, H); sys.path.insert(0, os.path.join(H, "..", "oracles"))
from closer import case, save
import gensec.solver.prestress_ledger as L
from gensec.solver.section_state import PrestressAction
P = "c15_ledger"
def led():
    g = L.PrestressLedger(tag="t")
    g.record_state(0, "P1", L.STATE_STRESSED, sigma=1300.0, pre_post="post")
    g.record_state(0, "P1", L.STATE_STRESSED, sigma=1250.0, pre_post="post", eps_init=1e-3)
    return g
case(P, "record_state on an existing cell updates it in place (sigma 1300 -> 1250, eps_init set)", lambda: (led().at(0, "P1").sigma, led().at(0, "P1").eps_init), ("eq", (1250.0, 1e-3), 0))
def pre_emit():
    g = L.PrestressLedger(); g.record_state(0, "S1", L.STATE_STRESSED, pre_post="pre"); g.record_emission(0, "S1", PrestressAction(-1e3, 0.0, 0.0))
    g.assert_single_side()
case(P, "a pretensioned tendon that emits a demand-side action violates the single-side rule", pre_emit, "raises:SingleSideViolation")
def both():
    g = L.PrestressLedger(); g.record_state(0, "P1", L.STATE_STRESSED, pre_post="post"); g.record_emission(0, "P1", PrestressAction(-1e3, 0.0, 0.0))
    g.assert_single_side(bonded_at=lambda ei, t: True)
case(P, "a live demand-side action on a tendon reported bonded by the caller -> violation", both, "raises:SingleSideViolation")
def dump():
    g = led(); g.record_emission(0, "P1", PrestressAction(-1e3, 2e3, 0.0)); g.record_emission(0, "P1", PrestressAction(-5e2, 0.0, 0.0))
    g.cancel(1, "P1", lambda a: PrestressAction(-a.N, -a.Mx, -a.My))
    g.record_substep(0, 1, "P1", sigma=1240.0)
    g.record_zone(0, 0, plane=(1e-4, 0.0, 0.0), props={"E": 30000.0, "phi": None}, age=28.0)
    d = g.as_dict()
    return (d.get("t.step[000].tendon[P1].emitted[0].Mx"), d.get("t.step[000].tendon[P1].emitted[0].cancelled"), d.get("t.step[000].zone[00].plane.eps0"),
            "t.step[000].zone[00].props.phi" in d, d.get("t.step[000].zone[00].props.E"), d.get("t.step[000].zone[00].age"))
case(P, "as_dict: emissions (with cancellation), substeps and zone entries (plane triple, dict with a None skipped, scalar)", dump,
     lambda r: r[0] == 2e3 and r[1] is True and r[2] == 1e-4 and r[3] is False and r[4] == 30000.0 and r[5] == 28.0)
save(P)
