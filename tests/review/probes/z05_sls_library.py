"""SLS routines reachable only through the library (the YAML surface writes zone names only).
Case of y08, stage 1: 300x300, E_c = 30000, centred bonded tendon 1000 mm2, eps_pe = 5e-3, N = -500 kN.
  E_p = 195000 (intrinsic):  e = -1475e3/2.865e9 = -5.1483e-4 -> concrete -15.445, tendon 874.61 MPa
  tendon modulus overridden to 180000:  e = (-500e3 - 900e3)/(30000*89000 + 180e6) = -4.9123e-4 -> concrete -14.737, tendon 811.58
Key forms: ('zone', name), ('zone', index), material-name sugar, ('tendon', name), ('elem', union index); bad keys refused.
Injected `unbonded_sigma_p` (member-level stress of an unbonded tendon, which no YAML key can declare): 1500 MPa against
0.75*1860 = 1395 -> the stage must fail; 1300 -> pass."""
import sys, os, warnings, io, contextlib, copy
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs
with contextlib.redirect_stdout(io.StringIO()):
    import y08_staged_sls_ops as Y8
import gensec.solver.timeline_run as TR, gensec.solver.sls as SLS
def capture():
    """Run the YAML case once and capture the arguments of verify_sls_staged."""
    o = TR.verify_sls_staged; got = {}
    def w(section, stages, **kw): got.update(section=section, stages=stages, kw=kw); return o(section, stages, **kw)
    TR.verify_sls_staged = w
    try: TR.run_sls(gs.load(Y8.Y("{}", "{}")), n_points=30, biaxial=False)
    finally: TR.verify_sls_staged = o
    return got
def stage1(r): st = r["stages"][0]; return round(st["concrete"]["sigma_min_MPa"], 3), [round(e["sigma_MPa"], 2) for e in st["elements"]]
def T(f):
    try: return f()
    except BaseException as e: return f"{type(e).__name__}: {' '.join(str(e).split())[:150]}"
if __name__ == "__main__":
    g = capture(); sec, stages = g["section"], g["stages"]
    print("zone names:", getattr(sec, "zone_names", None), "| material names:", getattr(sec.bulk_material, "name", None), [getattr(t.material, "name", None) for t in sec.tendons])
    forms = {"('zone','base')": {("zone", "base"): 30000.0}, "('zone', 0)": {("zone", 0): 30000.0}, "material-name sugar": {getattr(sec.bulk_material, "name", "conc"): 30000.0},
             "zone + ('tendon','P1') = 180000": {("zone", "base"): 30000.0, ("tendon", "P1"): 180000.0}, "zone + ('elem', 0) = 180000": {("zone", "base"): 30000.0, ("elem", 0): 180000.0},
             "zone + ('tendon', 0) = 180000": {("zone", "base"): 30000.0, ("tendon", 0): 180000.0},
             "sugar and slot key together (slot wins)": {getattr(sec.bulk_material, "name", "conc"): 99999.0, ("zone", "base"): 30000.0}}
    for lab, m in forms.items(): print(f"moduli {lab}: {T(lambda: stage1(SLS.verify_sls_staged(sec, stages, moduli=m)))}")
    print("hand: (-15.445, [874.61]) ; with the tendon at 180000: (-14.737, [811.58])")
    for lab, m in {"none": None, "empty": {}, "('zone','nope')": {("zone", "nope"): 3e4}, "('blah', 0)": {("blah", 0): 3e4}, "('zone', True)": {("zone", True): 3e4}, "('zone', 5)": {("zone", 5): 3e4}, "key 3": {3: 3e4},
                   "negative modulus": {("zone", "base"): -3e4}, "NaN modulus": {("zone", "base"): float("nan")}, "('rebar', 0) on a section without bars": {("zone", "base"): 3e4, ("rebar", 0): 2e5}}.items():
        print(f"moduli {lab}: {T(lambda: stage1(SLS.verify_sls_staged(sec, stages, moduli=m)))}")
    for sp in (1500.0, 1300.0):
        st2 = [dict(s) for s in stages]; st2[0]["unbonded_sigma_p"] = {"T_ext": sp}
        r = T(lambda: SLS.verify_sls_staged(sec, st2, moduli={("zone", "base"): 30000.0}))
        print(f"unbonded_sigma_p {sp}:", r if isinstance(r, str) else ([(c["name"], c.get("value_MPa"), c.get("limit_MPa"), c.get("passed")) for c in r["stages"][0]["checks"] if "T_ext" in c["name"]], "stage verified", r["stages"][0].get("verified"), "| all", r["verified"]))
    print("sls_transformed_properties (no caller):", T(lambda: (lambda p: (round(p.area, 1), round(p.Ix, 0)))(SLS.sls_transformed_properties(sec, stages[0]["state"], {("zone", "base"): 30000.0}))), "| hand: A = 90000 + (6.5 - 1)*1000 = 95500 mm2 if the tendon were included (R-43: it is not)")
