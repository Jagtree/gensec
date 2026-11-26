"""Removal of loaded bars in a staged ULS combination (input of v05 without the sls block), through `gensec run`.
Statics: 4 phi 20 carry part of G; when they are removed with no change of the external load, the external demand
stays N = -900 kN and the section that must carry it is plain concrete:
   N_Rd = 0.85*40/1.5*(90000 - 1256.64) = 2011.5 kN (holes) / 2040.0 kN (holes filled).
Final external N = -900 - 300*f: f = 1.0 -> -1200 ; f = 2.5 -> -1650 ; f = 4.0 -> -2100 kN (> N_Rd: not verified)."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs, v05_deactivation as V
Y0 = V.Y[:V.Y.index("    sls:")] + "output: {generate_mx_my: false, generate_3d_surface: false, generate_moment_curvature: false}\n"
def run(fac):
    y = Y0.replace("components: [{ref: Q, factor: 1.0}]", "components: [{ref: Q, factor: %r}]" % fac)
    out, js, names, d = gs.run_cli(y, extra=("--n-points", "60"))
    return js["combination_summary.json"]["combinations"][0], js.get("verification_statistics.json")
if __name__ == "__main__":
    for fac in (1.0, 2.5, 4.0):
        r, st = run(fac)
        print(f"--- Q factor {fac}: external N at the end = {-900 - 300*fac:.0f} kN | reported resultant {r['resultant']['N_kN']} kN | eta_governing {r.get('eta_governing')} inside {r.get('inside')} verified {r.get('verified')} | all_verified {st.get('all_verified')}")
        for s in r["stages"]:
            print(f"      {s['name']:13s} increment N {s['increment']['N_kN']:9.2f} | cumulative N {s['cumulative']['N_kN']:9.2f} | eta_norm {s.get('eta_norm')} eta_norm_beta {s.get('eta_norm_beta')}")
