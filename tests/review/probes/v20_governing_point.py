"""timeline.governing_point: verdict of an anchored combination over its anchor points.
Inputs are per-point results as the engine produces them (eta_governing / eta_norm, inside)."""
import warnings; warnings.simplefilter("ignore")
from gensec.solver.timeline import governing_point, _resolve_gamma_P
cases = {
 "one point unsolved (eta NaN), other 0.60": {"transfer": {"eta_governing": float("nan"), "inside": False}, "service": {"eta_governing": 0.60, "inside": True}},
 "one point without eta (None), other 0.60": {"transfer": {"eta_governing": None}, "service": {"eta_governing": 0.60, "inside": True}},
 "point outside with eta 1.0000 (capped)":   {"transfer": {"eta_governing": 1.0, "inside": False}, "service": {"eta_governing": 0.60, "inside": True}},
 "all points unsolved":                      {"transfer": {"eta_governing": float("nan")}, "service": {"eta_governing": None}},
}
for lab, c in cases.items():
    g = governing_point(c); print(f"{lab:42s} -> governing {g['governing_point']}, eta {g['eta_governing']}, verified {g['verified']}")
print("gamma_P 'unfavourable' with no provider:", _resolve_gamma_P("unfavourable", None), "| 'favourable':", _resolve_gamma_P("favourable", None))
