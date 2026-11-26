"""Ideal (homogenised) section properties with reinforcement, by hand.
rect 300x500, Ec = 30000; 4 phi 20 (As = 1256.64 mm2) at y = 50, Es = 200000, n = 6.6667.
Bars embedded in concrete (they displace it):
    A_id = 150000 + (n-1)*As = 157121.0 ;  yg = (150000*250 + (n-1)*As*50)/A_id = 240.936
    Ix_id = 3.125e9 + 150000*(250-240.936)^2 + (n-1)*As*(240.936-50)^2 + own inertia of bars (n-1)*4*pi*10^4/4
If the bars are simply added (n*As): A = 158377.6, yg = 239.421."""
import inspect, numpy as np, warnings
warnings.simplefilter("ignore")
from gensec.geometry import primitives as prim
from gensec.geometry.properties import compute_section_properties, HomogenizedRebar
print("HomogenizedRebar fields:", list(HomogenizedRebar.__dataclass_fields__) if hasattr(HomogenizedRebar, "__dataclass_fields__") else inspect.signature(HomogenizedRebar))
As1 = np.pi * 100.0; n = 200000 / 30000
f = list(HomogenizedRebar.__dataclass_fields__)
def bar(x):
    kw = {}
    for k in f:
        if k == "x": kw[k] = x
        elif k == "y": kw[k] = 50.0
        elif k in ("area", "A", "As"): kw[k] = As1
        elif k in ("E", "E_mat", "E_rebar"): kw[k] = 200000.0
        elif k in ("diameter", "d"): kw[k] = 20.0
        elif k == "embedded": kw[k] = True
    return HomogenizedRebar(**kw)
try:
    bars = [bar(x) for x in (50, 117, 183, 250)]
    p = compute_section_properties(prim.rect_poly(300, 500), rebars=bars, E_bulk=30000.0, E_ref=30000.0)
    Aid = 150000 + (n - 1) * 4 * As1; yg = (150000 * 250 + (n - 1) * 4 * As1 * 50) / Aid
    Ix = 3.125e9 + 150000 * (250 - yg) ** 2 + (n - 1) * 4 * As1 * (yg - 50) ** 2
    print(f"area {p.area:.1f} (embedded {Aid:.1f}; added {150000 + n*4*As1:.1f}) | yg {p.yg:.3f} ({yg:.3f}) | Ix {p.Ix:.5e} (point bars {Ix:.5e}; with own inertia {Ix + (n-1)*4*np.pi*10**4/4:.5e})")
except Exception as e:
    print("error:", type(e).__name__, e)
