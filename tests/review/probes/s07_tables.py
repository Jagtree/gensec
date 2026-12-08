"""Tabulated normative values against the standard text.
EN 10025-2 Table 7 (min ReH [MPa] by nominal thickness): S235: 235 (<=16), 225 (16-40), 215 (40-100), 195 (100-150);
S275: 275, 265, 255 (40-63), 245 (63-80), 235 (80-100), 225; S355: 355, 345, 335, 325, 315, 295.
Rm min: t < 3: 360/430/510; 3 <= t <= 100: 360/410/470; 100 < t <= 150: 350/400/450.
EN 1992-1-1 7.2: k1 = 0.6 (characteristic), k2 = 0.45 (quasi-permanent), k3 = 0.8 fyk, k5 = 0.75 fpk;
5.10.2.2(5): 0.6 fck(t) at transfer; 5.10.3(2): tendon after transfer min(0.75 fpk, 0.85 fp0.1k)."""
import warnings; warnings.simplefilter("ignore")
from gensec.materials.en10025_properties import Steel_EN10025_2
from gensec.materials import verification_limits as V
REF = {"S235": [235, 225, 215, 215, 215, 195], "S275": [275, 265, 255, 245, 235, 225], "S355": [355, 345, 335, 325, 315, 295]}
T = [10, 20, 50, 70, 90, 120]
bad = 0
for g, ref in REF.items():
    got = [Steel_EN10025_2(g, t, young=200000.0).f_yk for t in T]
    flag = ["" if a == b else "  <-- differs" for a, b in zip(got, ref)]
    bad += sum(a != b for a, b in zip(got, ref))
    print(g, "f_yk at t =", T, ":", got, "| EN 10025-2:", ref, "".join(flag))
for t in (2.9, 3.0, 3.1):
    print(f"t = {t}: f_uk S235/S275/S355 =", [Steel_EN10025_2(g, t, young=200000.0).f_uk for g in REF], "| EN 10025-2: t < 3 -> 360/430/510 ; t >= 3 -> 360/410/470")
print("default arguments of Steel_EN10025_2: t = 0, young = 200000 (EN 1993-1-1 3.2.6: E = 210000 MPa)")
for kind in ("transfer", "characteristic", "quasi_permanent"):
    try:
        L = V.ec2_stress_limits(kind, fyk=500.0, fpk=1860.0)
        print(kind, "->", {k: v for k, v in vars(L).items() if k in ("k_c", "sigma_s_tens", "sigma_p_max")})
    except Exception as e:
        print(kind, "->", str(e)[:300])
