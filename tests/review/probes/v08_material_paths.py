"""Material code paths not reached by the domain runs.
(1) scalar stress() / tangent() against the array versions and against central differences of the stress,
    for Steel (with and without hardening, with and without compression), PrestressingSteel (inclined, horizontal),
    Concrete (n = 2 and n = 1.4, with a tension branch) and TabulatedMaterial.
(2) Concrete with a tension branch against the declared law: sigma = Ec*eps up to fct, zero beyond.
(3) TabulatedMaterial: linear interpolation between declared points, zero outside (hand values)."""
import sys, os, warnings
warnings.simplefilter("ignore")
import numpy as np
from gensec.materials import Concrete, Steel
from gensec.materials.steel import PrestressingSteel
from gensec.materials.tabulated import TabulatedMaterial
import inspect
print("Concrete", inspect.signature(Concrete.__init__)); print("Steel", inspect.signature(Steel.__init__)); print("PrestressingSteel", inspect.signature(PrestressingSteel.__init__))
def check(name, m, lo, hi, n=4001):
    e = np.linspace(lo, hi, n)
    sa = np.asarray(m.stress_array(e), float); ss = np.array([float(m.stress(x)) for x in e])
    ta = np.asarray(m.tangent_array(e), float); ts = np.array([float(m.tangent(x)) for x in e])
    h = (hi - lo) / (n - 1) * 1e-3
    fd = (np.asarray(m.stress_array(e + h), float) - np.asarray(m.stress_array(e - h), float)) / (2 * h)
    d2 = np.zeros(n); d2[1:-1] = np.abs(sa[2:] - 2 * sa[1:-1] + sa[:-2])
    bad = d2 > 1e-3 * max(np.max(np.abs(sa)), 1.0)                 # a corner or a jump of the law
    for k_ in (1, 2, 3):
        bad = bad | np.roll(bad, k_) | np.roll(bad, -k_)
    ok = ~bad & np.isfinite(fd); ok[:4] = False; ok[-4:] = False
    i_ = np.argmax(np.where(ok, np.abs(ta - fd), 0.0))
    dt = abs(ta[i_] - fd[i_]) / max(np.max(np.abs(fd[ok])), 1.0)
    print(f"{name:42s} scalar vs array stress {np.max(np.abs(sa - ss)):.1e} MPa | scalar vs array tangent {np.max(np.abs(ta - ts)):.1e} | tangent vs central difference (away from corners) {dt:.1e} at eps = {e[i_]:.5f} (tangent {ta[i_]:.1f}, difference {fd[i_]:.1f}) | eps_min {m.eps_min:.5f} eps_max {m.eps_max:.5f}")
    return e, sa, ta
check("Steel, no hardening, compression", Steel(450.0, 1.15, 200000.0, 1.0, 0.0675, True, eps_uk=0.0675), -0.08, 0.08)
check("Steel, k = 1.15, compression", Steel(450.0, 1.15, 200000.0, 1.15, 0.0675, True, eps_uk=0.0675), -0.08, 0.08)
e, s, t = check("Steel, k = 1.15, no compression", Steel(450.0, 1.15, 200000.0, 1.15, 0.0675, False, eps_uk=0.0675), -0.08, 0.08)
print("    no-compression steel: stress at -1 permil =", float(s[np.argmin(abs(e + 0.001))]), "| beyond eps_su (+70 permil):", float(s[np.argmin(abs(e - 0.07))]))
check("PrestressingSteel inclined", PrestressingSteel(1391.3, 1589.0, 0.0315, 195000.0, False), -0.01, 0.04)
check("PrestressingSteel horizontal", PrestressingSteel(1391.3, 1391.3, 0.0315, 195000.0, False), -0.01, 0.04)
check("Concrete n = 2", Concrete(30.0, 1.5, 0.85, 2.0, -0.002, -0.0035, 0.0, 0.0), -0.004, 0.001)
check("Concrete fck 90: n = 1.4, eps_c2 2.6, eps_cu2 2.6", Concrete(90.0, 1.5, 0.85, 1.4, -0.0026, -0.0026, 0.0, 0.0), -0.003, 0.001)
c = Concrete(30.0, 1.5, 0.85, 2.0, -0.002, -0.0035, 2.0, 30000.0)
e, s, t = check("Concrete with tension fct = 2, Ec = 30000", c, -0.004, 0.001)
for x in (3e-5, 6e-5, 6.7e-5, 8e-5, 2e-4):
    print(f"    eps = {x:.1e}: sigma = {float(c.stress(x)):.4f} MPa (linear-brittle hand: {30000*x if 30000*x <= 2.0 else 0.0:.4f})")
tb = TabulatedMaterial([-0.003, -0.001, 0.0, 0.002, 0.01], [-30.0, -20.0, 0.0, 400.0, 420.0])
check("Tabulated", tb, -0.004, 0.012)
for x, hnd in ((-0.002, -25.0), (0.001, 200.0), (0.006, 410.0), (-0.0035, None), (0.011, None)):
    print(f"    tabulated eps = {x}: sigma = {float(tb.stress(x)):.3f} (hand {hnd if hnd is not None else 'outside the table'})")
