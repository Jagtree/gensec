"""Pass 12 — coverage closure of solver/capacity.py.
Section of s03 (300x500, 4 phi 20, reviewer's strip integration `ref_M` as the reference).
Physics oracles:
  * the scalar `_scan_chi` (no caller in the package) against ref_M at every scanned curvature;
  * cracking: the first cracked curvature reported by generate_moment_curvature on the same section with a linear
    tension branch (fct = 3 MPa, Ec = 30000 MPa) against the reviewer's cracking curvature (bottom fibre strain =
    fct/Ec at N = 0, from the same strip integration with the tension branch added);
  * symmetric section about y: |M(+chi_y)| = |M(-chi_y)|;
  * eta_demand on a degenerate (collinear) slice returns inf with a warning, never a finite eta.
Defensive branches (degenerate spans, Qhull failures) are reached with degenerate inputs or fault injection."""
import sys, os, io, copy, contextlib, warnings, types
warnings.simplefilter("ignore")
H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, H); sys.path.insert(0, os.path.join(H, "..", "oracles"))
import numpy as np, gs
from scipy.optimize import brentq
from closer import case, save
with contextlib.redirect_stdout(io.StringIO()):
    import s03_moment_curvature as S, q02_interval as Q
import gensec.solver.capacity as CP
P = "c11_capacity"
with contextlib.redirect_stdout(io.StringIO()):
    _, ctx = gs.verify(S.Y, n_points=40)
nmg = ctx["nm_gen"]

# ---- scalar scan against the strip reference ------------------------------------------------------------
def scal():
    r = nmg._scan_chi(0.0, 0.0, -2.5e-5, 25, 'x')
    chi = np.asarray(r["chi"] if isinstance(r, dict) else r[0], float); M = np.asarray(r["M"] if isinstance(r, dict) else r[1], float)
    errs = [abs(abs(M[i]) - abs(S.ref_M(chi[i], 0.0)[1])) / abs(S.ref_M(chi[i], 0.0)[1]) for i in range(len(chi)) if abs(chi[i]) > 1e-6 and np.isfinite(M[i])]
    return round(max(errs), 6), len(errs)
case(P, "_scan_chi (scalar, no caller) from chi = 0 vs strip reference: max relative moment error, points", scal, lambda r: r[0] < 5e-3 and r[1] >= 20)
def symy():
    a = nmg._scan_chi(0.0, 0.0, 2e-5, 10, 'y'); b = nmg._scan_chi(0.0, 0.0, -2e-5, 10, 'y')
    Ma = np.asarray(a["M"] if isinstance(a, dict) else a[1], float); Mb = np.asarray(b["M"] if isinstance(b, dict) else b[1], float)
    return float(np.nanmax(np.abs(np.abs(Ma) - np.abs(Mb))) / np.nanmax(np.abs(Ma)))
case(P, "_scan_chi about y on the y-symmetric section: |M(+chi)| = |M(-chi)| (max relative difference)", symy, lambda r: r < 1e-6)
def beyond():
    r = nmg._scan_chi(-1e8, -1e-6, -2e-5, 5, 'x'); M = np.asarray(r["M"] if isinstance(r, dict) else r[1], float)
    return bool(np.all(np.isnan(M)))
case(P, "_scan_chi at N = -100000 kN (beyond the section): every moment NaN, none invented", beyond, lambda r: r is True)
def ult():
    r = nmg._scan_chi(0.0, -1e-6, -6e-5, 60, 'x')
    return r.get("ultimate_chi") if isinstance(r, dict) else r[-1]
cu_ref = abs(brentq(lambda c: min(S.ref_M(c, 0.0)[3] + 0.0035, 0.01 - S.ref_M(c, 0.0)[2]), -6e-5, -1e-6))
case(P, f"_scan_chi ultimate curvature vs reference {cu_ref:.4e} 1/mm (within one scan step of 9.8e-7)", ult, lambda r: r is not None and abs(abs(float(r)) - cu_ref) <= 1.0e-6)

# ---- cracking ------------------------------------------------------------------------------------------
Ycr = S.Y.replace("fctm: 0.0, Ec: 0.0", "fctm: 3.0, Ec: 30000.0")
with contextlib.redirect_stdout(io.StringIO()):
    _, ctxc = gs.verify(Ycr, n_points=40)
nmc = ctxc["nm_gen"]
fct, Ec = 3.0, 30000.0
def conc_t(e):
    e = np.asarray(e, float); s = S.conc(e); t = (e > 0) & (e <= fct / Ec); s[t] = Ec * e[t]; return s
def NMt(e0, chi):
    e = e0 + chi * (S.ys - 250.0); s = conc_t(e)
    es = e0 + chi * (50.0 - 250.0); F = (np.clip(S.Es * es, -S.fyd, S.fyd) - float(conc_t(np.array([es]))[0])) * S.As
    return np.sum(s) * S.dA + F, np.sum(s * (S.ys - 250.0)) * S.dA + F * (50.0 - 250.0), e0 + chi * (0.0 - 250.0)
def bottom(chi):
    e0 = brentq(lambda e: NMt(e, chi)[0], -3e-2, 1e-1, xtol=1e-16); return NMt(e0, chi)
chi_cr = brentq(lambda c: bottom(c)[2] - fct / Ec, -2e-6, -1e-9, xtol=1e-16)
M_cr = abs(bottom(chi_cr)[1]) / 1e6
def crack():
    mc = nmc.generate_moment_curvature(0.0, n_chi=400)
    keys = [k for k in mc if "crack" in k]
    c = mc.get("cracking_chi_neg", mc.get("cracking_chi"))
    return keys, c
case(P, f"cracking curvature (sagging) vs reference chi_cr = {chi_cr:.4e} 1/mm, M_cr = {M_cr:.2f} kNm (one scan step tolerance)", crack,
     lambda r: r[1] is not None and abs(abs(float(r[1])) - abs(chi_cr)) <= 0.05 * abs(chi_cr) + 2e-7)
def crack_scalar():
    r = nmc._scan_chi(0.0, -1e-9, -2e-6, 200, 'x', eps_cr=nmc._cracking_strain_field(nmc.solver.sec))
    return r.get("cracking_chi") if isinstance(r, dict) else None
case(P, f"_scan_chi with eps_cr: cracking curvature vs reference {chi_cr:.4e}", crack_scalar, lambda r: r is not None and abs(abs(float(r)) - abs(chi_cr)) <= 0.02 * abs(chi_cr))
case(P, "_zone_cracking_strain: material with eps_ct > 0 and no EC2 bundle -> eps_ct", lambda: nmc._zone_cracking_strain(types.SimpleNamespace(eps_ct=1e-4)), ("eq", 1e-4, 0.0))
def crack_table():
    sec2 = copy.copy(nmc.solver.sec); object.__setattr__(sec2, "mat_indices", np.full(sec2.n_fibers, 7))
    return nmc._cracking_strain_field(sec2)
case(P, "[fault] _cracking_strain_field: fibre zone index beyond the zone table refused", crack_table, "raises:ValueError")

# ---- tendons in the scans ----------------------------------------------------------------------------
with contextlib.redirect_stdout(io.StringIO()):
    _, ctxt = gs.verify(Q.Y % {"wic": "false"}, n_points=30)
nmt = ctxt["nm_gen"]
def tscan():
    a = nmt._scan_chi(-500e3, 0.0, -1e-5, 10, 'x'); b = nmt._scan_chi_vectorized(-500e3, 0.0, -1e-5, 10, 'x')
    Ma = np.asarray(a["M"] if isinstance(a, dict) else a[1], float); Mb = np.asarray(b["M"] if isinstance(b, dict) else b[1], float)
    return float(np.nanmax(np.abs(Ma - Mb)) / np.nanmax(np.abs(Mb)))
case(P, "section with a tendon: scalar and vectorized scans agree (consistency, max rel. diff)", tscan, lambda r: r < 1e-3)

# ---- refusals and degenerate inputs --------------------------------------------------------------------
case(P, "generate(direction='z') refused", lambda: nmg.generate(n_points=10, direction='z'), "raises:ValueError")
case(P, "measure_concavity(direction='z') refused", lambda: nmg.measure_concavity(direction='z'), "raises:ValueError")
case(P, "generate_moment_curvature(direction='z') refused", lambda: nmg.generate_moment_curvature(0.0, direction='z'), "raises:ValueError")
case(P, "generate_polar_curvature(n_angles=2) refused", lambda: nmg.generate_polar_curvature(0.0, n_angles=2), "raises:ValueError")
case(P, "generate_polar_curvature(n_chi=1) refused", lambda: nmg.generate_polar_curvature(0.0, n_chi=1), "raises:ValueError")
def polar_u():
    pc = nmg.generate_polar_curvature(0.0, n_angles=4, n_chi=150)
    cu = np.asarray(pc.get("chi_u", pc.get("chi_ultimate", [np.nan])), float)
    return float(np.nanmin(np.abs(cu))), cu_ref
case(P, "generate_polar_curvature: ultimate curvature at N = 0 in the sagging direction vs reference (min over 4 directions <= reference*1.05)", polar_u, lambda r: np.isfinite(r[0]) and r[0] <= 1.05 * r[1])
case(P, "attained_moment(direction='y') at N = 0 (y-symmetric section: side +1 = side -1)",
     lambda: (nmg.attained_moment(0.0, direction='y', side=1, n_chi=60), nmg.attained_moment(0.0, direction='y', side=-1, n_chi=60)),
     lambda r: r[0] is not None and r[1] is not None and abs(r[0] - r[1]) <= 1e-3 * abs(r[0]))
def zero_span(f):
    o = nmg._chi_max_for_direction
    nmg._chi_max_for_direction = lambda *a, **k: (0.0, 0.0, 0.0)
    try: return f()
    finally: nmg._chi_max_for_direction = o
case(P, "[fault] attained_moment with a zero-span direction -> None", lambda: zero_span(lambda: nmg.attained_moment(0.0)), lambda r: r is None)
case(P, "[fault] generate_mx_my with every direction degenerate -> NaN contour + warning", lambda: zero_span(lambda: bool(np.all(np.isnan(nmg.generate_mx_my(0.0, n_angles=8)["Mx"])))), lambda r: r is True)
case(P, "[fault] generate_moment_curvature with a zero chi_max -> heuristic curvature range (silent fallback, see note)", lambda: zero_span(lambda: len(nmg.generate_moment_curvature(0.0, n_chi=20)["chi"])), lambda r: r > 0)
case(P, "_chi_max_for_direction on a single point -> zero span", lambda: nmg._chi_max_for_direction(1.0, 0.0, np.zeros(3), np.zeros(3))[0], ("eq", 0.0, 0.0))
case(P, "_compute_angle_params skips a zero-span direction", lambda: nmg._compute_angle_params(np.array([0.0]), np.zeros(3), np.zeros(3)), ("eq", [], 0))
N_t = float(np.max(ctx["nm_3d"]["N"]))
def degen():
    o = nmg._fcd_bulk; nmg._fcd_bulk = 1e12
    try: return bool(np.all(np.isnan(nmg.generate_mx_my(-500e3, n_angles=8)["Mx"])))
    finally: nmg._fcd_bulk = o
case(P, "[fault] generate_mx_my: contour radius below the degeneracy fraction of f_cd*B*H^2/4 -> NaN + warning", degen, lambda r: r is True)
def qhull_fail():
    import scipy.spatial as sp
    o = sp.ConvexHull
    def bad(*a, **k): raise sp.QhullError("forced")
    sp.ConvexHull = bad
    try:
        a = nmg.generate_mx_my(-500e3, n_angles=8)
        b = CP.NMDiagram.slice_mx_my_at_N(ctx["nm_3d"], -500.0) if hasattr(CP, "NMDiagram") else None
        c = nmg.eta_demand(-500e3, -50e6, 0.0)
        return bool(np.all(np.isnan(a["Mx"]))), b, c["eta"]
    finally: sp.ConvexHull = o
case(P, "[fault] Qhull failure: generate_mx_my -> NaN, slice_mx_my_at_N -> None, eta_demand -> inf", qhull_fail, lambda r: r[0] is True and r[1] is None and r[2] == float("inf"))
case(P, "eta_demand of a zero moment demand -> eta from the axial check only (runs)", lambda: nmg.eta_demand(-500e3, 0.0, 0.0), "runs")
case(P, "_ductility_at_direction on a plain concrete section (no yield strain) -> None",
     lambda: (lambda g: g._ductility_at_direction(0.0, 0.0, 50))(gs.verify(S.Y.split("  rebars:")[0] + "demands:\n  - {name: D, N_kN: -100.0, Mx_kNm: 0.0, My_kNm: 0.0}\n", n_points=20)[1]["nm_gen"]), lambda r: r is None)
def nodir():
    o = nmg._all_lx, nmg._all_ly
    nmg._all_lx, nmg._all_ly = np.zeros(3), np.zeros(3)
    try: return nmg._ductility_at_direction(0.0, 0.0, 20)
    finally: nmg._all_lx, nmg._all_ly = o
case(P, "[fault] _ductility_at_direction with zero span -> None", nodir, lambda r: r is None)
case(P, "_integrate_chunked_parallel: a batch smaller than one chunk runs serially, same values as integrate_batch",
     lambda: float(np.max(np.abs(np.asarray(CP._integrate_chunked_parallel(nmg.solver, np.array([-1e-3]), np.array([1e-6]), np.array([0.0]))[0]) - np.asarray(nmg.solver.integrate_batch(np.array([-1e-3]), np.array([1e-6]), np.array([0.0]))[0])))), ("eq", 0.0, 0.0))
case(P, "_ultimate_by_group with an empty element group: skipped (runs)",
     lambda: CP._ultimate_by_group(types.SimpleNamespace(element_limit_groups=lambda: [("rebar", [], -1.0, 1.0), ("bulk", [0], -0.0035, 1.0)]), np.array([[-0.004]]), np.zeros((1, 0)), np.zeros((1, 0))).tolist(), ("eq", [True], 0))
def nocrack():
    mc = nmc.generate_moment_curvature(-2000e3, chi_max=1e-6, n_chi=20)
    return mc["diagnostics_neg"]["cracking_reason"], mc["diagnostics_pos"]["cracking_reason"]
case(P, "moment-curvature at N = -2000 kN up to chi = 1e-6 (bottom fibre stays compressed): no cracking, reason 'no_tension_in_range'", nocrack, lambda r: "no_tension_in_range" in str(r))
Yext = (Q.Y % {"wic": "false"}).replace("{name: P1, y: 150, x: 150, Ap: 1000, material: strand, eps_pe: 0.0, bonded: true, embedded: true}", "{name: P1, y: -200, x: 150, Ap: 1000, material: strand, eps_pe: 0.0, bonded: true, embedded: false}")
def ext_polar():
    with contextlib.redirect_stdout(io.StringIO()):
        g = gs.verify(Yext, n_points=20)[1]["nm_gen"]
    pc = g.generate_polar_curvature(0.0, n_angles=4, n_chi=40)
    return np.round(np.asarray(pc.get("chi_u", pc.get("chi_ultimate")), float), 10).tolist()
case(P, "polar curvature with a tendon outside the bulk (span set by the tendon): directions where no bulk/bar limit is reached take the last curvature", ext_polar, "runs")
def reason(N, cm):
    mc = nmc.generate_moment_curvature(N, chi_max=cm, n_chi=40); return mc["diagnostics_neg"]["cracking_reason"]
def below():
    out = {}
    for cm in (3.2e-6, 3.4e-6, 3.6e-6, 3.8e-6, 4.0e-6):
        out[cm] = reason(-2000e3, cm)
    return out
case(P, "moment-curvature at N = -2000 kN, chi_max 3.2e-6 .. 4e-6: label never below_threshold (R-60, dead branch)", below, lambda r: "below_threshold" not in r.values())
case(P, "moment-curvature at N = -100000 kN (no plane converges): reason 'no_convergence'", lambda: reason(-1e8, 1e-6), ("eq", "no_convergence", 0))
def fake_contour(pts):
    o = nmg.generate_mx_my
    nmg.generate_mx_my = lambda *a, **k: {"Mx": np.asarray(pts[0], float), "My": np.asarray(pts[1], float)}
    return o
th = np.linspace(0, 2 * np.pi, 40, endpoint=False)
def away():
    o = fake_contour((1e9 + 1e8 * np.cos(th), 1e8 * np.sin(th)))
    try: return nmg.eta_demand(-500e3, -1e6, 0.0)["eta"]
    finally: nmg.generate_mx_my = o
case(P, "[fault] DEFECT (R-55 note): eta_demand, circular contour excluding the origin, demand pointing away: FINITE eta returned (no capacity along the ray)", away, lambda r: np.isfinite(r))
def coll():
    o = fake_contour(([0.0, 1e6, 2e6, 3e6], [0.0, 1e6, 2e6, 3e6]))
    try: return nmg.eta_demand(-500e3, -1e6, 0.0)["eta"]
    finally: nmg.generate_mx_my = o
case(P, "[fault] eta_demand on a collinear contour (Qhull failure): eta = inf with a warning", coll, lambda r: r == float("inf"))
save(P)
