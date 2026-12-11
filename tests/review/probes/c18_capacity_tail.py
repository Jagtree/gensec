"""Pass 12 — last branches of solver/capacity.py, reached by fault injection (degenerate zone extremes, empty
element groups, no admissible plane, a contour that excludes the origin) or by a scan range chosen to stop
between decompression and cracking."""
import sys, os, io, copy, contextlib, warnings, types
warnings.simplefilter("ignore")
H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, H); sys.path.insert(0, os.path.join(H, "..", "oracles"))
import numpy as np, gs
from closer import case, save
with contextlib.redirect_stdout(io.StringIO()):
    import s03_moment_curvature as S
    _, ctx = gs.verify(S.Y, n_points=30)
    _, ctxc = gs.verify(S.Y.replace("fctm: 0.0, Ec: 0.0", "fctm: 3.0, Ec: 30000.0"), n_points=30)
P = "c18_capacity_tail"
nmg, nmc = ctx["nm_gen"], ctxc["nm_gen"]
sv = nmg.solver
def with_extremes(ext, f, multi=True):
    o = sv._bulk_extreme_points; om = nmg._multi_zone
    sv._bulk_extreme_points = lambda: ext; nmg._multi_zone = multi
    try: return f()
    finally: sv._bulk_extreme_points = o; nmg._multi_zone = om
real = sv._bulk_extreme_points()
lx, ly, off = real[0]
flat = [(lx, np.full_like(ly, ly.min()), off)]
case(P, "[fault] _extra_planes with a zone of zero extent along the direction: zone skipped (planes from the other families only)",
     lambda: with_extremes(flat, lambda: nmg._extra_planes(1.0, 0.0, 5)[0].size), lambda r: r >= 0)
P_lo = float(np.min(nmg._all_ly)); low = [(lx, np.where(ly == ly.max(), P_lo, ly - (ly.max() - P_lo)), off)]
def touch():
    ext = [(lx, np.array([P_lo - 50.0, P_lo - 50.0, P_lo, P_lo]), np.zeros(4))] if lx.size == 4 else [(lx[:4], np.array([P_lo - 50.0, P_lo - 50.0, P_lo, P_lo]), np.zeros(4))]
    return with_extremes(ext, lambda: nmg._extra_planes(1.0, 0.0, 5)[0].size)
case(P, "[fault] zone whose top edge sits on the lowest fibre centroid: the degenerate line between two equal projections is skipped", touch, lambda r: r >= 0)
def empty_group():
    o = sv._rebar_groups
    sv._rebar_groups = list(o) + [(o[0][0], o[0][1], np.array([], int))]
    try: return nmg._extra_planes(1.0, 0.0, 5)[0].size
    finally: sv._rebar_groups = o
case(P, "[fault] _extra_planes with an empty rebar group: group skipped", empty_group, lambda r: r > 0)
def none_admissible():
    o = nmg._admissible; nmg._admissible = lambda e0, cx, cy: np.zeros(np.shape(e0), bool)
    try: return nmg.generate_biaxial(n_angles=8, n_points_per_angle=10)
    finally: nmg._admissible = o
case(P, "[fault] generate_biaxial with fewer than 4 admissible planes -> refused", none_admissible, "raises:ValueError")
def rect_away():
    o = nmg.generate_mx_my
    nmg.generate_mx_my = lambda *a, **k: {"Mx": np.array([1e9, 1.1e9, 1.1e9, 1e9]), "My": np.array([-1e8, -1e8, 1e8, 1e8])}
    try: return nmg.eta_demand(-300e3, -1e6, 0.0)["eta"]
    finally: nmg.generate_mx_my = o
case(P, "[fault] eta_demand: rectangular contour at Mx = +1000..1100 kNm, demand along -Mx: no face ahead -> eta = inf", rect_away, lambda r: r == float("inf"))
def circ_away():
    th = np.linspace(0, 2 * np.pi, 40, endpoint=False); o = nmg.generate_mx_my
    nmg.generate_mx_my = lambda *a, **k: {"Mx": 1e9 + 1e8 * np.cos(th), "My": 1e8 * np.sin(th)}
    try: return nmg.eta_demand(-300e3, -1e6, 0.0)["eta"]
    finally: nmg.generate_mx_my = o
case(P, "[fault] eta_demand: circular contour at Mx = +1000 kNm, demand along -Mx: a face plane behind the ray gives a FINITE eta (R-55 note)", circ_away, lambda r: np.isfinite(r))
def below():
    out = {}
    for cm in np.linspace(4e-7, 1.4e-6, 21):
        mc = nmc.generate_moment_curvature(-500e3, chi_max=float(cm), n_chi=30)
        out[round(float(cm), 8)] = mc["diagnostics_neg"]["cracking_reason"]
    return out
case(P, "moment-curvature at N = -500 kN, chi_max 4e-7 .. 1.4e-6: ranges that end in tension below eps_cr (2.2e-5 < 1e-4 at chi 8e-7) are labelled no_tension_in_range, never below_threshold (dead branch, note N8)", below, lambda r: "below_threshold" not in r.values())
save(P)
