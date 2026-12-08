"""Oracle suite O-3: constitutive tables, time-dependent formulas,
admissibility of hull vertices, prestressed domain, invariants.

References
----------
* EN 1992-1-1:2004 Table 3.1 (values typed by the reviewer).
* EN 1992-1-1 Annex B (B.1)-(B.12), 3.1.4(6) (3.9)-(3.13), 3.3.2(7)
  (3.28)-(3.30), typed by the reviewer in `_phi`, `_ecd`, `_relax`.
* EN 1992-1-1 6.1 / Fig. 6.1 admissibility predicate `oracles/admiss.py`.
* EN 1992-1-1 3.3.6(7) tendon design diagram in `ref_rc.Steel`.
* Invariants: mirror symmetry of a symmetric section; rotating the
  section by theta rotates the Mx-My domain by theta.
"""
import warnings
import numpy as np
import pytest
from scipy.spatial import ConvexHull
import gs
from admiss import plane_violations
from ref_rc import Conc, Steel, RectRC
from gensec.io_yaml import load_yaml
from gensec.materials import fben2
from gensec.materials.rheology import EC2RheologicalModel
from gensec.solver import FiberSolver, NMDiagram

T31 = {  # fck: (fcm, fctm, Ecm GPa, ec1, ecu1, ec2, ecu2, n, ec3, ecu3)
    12: (20, 1.6, 27, 1.8, 3.5, 2.0, 3.5, 2.0, 1.75, 3.5),
    25: (33, 2.6, 31, 2.1, 3.5, 2.0, 3.5, 2.0, 1.75, 3.5),
    50: (58, 4.1, 37, 2.45, 3.5, 2.0, 3.5, 2.0, 1.75, 3.5),
    55: (63, 4.2, 38, 2.5, 3.2, 2.2, 3.1, 1.75, 1.8, 3.1),
    60: (68, 4.4, 39, 2.6, 3.0, 2.3, 2.9, 1.6, 1.9, 2.9),
    70: (78, 4.6, 41, 2.7, 2.8, 2.4, 2.7, 1.45, 2.0, 2.7),
    80: (88, 4.8, 42, 2.8, 2.8, 2.5, 2.6, 1.4, 2.2, 2.6),
    90: (98, 5.0, 44, 2.8, 2.8, 2.6, 2.6, 1.4, 2.3, 2.6)}
TOL = (0.5, 0.05, 0.5, 0.05, 0.05, 0.05, 0.05, 0.03, 0.05, 0.05)


@pytest.mark.parametrize("fck", sorted(T31))
def test_ec2_table_3_1(fck):
    p = fben2(fck, ls='F', loadtype='slow', TypeConc='N', NA='EC2',
              time=28, fck_age=28)
    got = (p.fcm, p.fctm, p.ecm / 1e3, p.eps_c1 * 1e3, p.eps_cu1 * 1e3,
           p.eps_c2 * 1e3, p.eps_cu2 * 1e3, p.n_exp, p.eps_c3 * 1e3,
           p.eps_cu3 * 1e3)
    for g, r, t in zip(got, T31[fck], TOL):
        assert abs(g - r) <= t
    assert p.fcd == pytest.approx(1.0 * fck / 1.5)       # 3.1.6(1)P, a_cc = 1


def _phi(fck, cem, RH, h0, t, t0):
    fcm = fck + 8
    a1, a2, a3 = (35 / fcm) ** 0.7, (35 / fcm) ** 0.2, (35 / fcm) ** 0.5
    pRH = (1 + (1 - RH / 100) / (0.1 * h0 ** (1 / 3))) if fcm <= 35 else \
        (1 + (1 - RH / 100) / (0.1 * h0 ** (1 / 3)) * a1) * a2
    t0a = max(t0 * (9 / (2 + t0 ** 1.2) + 1) ** {"S": -1, "N": 0, "R": 1}[cem], 0.5)
    bH = min(1.5 * (1 + (0.012 * RH) ** 18) * h0 + 250, 1500) if fcm <= 35 else \
        min(1.5 * (1 + (0.012 * RH) ** 18) * h0 + 250 * a3, 1500 * a3)
    return pRH * 16.8 / np.sqrt(fcm) / (0.1 + t0a ** 0.2) * \
        ((t - t0) / (bH + t - t0)) ** 0.3


def _ecd(fck, cem, RH, h0, t, ts):
    fcm = fck + 8
    ad1 = {"S": 3, "N": 4, "R": 6}[cem]
    ad2 = {"S": 0.13, "N": 0.12, "R": 0.11}[cem]
    e0 = 0.85 * (220 + 110 * ad1) * np.exp(-ad2 * fcm / 10) * 1e-6 * \
        1.55 * (1 - (RH / 100) ** 3)
    kh = np.interp(h0, [100, 200, 300, 500], [1.0, 0.85, 0.75, 0.70])
    return (t - ts) / ((t - ts) + 0.04 * np.sqrt(h0 ** 3)) * kh * e0


@pytest.mark.parametrize("fck", [25, 45, 70])
@pytest.mark.parametrize("cem", ["S", "N", "R"])
@pytest.mark.parametrize("RH", [50, 80])
def test_annex_b_creep_and_shrinkage(fck, cem, RH):
    for Ac, u in ((240000.0, 2000.0), (60000.0, 1600.0)):
        m = EC2RheologicalModel(fck, cement_class=cem, RH=RH, A_c=Ac, u=u, relaxation_class=2)
        h0 = 2 * Ac / u
        for t0 in (3, 28, 90):
            for t in (365, 36500):
                assert m.phi_ec2(t, t0) == pytest.approx(
                    _phi(fck, cem, RH, h0, t, t0), rel=1e-9)
                assert abs(m.eps_cd(t, t0)) == pytest.approx(
                    _ecd(fck, cem, RH, h0, t, t0), rel=1e-9)
        assert abs(m.eps_ca(365)) == pytest.approx(
            (1 - np.exp(-0.2 * np.sqrt(365))) * 2.5 * (fck - 10) * 1e-6, rel=1e-9)


@pytest.mark.parametrize("cls,rho,c1,c2", [(1, 8.0, 5.39, 6.7),
                                           (2, 2.5, 0.66, 9.1),
                                           (3, 4.0, 1.98, 8.0)])
def test_relaxation_3_3_2(cls, rho, c1, c2):
    m = EC2RheologicalModel(45, cement_class="N", RH=70, A_c=240000, u=2000, relaxation_class=2)
    ms = m.with_steel(1860.0, relaxation_class=cls)
    for mu in (0.6, 0.7, 0.8):
        for t_h in (1000.0, 500000.0):
            ratio = c1 * rho * np.exp(c2 * mu) * (t_h / 1000) ** (0.75 * (1 - mu)) * 1e-5
            assert ms.relaxation(t_h / 24.0, mu) == pytest.approx(
                -ratio * mu * 1860.0, rel=1e-9)


@pytest.mark.parametrize("name", ["example_input", "example_tee",
                                  "example_annulus", "example_custom",
                                  "example_strand_only_slab",
                                  "example_external_tendon"])
def test_hull_vertices_are_admissible_states(name):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = load_yaml(f"examples/{name}.yaml")["section"]
        sv = FiberSolver(s)
        nm = NMDiagram(sv)
        for direction in ("x", "y"):
            out = nm.generate(n_points=50, direction=direction)
            P = np.column_stack([out["N"], out["M"]])
            for i in ConvexHull(P).vertices:
                cx, cy = ((out["chi"][i], 0.0) if direction == "x"
                          else (0.0, out["chi"][i]))
                assert plane_violations(s, sv.x_ref, sv.y_ref,
                                        out["eps0"][i], cx, cy) == []


@pytest.mark.parametrize("n_kn", [-5000, -2500, -1000, 0])
def test_prestressed_slab_against_oracle(n_kn):
    """examples/example_strand_only_slab.yaml: 1200x200, Ap = 700 mm2 at
    y = 40, eps_pe = 0.006, C45 (fcd = 30), Y1860S7 inclined diagram."""
    tend = Steel(1600 / 1.15, Es=195000.0, eps_ud=0.9 * 0.035,
                 k=1860 / 1600, eps_uk=0.035, compression=False)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        d = load_yaml("examples/example_strand_only_slab.yaml")
        out = NMDiagram(FiberSolver(d["section"])).generate(n_points=200)
    lo, hi = gs.hull_m_at_n(out["N"], out["M"], n_kn * 1e3)
    for y_t, got in ((40.0, -lo), (160.0, hi)):       # sagging, hogging
        ref = RectRC(1200.0, 200.0, Conc(30.0), [(y_t, 700.0, tend, 0.006)])
        m_ref, _ = ref.m_rd(n_kn * 1e3, n_scan=2500)
        assert got == pytest.approx(m_ref, rel=0.004)


def test_rotation_by_30_degrees_rotates_the_domain():
    B, H, A1 = 400.0, 600.0, np.pi / 4 * 20 ** 2
    xy = np.array([(50, 50), (200, 50), (350, 50), (50, 300), (350, 300),
                   (50, 550), (200, 550), (350, 550)], float)
    corn = np.array([(0, 0), (B, 0), (B, H), (0, H)], float)
    caps = {}
    for th_deg in (0, 30):
        th = np.deg2rad(th_deg)
        R = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
        ctr = np.array([B / 2, H / 2])
        P = (corn - ctr) @ R.T + ctr + 1000
        Q = (xy - ctr) @ R.T + ctr + 1000
        ext = "\n".join(f"      - [{p[0]!r}, {p[1]!r}]" for p in P.tolist())
        rb = "\n".join(f"    - {{y: {q[1]!r}, x: {q[0]!r}, As: {A1!r}, material: s, embedded: true}}"
                       for q in Q.tolist())
        y = gs.rect_yaml(B, H, [], fck=30.0, esu=0.01)
        a, b = y.index("section:"), y.index("demands:")
        y = (y[:a] + "section:\n  shape: custom\n  params:\n    exterior:\n"
             f"{ext}\n  bulk_material: c\n  mesh_size: 15\n"
             f"  mesh_method: grid\n  rebars:\n{rb}\n" + y[b:])
        _res, ctx = gs.verify(y, n_points=50)
        dom = ctx["engine"].domain
        caps[th_deg] = np.array([
            1e8 / dom.eta_path_norm_ray(N, 0, 0, N, np.cos(p + th) * 1e8,
                                        np.sin(p + th) * 1e8)
            for N in (-3000e3, -1000e3, 0.0)
            for p in np.deg2rad(np.arange(0, 360, 30))])
    assert caps[30] == pytest.approx(caps[0], rel=0.01)
