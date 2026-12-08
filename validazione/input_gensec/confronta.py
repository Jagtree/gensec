"""Confronto GenSec - riferimento per i casi validanti (GUIDA_COMPARAZIONE.md, paragrafi 4-5).

Uso, dalla radice del repository:
    uv run python validazione/input_gensec/confronta.py SP01 [SP02 ...]   # oppure: tutti
Casi: SP01-SP08 (piano imposto), SF01-SF04 (M_Rd a N_Ed), SF12, SF20 (tensioni elastiche),
SF13, SF16 (viscosita', ritiro, rilassamento EC2). SF05: usare `gensec run` (eta_2D, vedi scheda).
Scritto ma NON ancora eseguito: alla prima esecuzione controllare segni e unita' (GUIDA 3.3).
"""
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
KIP, KFT = 4448.2216, 1355817.95       # N, N*mm
IN = 25.4
ECU = 0.003
ES = 29000e3 * 0.00689476

# --------------------------------------------------------------------------- riferimenti
# Punti di controllo P-M: (nome, tipo, argomento, phi, phiPn rif. [kip], phiMn rif. [kip-ft]).
# tipo: "eps" = deformazione della barra tesa estrema (argomento: multiplo di eps_y, "tc" = eps_y + 0.003);
#       "P0" compressione uniforme a -0.003; "T" trazione uniforme; "M0" flessione semplice (N = 0).
def pm(phi_c, rows):
    return [(n, t, a, phi_c if p is None else p, P, M) for n, t, a, p, P, M in rows]

SP_PM = {
    "SP01": dict(fy=60.0, side=-1, pts=pm(0.65, [
        ("Po", "P0", None, None, 997.1, 0.0), ("fs=0", "eps", 0.0, None, 622.3, 169.86),
        ("fs=0.5fy", "eps", 0.5, None, 421.9, 220.05), ("bilanciato", "eps", 1.0, None, 270.9, 250.77),
        ("tension ctrl", "eps", "tc", 0.90, 171.6, 286.75), ("flessione", "M0", None, 0.90, 0.0, 213.96),
        ("max trazione", "T", None, 0.90, -432.0, 0.0)])),
    "SP02": dict(fy=80.0, side=-1, pts=pm(0.65, [
        ("Po", "P0", None, None, 1101.1, 0.0), ("fs=0", "eps", 0.0, None, 650.6, 182.84),
        ("fs=0.5fy", "eps", 0.5, None, 377.0, 235.45), ("bilanciato", "eps", 1.0, None, 175.4, 264.58),
        ("tension ctrl", "eps", "tc", 0.90, 67.0, 306.96), ("flessione", "M0", None, 0.90, 0.0, 278.95),
        ("max trazione", "T", None, 0.90, -576.0, 0.0)])),
    "SP03": dict(fy=60.0, side=-1, pts=pm(0.75, [
        ("Po", "P0", None, None, 1426.2, 0.0), ("fs=0", "eps", 0.0, None, 984.5, 208.16),
        ("fs=0.5fy", "eps", 0.5, None, 642.2, 281.43), ("bilanciato", "eps", 1.0, None, 389.2, 305.80),
        ("tension ctrl", "eps", "tc", 0.90, 26.6, 295.31), ("flessione", "M0", None, 0.90, 0.0, 288.09),
        ("max trazione", "T", None, 0.90, -548.6, 0.0)])),
    # SP04, lato -Y del PDF = ala (in alto) compressa = Mx < 0
    "SP04-Y": dict(yaml="SP04", fy=60.0, side=-1, pts=pm(0.65, [
        ("Po", "P0", None, None, 18357.3, 2605.20), ("fs=0", "eps", 0.0, None, 15461.0, 52236.95),
        ("fs=0.5fy", "eps", 0.5, None, 12519.6, 85349.18), ("bilanciato", "eps", 1.0, None, 10657.9, 97424.46),
        ("tension ctrl", "eps", "tc", 0.90, 11097.6, 138109.08), ("flessione", "M0", None, 0.90, 0.0, 27407.84),
        ("max trazione", "T", None, 0.90, -2369.5, 3823.88)])),
    # SP04, lato +Y = pilastro (in basso) compresso = Mx > 0
    "SP04+Y": dict(yaml="SP04", fy=60.0, side=+1, pts=pm(0.65, [
        ("fs=0", "eps", 0.0, None, 11614.0, 77723.02), ("fs=0.5fy", "eps", 0.5, None, 8417.7, 95118.91),
        ("bilanciato", "eps", 1.0, None, 6299.7, 98452.49), ("tension ctrl", "eps", "tc", 0.90, 5053.9, 116035.57),
        ("flessione", "M0", None, 0.90, 0.0, 48401.99)])),
}

# Piani imposti: normale n verso la compressione, c [in], phi, (phiPn, phiMnx, phiMny) di riferimento (mano).
def n_alpha(a_deg):                     # convenzione StructurePoint: n = (sin a, cos a)
    a = math.radians(a_deg)
    return (math.sin(a), math.cos(a))

SP_BI = {
    "SP05": dict(n=n_alpha(43.9), c=12.50, phi=1.0, ref=(425.37, 321.28, 200.64)),
    "SP06": dict(n=n_alpha(30.0), c=12.66, phi=0.65, ref=(315.60, 128.12, 62.12)),
    "SP07": dict(n=n_alpha(50.0), c=10.05, phi=0.75, ref=(352.64, 70.13, 83.15)),
    "SP08": dict(n=(math.cos(math.radians(30)), math.sin(math.radians(30))), c=36.12, phi=0.90,
                 ref=(1614.65, 19025.34, 2665.45)),
}

# SOFiSTiK in flessione retta: N_Ed [kN], |M_Ed| [kNm]
SF_RC = {"SF01": (0.0, 25.0), "SF02": (0.0, 135.0), "SF03": (0.0, 425.0), "SF04": (-1785.0, 382.0)}

# Tensioni elastiche al lembo inferiore / superiore: (yaml, E, {domanda: (sigma_inf, sigma_sup) attese})
SF_EL = {
    "SF12": [("SF12_cs0", 34000.0, {"I_P_cs0": (-12.47, None), "II_PG_cs0": (-4.82, None)}),
             ("SF12_cs1", 34000.0, {"III_P_cs1": (-11.76, None), "IV_PG_cs1": (-4.51, None)})],
    "SF20": [("SF20", 30000.0, {"Mz100": (-700.0, 300.0)})],
}


# --------------------------------------------------------------------------- utilita'
def load(name):
    from gensec.io_yaml import load_yaml
    return load_yaml(os.path.join(HERE, name + ".yaml"))


def dev(a, b):
    return "    -   " if abs(b) < 1e-9 else f"{100 * (a / b - 1):+7.2f} %"


def plane_from(sol, n, c):
    """Piano con eps = -ECU nel punto piu' compresso lungo n e asse neutro a distanza c."""
    sec = sol.section
    pts = list(sec.polygon.exterior.coords)
    top = max(n[0] * x + n[1] * y for x, y in pts)
    k = ECU / c
    chi_x, chi_y = -k * n[1], k * n[0]
    eps0 = -ECU + k * (top - (n[0] * sol.x_ref + n[1] * sol.y_ref))
    return eps0, chi_x, chi_y


def run_pm(key):
    from gensec.solver import FiberSolver, NMDiagram
    cfg = SP_PM[key]
    sec = load(cfg.get("yaml", key))["section"]
    sol = FiberSolver(sec)
    side = cfg["side"]                                   # -1: compresso in alto; +1: in basso
    n = (0.0, 1.0) if side < 0 else (0.0, -1.0)
    ys = [rb.y for rb in sec.rebars]
    _, ymin, _, ymax = sec.polygon.bounds
    d_t = (ymax - min(ys)) if side < 0 else (max(ys) - ymin)
    eps_y = cfg["fy"] * 6.89476 / ES
    print(f"\n{key}  (nominale = rif. fattorizzato / phi)")
    print(f"{'punto':14s} {'Pn rif':>10s} {'Pn GS':>10s} {'scarto':>9s} {'Mn rif':>11s} {'Mn GS':>11s} {'scarto':>9s}")
    for name, kind, arg, phi, Pf, Mf in cfg["pts"]:
        if kind == "P0":
            N, Mx, _ = sol.integrate(-ECU, 0.0, 0.0)
        elif kind == "T":
            N, Mx, _ = sol.integrate(0.05, 0.0, 0.0)
        elif kind == "M0":
            m = NMDiagram(sol).attained_moment(0.0, direction="x", side=side)
            N, Mx = 0.0, (side * m if m is not None else float("nan"))
        else:
            es = eps_y + 0.003 if arg == "tc" else arg * eps_y
            eps0, cx, cy = plane_from(sol, n, ECU * d_t / (ECU + es))
            N, Mx, _ = sol.integrate(eps0, cx, cy)
        P, M = -N / KIP, abs(Mx) / KFT
        print(f"{name:14s} {Pf/phi:10.1f} {P:10.1f} {dev(P, Pf/phi):>9s} {Mf/phi:11.2f} {M:11.2f} {dev(M, Mf/phi):>9s}")


def run_bi(key):
    from gensec.solver import FiberSolver
    cfg = SP_BI[key]
    sol = FiberSolver(load(key)["section"])
    eps0, cx, cy = plane_from(sol, cfg["n"], cfg["c"] * IN)
    N, Mx, My = sol.integrate(eps0, cx, cy)
    got = (-N / KIP, abs(Mx) / KFT, abs(My) / KFT)
    print(f"\n{key}  c = {cfg['c']} in, phi = {cfg['phi']}  (valori nominali)")
    for lab, g, rf in zip(("Pn [kip]", "Mnx [kip-ft]", "Mny [kip-ft]"), got, cfg["ref"]):
        print(f"  {lab:14s} rif {rf/cfg['phi']:10.2f}   GenSec {g:10.2f}   {dev(g, rf/cfg['phi'])}")


def run_sf_rc(key):
    from gensec.solver import FiberSolver, NMDiagram
    N_ed, M_ed = SF_RC[key]
    sol = FiberSolver(load(key)["section"])
    m = NMDiagram(sol).attained_moment(N_ed * 1e3, direction="x", side=-1)   # lembo superiore compresso
    M_rd = float("nan") if m is None else m / 1e6
    print(f"\n{key}  N_Ed = {N_ed} kN:  M_Rd = {M_rd:.2f} kNm,  M_Ed = {M_ed} kNm,  M_Ed/M_Rd = {M_ed / M_rd:.4f}"
          "  (atteso ~1.000; attained_moment e' un limite inferiore)")


def run_sf_el(key):
    from gensec.solver import FiberSolver
    for yname, E, exp in SF_EL[key]:
        data = load(yname)
        sol = FiberSolver(data["section"])
        _, ymin, _, ymax = data["section"].polygon.bounds
        for d in data["demands"]:
            name = d["name"] if isinstance(d, dict) else d.name
            if name not in exp:
                continue
            dd = d if isinstance(d, dict) else vars(d)
            s = sol.solve_equilibrium(N_target=dd["N_kN"] * 1e3, Mx_target=dd["Mx_kNm"] * 1e6)
            sig = [E * (s["eps0"] + s["chi_x"] * (y - sol.y_ref)) for y in (ymin, ymax)]
            for lab, g, rf in zip(("inferiore", "superiore"), sig, exp[name]):
                if rf is not None:
                    print(f"{key} {name:10s} sigma lembo {lab}: rif {rf:8.2f}  GenSec {g:8.2f} MPa  {dev(g, rf)}")


def run_rheo(key):
    from gensec.materials.rheology import EC2RheologicalModel
    m = EC2RheologicalModel(fck=35.0, cement_class="N", RH=80.0, A_c=1.0e6, u=4000.0)  # h0 = 500 mm
    if key == "SF13":
        t, t0, ts = 1.0e6, 28.0, 0.0
        phi = m.phi_ec2(t, t0)
        ecs = m.eps_cd(t, ts) + m.eps_ca(t)
        print(f"\nSF13 phi(t,t0): rif 1.393  GenSec {phi:.4f}  {dev(phi, 1.393)}")
        print(f"SF13 eps_cs   : rif 18.85e-5  GenSec {ecs*1e5:.2f}e-5 (modulo)  {dev(ecs, 18.85e-5)}")
    else:
        dsp = m.with_steel(f_pk=1770.0, relaxation_class=2).relaxation(1000.0 / 24.0, 0.724155)
        print(f"\nSF16 Delta sigma_pr (eq. 3.29, 1000 h, mu = 0.724155): rif -15.388  GenSec {dsp:.3f} MPa  {dev(dsp, -15.388)}")
        print("     (14.37 MPa del PDF include l'interazione con la sezione, eq. 5.46: non confrontato qui)")


def main(keys):
    allk = list(SP_PM) + list(SP_BI) + list(SF_RC) + list(SF_EL) + ["SF13", "SF16"]
    for k in (allk if keys in ([], ["tutti"]) else keys):
        if k in ("SP04",):
            run_pm("SP04-Y"); run_pm("SP04+Y")
        elif k in SP_PM:
            run_pm(k)
        elif k in SP_BI:
            run_bi(k)
        elif k in SF_RC:
            run_sf_rc(k)
        elif k in SF_EL:
            run_sf_el(k)
        elif k in ("SF13", "SF16"):
            run_rheo(k)
        else:
            print(f"{k}: caso non gestito (SF05: gensec run SF05.yaml e leggere eta_2D)")


if __name__ == "__main__":
    main(sys.argv[1:])
