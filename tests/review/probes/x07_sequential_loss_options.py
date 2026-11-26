"""prestress_transfer.sequential_posttension_loss — options not exercised before (the module has no caller in the package).
Section 400x1200 (A = 480000, I = 5.76e10 about the centroid, y_ref = 0), Ec = 35220.46, Ep = 195000, Es = 200000;
three tendons 1500 mm2 at y = -450, -400, -350, jacked to 1300 MPa in that order.
Reviewer's linear model (exact for section-level compatibility): at jack j the resisting section is the concrete, the
bars, the bonded tendons with (Ep - Ec)*Ap and the tendons already anchored but not bonded with Ep*Ap (they stretch or
shorten with the section at their level); the jack force is sigma_p0*Ap; every anchored tendon loses Ep*d_eps at its level.
 (a) no bars, none bonded: 'one_pass' ignores the stiffness of the anchored tendons; 'coupled' should reproduce the exact.
 (b) bars 4000 mm2 at y = -500 and 2000 mm2 at y = +500: hand with Es*As (bars added to a net concrete area)
     and with (Es - Ec)*As (bars replacing concrete of a gross area).
 (c) base load N = -2000 kN, M = 0 present before jacking: it must not change any loss (linear superposition)."""
import warnings, numpy as np
warnings.simplefilter("ignore")
from gensec.solver import prestress_transfer as PT
Ec, Ep, Es = 22000 * 4.8 ** 0.3, 195000.0, 200000.0
A, I = 480000.0, 400.0 * 1200.0 ** 3 / 12; yt = np.array([-450.0, -400.0, -350.0]); Ap, s0 = 1500.0, 1300.0
def exact(bars=(), bar_mode="Es", anchored_stiff=True):
    sig = np.zeros(3); anch = []
    for j in range(3):
        EA, ES, EI = Ec * A, 0.0, Ec * I
        for y, As in bars:
            e = Es if bar_mode == "Es" else Es - Ec; EA += e * As; ES += e * As * y; EI += e * As * y * y
        if anchored_stiff:
            for i in anch: EA += Ep * Ap; ES += Ep * Ap * yt[i]; EI += Ep * Ap * yt[i] ** 2
        a, b = np.linalg.solve([[EA, ES], [ES, EI]], [-s0 * Ap, -s0 * Ap * yt[j]])
        for i in anch: sig[i] += Ep * (a + b * yt[i])
        sig[j] = s0; anch.append(j)
    return sig
T = [dict(y=float(y), Ap=Ap, sigma_p0=s0) for y in yt]
if __name__ == "__main__":
    g1 = PT.sequential_posttension_loss(Ec, Es, Ep, Ac=A, Sc=0.0, Ic=I, tendons=T)["sigma_p_after"]
    g2 = PT.sequential_posttension_loss(Ec, Es, Ep, Ac=A, Sc=0.0, Ic=I, tendons=T, scheme="coupled")["sigma_p_after"]
    print("(a) one_pass:", np.round(g1, 3), "| coupled:", np.round(g2, 3))
    print("    hand, anchored tendons without stiffness:", np.round(exact(anchored_stiff=False), 3), "| with stiffness (exact):", np.round(exact(), 3))
    bars = [(-500.0, 4000.0), (500.0, 2000.0)]
    g3 = PT.sequential_posttension_loss(Ec, Es, Ep, Ac=A, Sc=0.0, Ic=I, tendons=T, rebars=[dict(y=y, As=a) for y, a in bars])["sigma_p_after"]
    print("(b) with bars, one_pass:", np.round(g3, 3), "| hand Es*As:", np.round(exact(bars, "Es", False), 3), "| hand (Es-Ec)*As:", np.round(exact(bars, "Es-Ec", False), 3))
    g4 = PT.sequential_posttension_loss(Ec, Es, Ep, Ac=A, Sc=0.0, Ic=I, tendons=T, base_N=-2000e3, base_M=0.0)
    print("(c) with base load:", np.round(g4["sigma_p_after"], 3), "| eps_ref_grout", np.array2string(np.asarray(g4["eps_ref_grout"]), precision=4))
