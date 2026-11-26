"""
Independent reference for rectangular RC sections (review oracle).

Nothing here imports gensec.  Units: N, mm, MPa.  Sign: tension +,
strain plane given by edge strains (eps_bot at y=0, eps_top at y=h).
Moment M is taken about mid-height, positive when the TOP is compressed
(i.e. M = -sum(sigma*A*(y-h/2)) ... see `resultants`).

Concrete: parabola-rectangle (EN 1992-1-1 3.1.7 (3.17)-(3.18)):
    sigma = -fcd*(1-(1-eps/eps_c2)^n)   eps_c2 <= eps <= 0
    sigma = -fcd                        eps_cu2 <= eps < eps_c2
    no tension.
Steel: bilinear, E_s up to fyd, then slope (k-1)*fyd/(eps_uk-eps_yd)
(EN 1992-1-1 3.2.7 Fig. 3.8); k=1 -> horizontal branch.
The bulk integral is computed with composite Gauss-Legendre on
sub-intervals split at the kinks of the law (exact to quadrature
precision, no fibres).
"""
import numpy as np
from scipy.optimize import brentq

_GX, _GW = np.polynomial.legendre.leggauss(12)


class Conc:
    def __init__(self, fcd, eps_c2=-0.002, eps_cu2=-0.0035, n=2.0):
        self.fcd, self.ec2, self.ecu, self.n = fcd, eps_c2, eps_cu2, n

    def sig(self, e):
        e = np.asarray(e, float)
        s = np.zeros_like(e)
        m1 = (e <= 0) & (e >= self.ec2)
        s[m1] = -self.fcd * (1 - (1 - e[m1] / self.ec2) ** self.n)
        m2 = (e < self.ec2) & (e >= self.ecu * (1 + 1e-12))
        s[m2] = -self.fcd
        return s


class Steel:
    def __init__(self, fyd, Es=200000.0, eps_ud=0.01, k=1.0, eps_uk=None,
                 compression=True):
        self.fyd, self.Es, self.eud, self.k = fyd, Es, eps_ud, k
        self.euk = eps_uk if eps_uk is not None else eps_ud
        self.eyd = fyd / Es
        self.compression = compression

    def sig(self, e):
        e = np.asarray(e, float)
        a = np.abs(e)
        s = np.where(a <= self.eyd, self.Es * a,
                     self.fyd + (self.k - 1) * self.fyd
                     * (a - self.eyd) / max(self.euk - self.eyd, 1e-30))
        s = np.sign(e) * s
        if not self.compression:
            s = np.where(e < 0, 0.0, s)
        return s


class RectRC:
    """b x h rectangle; layers = [(y_from_bottom, As, Steel)]."""

    def __init__(self, b, h, conc, layers, embedded=True):
        self.b, self.h, self.c, self.layers = b, h, conc, layers
        self.embedded = embedded

    def resultants(self, eb, et):
        """N [N] (tension +) and M [N mm] about mid-height.
        M > 0 when the top fibre is the compressed one."""
        b, h, c = self.b, self.h, self.c
        kap = (et - eb) / h
        # break points of the law along y
        ys = {0.0, h}
        if abs(kap) > 1e-18:
            for e_k in (0.0, c.ec2, c.ecu):
                y = (e_k - eb) / kap
                if 0 < y < h:
                    ys.add(y)
        ys = sorted(ys)
        N = M = 0.0
        for a, bb in zip(ys[:-1], ys[1:]):
            y = 0.5 * (a + bb) + 0.5 * (bb - a) * _GX
            w = 0.5 * (bb - a) * _GW
            s = c.sig(eb + kap * y)
            N += b * np.sum(w * s)
            M += -b * np.sum(w * s * (y - h / 2))
        for lay in self.layers:
            y, As, st = lay[:3]
            e = eb + kap * y
            s = float(st.sig(e + (lay[3] if len(lay) > 3 else 0.0)))
            if self.embedded:
                s -= float(c.sig(np.array([e]))[0])
            N += As * s
            M += -As * s * (y - h / 2)
        return N, M

    # -- admissibility (EN 1992-1-1 6.1 Fig. 6.1) -------------------
    def admissible(self, eb, et, pivot_c=True, tol=1e-12):
        c = self.c
        emin, emax = min(eb, et), max(eb, et)
        if emin < c.ecu - tol:
            return False
        if pivot_c:
            f = 1 - c.ec2 / c.ecu
            if emin + f * (emax - emin) < c.ec2 - tol:
                return False
        kap = (et - eb) / self.h
        for lay in self.layers:
            y, As, st = lay[:3]
            e = eb + kap * y + (lay[3] if len(lay) > 3 else 0.0)
            if e > st.eud + tol:
                return False
            if st.compression and e < -st.eud - tol:
                return False
        return True

    def m_rd(self, N_target, n_scan=3000, pivot_c=True):
        """Largest M (top compressed positive) over admissible planes
        with N = N_target.  For each top strain the bottom strain is
        the unique root of N(eb) = N_target on [eps_cu2, 0.3] (N is
        non-decreasing in eb there); the plane is kept if admissible."""
        best, best_plane = -np.inf, None
        c = self.c
        eud = max(l[2].eud for l in self.layers)
        for et in np.linspace(c.ecu, eud, n_scan):
            f = lambda eb: self.resultants(eb, et)[0] - N_target
            lo, hi = c.ecu, 0.3
            flo, fhi = f(lo), f(hi)
            if flo > 0 or fhi < 0:
                continue
            eb = lo if flo == 0 else brentq(f, lo, hi, xtol=1e-15)
            if not self.admissible(eb, et, pivot_c, tol=1e-9):
                continue
            M = self.resultants(eb, et)[1]
            if M > best:
                best, best_plane = M, (eb, et)
        return best, best_plane

    def cloud(self, n=400, pivot_c=True, e_hi=None):
        """All admissible planes on an n x n grid of edge strains:
        arrays (N, M, eb, et)."""
        c = self.c
        e_hi = e_hi if e_hi is not None else max(l[2].eud for l in self.layers)
        g = np.unique(np.concatenate([np.linspace(c.ecu, 0, n // 2),
                                      np.linspace(0, e_hi, n // 2),
                                      np.linspace(0, 0.004, n // 3)]))
        out = []
        for et in g:
            for eb in g:
                if self.admissible(eb, et, pivot_c):
                    N, M = self.resultants(eb, et)
                    out.append((N, M, eb, et))
        return np.array(out)

    def n_limits(self, pivot_c=True):
        """(N_min compression, N_max tension) at uniform strain."""
        c = self.c
        e_c = c.ec2 if pivot_c else c.ecu
        Nc = self.resultants(e_c, e_c)[0]
        eud = min(l[2].eud for l in self.layers)
        Nt = self.resultants(eud, eud)[0]
        return Nc, Nt


class RectRCBiax:
    """Independent biaxial fibre reference for a b x h rectangle.

    Midpoint rule on an nx x ny grid (default 400 x 400: quadrature
    error O(h^2), < 1e-4 on resultants for these laws).  Bars are
    points (x, y, As, Steel).  Strain plane:
        eps(x, y) = e0 + kx*(y - h/2) - ky*(x - b/2)
    Resultants about the rectangle centre:
        N  = sum(sigma A),  Mx = sum(sigma A (y - h/2)),
        My = -sum(sigma A (x - b/2)).
    """

    def __init__(self, b, h, conc, bars, embedded=True, nx=400, ny=400):
        self.b, self.h, self.c, self.bars = b, h, conc, bars
        self.embedded = embedded
        xs = (np.arange(nx) + 0.5) * b / nx - b / 2
        ys = (np.arange(ny) + 0.5) * h / ny - h / 2
        self.X, self.Y = np.meshgrid(xs, ys)
        self.dA = (b / nx) * (h / ny)
        self.corners = np.array([[-b / 2, -h / 2], [b / 2, -h / 2],
                                 [b / 2, h / 2], [-b / 2, h / 2]])

    def resultants(self, e0, kx, ky):
        s = self.c.sig(e0 + kx * self.Y - ky * self.X) * self.dA
        N = s.sum(); Mx = (s * self.Y).sum(); My = -(s * self.X).sum()
        for (x, y, As, st) in self.bars:
            xr, yr = x - self.b / 2, y - self.h / 2
            e = e0 + kx * yr - ky * xr
            sg = float(st.sig(e))
            if self.embedded:
                sg -= float(self.c.sig(np.array([e]))[0])
            N += As * sg; Mx += As * sg * yr; My += -As * sg * xr
        return N, Mx, My

    def admissible(self, e0, kx, ky, pivot_c=True, tol=1e-9):
        ec = e0 + kx * self.corners[:, 1] - ky * self.corners[:, 0]
        emin, emax = ec.min(), ec.max()
        c = self.c
        if emin < c.ecu - tol:
            return False
        if pivot_c and emin + (1 - c.ec2 / c.ecu) * (emax - emin) < c.ec2 - tol:
            return False
        for (x, y, As, st) in self.bars:
            e = e0 + kx * (y - self.h / 2) - ky * (x - self.b / 2)
            if e > st.eud + tol or (st.compression and e < -st.eud - tol):
                return False
        return True

    def contour(self, N_target, n_theta=72, n_k=400):
        """Admissible (Mx, My) points at N = N_target: for each curvature
        direction theta and each curvature magnitude, e0 is solved for N
        (brentq) and the plane kept if admissible.  Returns the cloud;
        its convex hull is the reference Mx-My domain at N_target."""
        pts = []
        c = self.c
        for th in np.linspace(0, 2 * np.pi, n_theta, endpoint=False):
            ct, st_ = np.cos(th), np.sin(th)
            p = self.corners[:, 1] * ct - self.corners[:, 0] * st_
            span = p.max() - p.min()
            kmax = (0.0675 - c.ecu) / span
            for k in kmax * np.linspace(0, 1, n_k) ** 2:
                kx, ky = k * ct, k * st_
                f = lambda e0: self.resultants(e0, kx, ky)[0] - N_target
                lo = c.ecu - k * p.min() if k > 0 else c.ecu
                lo = c.ecu - (k * p).min()
                hi = 0.08
                flo, fhi = f(lo), f(hi)
                if flo > 0 or fhi < 0:
                    continue
                e0 = brentq(f, lo, hi, xtol=1e-13)
                if self.admissible(e0, kx, ky):
                    _N, Mx, My = self.resultants(e0, kx, ky)
                    pts.append((Mx, My))
        return np.array(pts)
