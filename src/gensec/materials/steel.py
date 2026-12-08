# ---------------------------------------------------------------------------
# GenSec — Copyright (c) 2026 Andrea Albero
#
# This file is part of GenSec.
#
# GenSec is free software: you can redistribute it and/or modify it under
# the terms of the GNU Affero General Public License as published by the
# Free Software Foundation, either version 3 of the License, or (at your
# option) any later version.
#
# GenSec is distributed in the hope that it will be useful, but WITHOUT
# ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
# FITNESS FOR A PARTICULAR PURPOSE.  See the GNU Affero General Public
# License for more details.
#
# You should have received a copy of the GNU Affero General Public License
# along with GenSec.  If not, see <https://www.gnu.org/licenses/>.
# ---------------------------------------------------------------------------
r"""
Reinforcing steel constitutive law — elastic-plastic with optional hardening.

When `numba <https://numba.pydata.org>`_ is installed, the
element-wise stress and tangent kernels are JIT-compiled to native
code.  If *numba* is not available the pure-NumPy path is used
transparently.
"""

import numpy as np
from dataclasses import dataclass, field
from .base import Material, ReferenceModulus
from ..tolerances import limit_upper

# ------------------------------------------------------------------
#  Optional Numba acceleration
# ------------------------------------------------------------------
try:
    from numba import njit
    _HAS_NUMBA = True
except ImportError:  # pragma: no cover
    _HAS_NUMBA = False

    def njit(*args, **kwargs):           # noqa: E303
        """No-op decorator when Numba is absent."""
        def _passthrough(fn):
            return fn
        if args and callable(args[0]):
            return args[0]
        return _passthrough


@njit(cache=True)
def _steel_stress_kernel(eps_flat, Es, fyd, ftd, eps_yd, eps_su,
                         works_in_compression):
    r"""
    Numba-accelerated stress kernel for elastic-plastic steel.

    Parameters
    ----------
    eps_flat : numpy.ndarray
        1-D strain array.
    Es : float
        Young's modulus [MPa].
    fyd : float
        Design yield strength [MPa].
    ftd : float
        Design ultimate strength [MPa].
    eps_yd : float
        Yield strain (positive).
    eps_su : float
        Ultimate strain (positive).
    works_in_compression : bool
        If False, compressive stress is zero.

    Returns
    -------
    numpy.ndarray
        1-D stress array.
    """
    out = np.zeros(eps_flat.shape[0], dtype=np.float64)
    hard_range = eps_su - eps_yd
    for i in range(eps_flat.shape[0]):
        e = eps_flat[i]
        if e >= 0.0:
            if e <= eps_yd:
                out[i] = Es * e
            elif e <= eps_su:
                out[i] = fyd + (ftd - fyd) * (e - eps_yd) / hard_range
            # else: 0 (rupture)
        elif works_in_compression:
            ea = -e
            if ea <= eps_yd:
                out[i] = Es * e
            elif ea <= eps_su:
                out[i] = -(fyd + (ftd - fyd) * (ea - eps_yd) / hard_range)
            # else: 0
    return out


@njit(cache=True)
def _steel_tangent_kernel(eps_flat, Es, fyd, ftd, eps_yd, eps_su,
                          works_in_compression):
    r"""
    Numba-accelerated tangent-modulus kernel for steel.

    .. math::

        E_t(\varepsilon) =
        \begin{cases}
            E_s & |\varepsilon| \le \varepsilon_{yd} \\
            \dfrac{f_{td} - f_{yd}}
                  {\varepsilon_{su} - \varepsilon_{yd}}
                & \varepsilon_{yd} < |\varepsilon| \le \varepsilon_{su} \\
            0 & |\varepsilon| > \varepsilon_{su}
        \end{cases}

    Parameters
    ----------
    eps_flat : numpy.ndarray
        1-D strain array.
    Es, fyd, ftd, eps_yd, eps_su : float
    works_in_compression : bool

    Returns
    -------
    numpy.ndarray
    """
    out = np.zeros(eps_flat.shape[0], dtype=np.float64)
    E_hard = (ftd - fyd) / (eps_su - eps_yd) if eps_su > eps_yd else 0.0
    for i in range(eps_flat.shape[0]):
        e = eps_flat[i]
        ea = abs(e)
        if e >= 0.0:
            if ea <= eps_yd:
                out[i] = Es
            elif ea <= eps_su:
                out[i] = E_hard
        elif works_in_compression:
            if ea <= eps_yd:
                out[i] = Es
            elif ea <= eps_su:
                out[i] = E_hard
    return out


# ------------------------------------------------------------------
#  Steel dataclass
# ------------------------------------------------------------------

@dataclass
class Steel(Material):
    r"""
    Elastic-plastic steel with optional linear hardening.

    .. math::

        \sigma_s(\varepsilon) =
        \begin{cases}
            E_s\,\varepsilon
                & |\varepsilon| \le \varepsilon_{yd} \\
            \mathrm{sign}(\varepsilon)\!\left[f_{yd}
                + (f_{td}-f_{yd})
                \dfrac{|\varepsilon|-\varepsilon_{yd}}
                      {\varepsilon_{uk}-\varepsilon_{yd}}\right]
                & \varepsilon_{yd} < |\varepsilon| \le \varepsilon_{su} \\
            0 & |\varepsilon| > \varepsilon_{su}
        \end{cases}

    with :math:`f_{td} = k\,f_{yd}`.  The top branch is the line from
    :math:`(\varepsilon_{yd}, f_{yd})` to :math:`(\varepsilon_{uk},
    k\,f_{yk}/\gamma_s)`, cut at :math:`\varepsilon_{su}`, the design
    ultimate strain :math:`\varepsilon_{ud}`: EN 1992-1-1 §3.2.7(2)a,
    Fig. 3.8, as quoted by REVIEW_02 R-11 (Phase 44 L-2; the EN text is
    not among the sources read for this build).  Until Phase 44 the line ended at :math:`(\varepsilon_{su},
    k f_{yd})`, which overstated the stress at :math:`\varepsilon_{ud}`
    whenever :math:`\varepsilon_{ud} < \varepsilon_{uk}` (+1.4 % for
    class C: 450.0 instead of 443.97 MPa).  The strain limits are the
    closed band of :func:`~gensec.tolerances.limit_upper` (R-55, L-1).

    Parameters
    ----------
    fyk : float
        Characteristic yield strength [MPa].
    gamma_s : float
        Partial safety factor.
    Es : float
        Young's modulus [MPa].
    k_hardening : float
        :math:`k = f_t/f_y`, the ratio reached at
        :math:`\varepsilon_{uk}` (1.0 is perfectly plastic).
    eps_su : float
        Design ultimate strain :math:`\varepsilon_{ud}`, where the law is
        cut (:math:`0.9\,\varepsilon_{uk}` in the review's reading of
        EN 1992-1-1; declared, never derived here).
    works_in_compression : bool
        If False, compressive stress is zero.
    eps_uk : float
        Characteristic strain at maximum load, :math:`\varepsilon_{uk}
        \ge \varepsilon_{su}`: the end of the hardening line.  Required,
        keyword-only (Phase 44, L-2).  ``eps_uk = eps_su`` reproduces the
        law of Phases 39-43.

    Every field is **required**.  Until Phase 39 all six carried
    defaults (450 MPa, 1.15, 200 000 MPa, 1.0, 0.01, True), so a
    ``type: steel`` with no constant at all loaded as a Eurocode
    reinforcing bar (AUD-B-3).  The container states no value the input
    did not give.

    Attributes
    ----------
    fyd : float
        Design yield strength [MPa].
    ftd : float
        Design ultimate strength [MPa].
    eps_yd : float
        Yield strain.
    """

    fyk: float
    gamma_s: float
    Es: float
    k_hardening: float
    eps_su: float
    works_in_compression: bool
    # Phase 44 L-2 (R-11): keyword-only, so the positional order of the
    # six fields above is unchanged.
    eps_uk: float = field(kw_only=True)

    def reference_modulus(self):
        r"""
        :math:`E_s` [MPa], at no reference age.

        Intrinsic to the constitutive law rather than normative: the
        elastic modulus of reinforcing steel is a property of the law
        the engineer chose, not a value a code derives from a strength
        class, and it does not age over the life of a structure.

        Returns
        -------
        ReferenceModulus
        """
        return ReferenceModulus(
            value=float(self.Es), reference_age=None,
            source="intrinsic to the constitutive law (E_s)")

    def __post_init__(self):
        r"""
        Validate the declared law and publish its design values.

        Refused, one line per defect (AUD-B-4): a non-positive
        :math:`f_{yk}`, :math:`\gamma_s` or :math:`E_s`;
        :math:`k < 1`, which turns the hardening branch into a softening
        one; :math:`\varepsilon_{su} \le \varepsilon_{yd}`, a bar that
        ruptures before it yields.  Until Phase 39 all of them loaded and
        were integrated.

        Raises
        ------
        ValueError
            Naming every defect, its field and the value seen.
        """
        defects = []
        for name in ("fyk", "gamma_s", "Es"):
            value = getattr(self, name)
            if not (value > 0.0):
                defects.append(f"Steel.{name} = {value!r} is not "
                               f"positive")
        if defects:
            raise ValueError("\n".join(f"  - {d}" for d in defects))
        self.fyd = self.fyk / self.gamma_s
        self.ftd = self.fyd * self.k_hardening
        self.eps_yd = self.fyd / self.Es
        if not (self.k_hardening >= 1.0):
            defects.append(
                f"Steel.k_hardening = {self.k_hardening!r} is below 1: "
                f"f_td = k f_yd would fall below f_yd, a softening "
                f"branch where the law describes hardening")
        if not (self.eps_su > self.eps_yd):
            defects.append(
                f"Steel.eps_su = {self.eps_su!r} is not above eps_yd = "
                f"f_yd / E_s = {self.eps_yd!r}: the bar would rupture "
                f"before it yields")
        if not (self.eps_uk >= self.eps_su):
            defects.append(
                f"Steel.eps_uk = {self.eps_uk!r} is below eps_su = "
                f"{self.eps_su!r}: the hardening line ends at eps_uk and is "
                f"cut at eps_su (the design ultimate strain), which cannot "
                f"lie beyond it")
        if defects:
            raise ValueError("\n".join(f"  - {d}" for d in defects))
        self._publish_cut()

    def _publish_cut(self):
        r"""
        The closed strain limit (R-55 / D6, Phase 44 L-1).

        The law holds up to :func:`~gensec.tolerances.limit_upper` of
        :math:`\varepsilon_{su}`, the band admissibility reads: a strain
        *at* the limit carries the law's stress, never zero.  The top
        branch is the straight line through :math:`(\varepsilon_{yd},
        f_{yd})` with slope :attr:`E_hard`; :attr:`_f_cut` is its value
        at the end of the band, so the compiled kernels (whose signature
        is fixed) draw the same line.
        """
        # R-11 (L-2): the line ends at (eps_uk, k f_yd), not at eps_su.
        self.E_hard = (self.ftd - self.fyd) / (self.eps_uk - self.eps_yd)
        self._eps_cut = limit_upper(self.eps_su)
        self._f_cut = self.fyd + self.E_hard * (self._eps_cut - self.eps_yd)

    @property
    def slack_in_compression(self):
        r"""``True`` when the law carries no compression: below
        :attr:`eps_min` (0) it is slack, stress 0, not failed (Phase 40,
        AUD-D-1 / F-4) -- the compressive counterpart of
        :attr:`~gensec.materials.base.Material.cracks_in_tension`."""
        return not self.works_in_compression

    @property
    def eps_min(self):
        return -self.eps_su if self.works_in_compression else 0.0

    @property
    def eps_max(self):
        return self.eps_su

    @property
    def E(self):
        r"""Elastic modulus :math:`E_s` [MPa].

        Exposed under the common ``E`` name used by the
        homogenization machinery
        (:meth:`~gensec.geometry.geometry.GenericSection.compute_ideal_properties`)
        and mirrored on every material family
        (:class:`PrestressingSteel` exposes ``Ep`` as ``E``,
        :class:`~gensec.materials.concrete.Concrete` exposes
        ``Ec`` — fail-loud when unset).  Phase-7 hygiene edit
        (finding F0).
        """
        return self.Es

    # ------------------------------------------------------------------
    #  Scalar interface
    # ------------------------------------------------------------------

    def stress(self, eps):
        if eps >= 0:
            if eps <= self.eps_yd:
                return self.Es * eps
            elif eps <= self._eps_cut:
                return self.fyd + self.E_hard * (eps - self.eps_yd)
            return 0.0
        if not self.works_in_compression:
            return 0.0
        ea = abs(eps)
        if ea <= self.eps_yd:
            return self.Es * eps
        elif ea <= self._eps_cut:
            return -(self.fyd + self.E_hard * (ea - self.eps_yd))
        return 0.0

    def tangent(self, eps):
        r"""
        Scalar tangent modulus :math:`E_t = d\sigma_s / d\varepsilon`.

        Returns
        -------
        float
        """
        ea = abs(eps)
        if eps >= 0.0 or self.works_in_compression:
            if ea <= self.eps_yd:
                return self.Es
            if ea <= self._eps_cut:
                return self.E_hard
        return 0.0

    # ------------------------------------------------------------------
    #  Vectorized interface (any-shape, Numba-accelerated when available)
    # ------------------------------------------------------------------

    def stress_array(self, eps):
        r"""
        Vectorized stress computation.

        Accepts arrays of **any shape**.  When *numba* is installed,
        the inner loop is JIT-compiled.

        Parameters
        ----------
        eps : numpy.ndarray

        Returns
        -------
        numpy.ndarray
        """
        if _HAS_NUMBA:
            flat = np.ascontiguousarray(eps.ravel(), dtype=np.float64)
            # (f_cut, eps_cut) in place of (f_td, eps_su): the same top
            # line, carried to the end of the band (R-55, L-1).
            return _steel_stress_kernel(
                flat, self.Es, self.fyd, self._f_cut,
                self.eps_yd, self._eps_cut, self.works_in_compression,
            ).reshape(eps.shape)

        # Pure-NumPy fallback
        sigma = np.zeros_like(eps, dtype=np.float64)
        m_te = (eps >= 0) & (eps <= self.eps_yd)
        sigma[m_te] = self.Es * eps[m_te]
        m_tp = (eps > self.eps_yd) & (eps <= self._eps_cut)
        sigma[m_tp] = self.fyd + self.E_hard * (eps[m_tp] - self.eps_yd)
        if self.works_in_compression:
            ea = np.abs(eps)
            m_ce = (eps < 0) & (ea <= self.eps_yd)
            sigma[m_ce] = self.Es * eps[m_ce]
            m_cp = (eps < 0) & (ea > self.eps_yd) & (ea <= self._eps_cut)
            sigma[m_cp] = -(self.fyd
                            + self.E_hard * (ea[m_cp] - self.eps_yd))
        return sigma

    def tangent_array(self, eps):
        r"""
        Vectorized tangent modulus :math:`E_t = d\sigma_s / d\varepsilon`.

        .. math::

            E_t(\varepsilon) =
            \begin{cases}
                E_s & |\varepsilon| \le \varepsilon_{yd} \\
                \dfrac{f_{td} - f_{yd}}
                      {\varepsilon_{su} - \varepsilon_{yd}}
                & \varepsilon_{yd} < |\varepsilon|
                  \le \varepsilon_{su} \\
                0 & \text{otherwise}
            \end{cases}

        Parameters
        ----------
        eps : numpy.ndarray

        Returns
        -------
        numpy.ndarray
        """
        if _HAS_NUMBA:
            flat = np.ascontiguousarray(eps.ravel(), dtype=np.float64)
            return _steel_tangent_kernel(
                flat, self.Es, self.fyd, self._f_cut,
                self.eps_yd, self._eps_cut, self.works_in_compression,
            ).reshape(eps.shape)

        # Pure-NumPy fallback
        Et = np.zeros_like(eps, dtype=np.float64)
        ea = np.abs(eps)

        # Tension or symmetric compression
        if self.works_in_compression:
            m_e = ea <= self.eps_yd
            m_p = (ea > self.eps_yd) & (ea <= self._eps_cut)
        else:
            m_e = (eps >= 0) & (ea <= self.eps_yd)
            m_p = (eps >= 0) & (ea > self.eps_yd) & (ea <= self._eps_cut)

        Et[m_e] = self.Es
        Et[m_p] = self.E_hard
        return Et


# ------------------------------------------------------------------
#  Prestressing steel — EC2 §3.3 generic bilinear diagram
# ------------------------------------------------------------------

@njit(cache=True)
def _pssteel_stress_kernel(eps_flat, Ep, eps_el, sig_el, eps_ud,
                           E_hard, works_in_compression):
    r"""
    Numba-accelerated stress kernel for the generic bilinear
    prestressing-steel diagram (EC2 §3.3.6).

    The diagram is fully described by four numbers and a hardening
    slope, leaving the *idealization* (horizontal vs. inclined top
    branch) entirely to the caller:

    - first (elastic) branch of slope ``Ep`` up to the proof point
      :math:`(\varepsilon_{el}, \sigma_{el})`;
    - second branch of slope ``E_hard`` up to the design ultimate
      strain :math:`\varepsilon_{ud}`;
    - zero beyond :math:`\varepsilon_{ud}` (rupture).

    The law is **symmetric**: the same shape is mirrored in
    compression so that a generic locked-in initial strain remains
    meaningful in either sign, consistent with treating the
    prestrain as a material-agnostic offset applied by the solver.

    Parameters
    ----------
    eps_flat : numpy.ndarray
        1-D **total** strain array (section strain + initial
        prestrain already added by the caller).
    Ep : float
        Modulus of elasticity of the prestressing steel [MPa].
    eps_el : float
        Strain at the end of the elastic branch (positive),
        :math:`\varepsilon_{el} = \sigma_{el}/E_p`.
    sig_el : float
        Stress at the end of the elastic branch (positive), i.e. the
        design proof stress :math:`f_{p0.1d}`.
    eps_ud : float
        Design ultimate strain (positive).
    E_hard : float
        Slope of the second branch [MPa].  Zero reproduces the
        horizontal-top idealization; a positive value reproduces the
        inclined branch towards :math:`f_{pd}` (or :math:`f_{pk}`).
    works_in_compression : bool
        If ``False``, compressive stress is zero.

    Returns
    -------
    numpy.ndarray
        1-D stress array [MPa].
    """
    out = np.zeros(eps_flat.shape[0], dtype=np.float64)
    for i in range(eps_flat.shape[0]):
        e = eps_flat[i]
        if e >= 0.0:
            if e <= eps_el:
                out[i] = Ep * e
            elif e <= eps_ud:
                out[i] = sig_el + E_hard * (e - eps_el)
            # else: 0 (rupture)
        elif works_in_compression:
            ea = -e
            if ea <= eps_el:
                out[i] = Ep * e
            elif ea <= eps_ud:
                out[i] = -(sig_el + E_hard * (ea - eps_el))
            # else: 0
    return out


@njit(cache=True)
def _pssteel_tangent_kernel(eps_flat, Ep, eps_el, eps_ud,
                            E_hard, works_in_compression):
    r"""
    Numba-accelerated tangent-modulus kernel for prestressing steel.

    .. math::

        E_t(\varepsilon) =
        \begin{cases}
            E_p & |\varepsilon| \le \varepsilon_{el} \\
            E_{\text{hard}}
                & \varepsilon_{el} < |\varepsilon| \le \varepsilon_{ud} \\
            0 & |\varepsilon| > \varepsilon_{ud}
        \end{cases}

    Parameters
    ----------
    eps_flat : numpy.ndarray
        1-D total strain array.
    Ep, eps_el, eps_ud, E_hard : float
    works_in_compression : bool

    Returns
    -------
    numpy.ndarray
        1-D tangent-modulus array [MPa].
    """
    out = np.zeros(eps_flat.shape[0], dtype=np.float64)
    for i in range(eps_flat.shape[0]):
        e = eps_flat[i]
        ea = abs(e)
        if e >= 0.0 or works_in_compression:
            if ea <= eps_el:
                out[i] = Ep
            elif ea <= eps_ud:
                out[i] = E_hard
    return out


@dataclass
class PrestressingSteel(Material):
    r"""
    Prestressing steel — generic bilinear design diagram (EC2 §3.3.6).

    This material implements the EC2 idealized stress-strain diagram
    for prestressing steel as a **generic** bilinear law, deliberately
    not committing to a single national-annex idealization.  The
    diagram is:

    .. math::

        \sigma_p(\varepsilon) =
        \begin{cases}
            E_p\,\varepsilon
                & |\varepsilon| \le \varepsilon_{el} \\[4pt]
            \operatorname{sign}(\varepsilon)\!\left[
                f_{p0.1d} + E_{\text{hard}}
                \bigl(|\varepsilon| - \varepsilon_{el}\bigr)\right]
                & \varepsilon_{el} < |\varepsilon| \le \varepsilon_{ud} \\[4pt]
            0 & |\varepsilon| > \varepsilon_{ud}
        \end{cases}

    where :math:`\varepsilon_{el} = f_{p0.1d}/E_p` is the strain at
    the proof point and

    .. math::

        E_{\text{hard}} =
        \frac{\sigma_{ud} - f_{p0.1d}}
             {\varepsilon_{ud} - \varepsilon_{el}}

    is the second-branch slope.  Choosing the second-branch endpoint
    stress :math:`\sigma_{ud}` recovers every common idealization:

    - :math:`\sigma_{ud} = f_{p0.1d}` → **horizontal** top branch
      (:math:`E_{\text{hard}} = 0`);
    - :math:`\sigma_{ud} = f_{pd}` → **inclined** branch towards the
      design tensile strength;
    - :math:`\sigma_{ud} = f_{pk}` → inclined branch towards the
      characteristic tensile strength (a characteristic-level diagram,
      :math:`\gamma_S = 1`).

    This material is **constitutive-only**: it knows nothing about
    prestrain, prestressing systems, bond, or losses.  The locked-in
    prestrain of a tendon is supplied by the geometry/solver layer as
    a per-element initial-strain offset (see
    :class:`~gensec.geometry.fiber.Tendon`), so that the same diagram
    can also serve generic initial-strain problems (shrinkage,
    thermal) without modification.

    Design values are expected to be supplied **already factored**.
    The mapping from characteristic strengths and a chosen limit
    state / national annex to design values lives in
    :mod:`~gensec.materials.ec2_bridge`
    (see :func:`~gensec.materials.ec2_bridge.prestress_from_ec2`),
    mirroring the concrete and structural-steel bridges.

    Parameters
    ----------
    f_p01d : float
        Design proof stress :math:`f_{p0.1d}` [MPa] (the 0.1 % proof
        stress divided by :math:`\gamma_S`).  End of the elastic
        branch.
    sigma_ud : float
        Stress [MPa] at the design ultimate strain
        :math:`\varepsilon_{ud}`.  Sets the second-branch slope;
        ``sigma_ud = f_p01d`` is the horizontal top branch.
    eps_ud : float
        Design ultimate strain (positive).
    Ep : float
        Modulus of elasticity [MPa].
    works_in_compression : bool
        If ``False``, the compressive branch returns zero.

    Every field is **required** (Phase 39).  Until then all five had
    defaults -- ``f_p01d = 1391.3`` (a Y1860 strand at
    :math:`\gamma_S = 1.15`), ``eps_ud = 0.02``, ``Ep = 195000``,
    ``works_in_compression = True`` -- and ``sigma_ud = 0`` was a
    sentinel for "horizontal".  The Eurocode route is
    :func:`gensec.materials.ec2_bridge.prestress_from_ec2`.

    Attributes
    ----------
    eps_el : float
        Strain at the end of the elastic branch,
        :math:`f_{p0.1d}/E_p`.
    E_hard : float
        Second-branch slope [MPa].

    Notes
    -----
    The EC2 §3.3.6 recommended design ultimate strain is
    :math:`\varepsilon_{ud} = 0.9\,\varepsilon_{uk}`; this material
    takes :math:`\varepsilon_{ud}` directly so that a national annex
    omitting the reduction is reachable by input.

    Examples
    --------
    Inclined-branch diagram for a Y1860S7 strand, fundamental ULS
    (:math:`\gamma_S = 1.15`), second branch towards :math:`f_{pk}`:

    >>> ps = PrestressingSteel(
    ...     f_p01d=1600.0 / 1.15,
    ...     sigma_ud=1860.0,            # towards f_pk (example)
    ...     eps_ud=0.9 * 0.035,
    ...     Ep=195000.0,
    ...     works_in_compression=False,
    ... )
    >>> round(ps.eps_el, 5)
    0.00714
    """

    f_p01d: float
    sigma_ud: float
    eps_ud: float
    Ep: float
    works_in_compression: bool

    def reference_modulus(self):
        r"""
        :math:`E_p` [MPa], at no reference age.

        Returns
        -------
        ReferenceModulus
        """
        return ReferenceModulus(
            value=float(self.Ep), reference_age=None,
            source="intrinsic to the constitutive law (E_p)")

    def __post_init__(self):
        r"""
        Validate the declared diagram, one line per defect.

        Refused: a non-positive :math:`f_{p0.1d}` or :math:`E_p`;
        :math:`\varepsilon_{ud} \le \varepsilon_{el}`, a strand that
        ruptures before it leaves the elastic branch (the second-branch
        slope used to be set to zero in silence); :math:`\sigma_{ud} <
        f_{p0.1d}`, a softening top branch.

        Raises
        ------
        ValueError
        """
        defects = []
        for name in ("f_p01d", "Ep"):
            value = getattr(self, name)
            if not (value > 0.0):
                defects.append(f"PrestressingSteel.{name} = {value!r} "
                               f"is not positive")
        if defects:
            raise ValueError("\n".join(f"  - {d}" for d in defects))
        self.eps_el = self.f_p01d / self.Ep
        if not (self.eps_ud > self.eps_el):
            defects.append(
                f"PrestressingSteel.eps_ud = {self.eps_ud!r} is not above "
                f"eps_el = f_p01d / Ep = {self.eps_el!r}: the strand "
                f"would rupture before it leaves the elastic branch")
        if not (self.sigma_ud >= self.f_p01d):
            defects.append(
                f"PrestressingSteel.sigma_ud = {self.sigma_ud!r} is below "
                f"f_p01d = {self.f_p01d!r}: a softening top branch")
        if defects:
            raise ValueError("\n".join(f"  - {d}" for d in defects))
        self.E_hard = ((self.sigma_ud - self.f_p01d)
                       / (self.eps_ud - self.eps_el))
        # R-55 / D6 (Phase 44 L-1): the law holds up to the end of the
        # band admissibility reads; a strand at its limit is not ruptured.
        self._eps_cut = limit_upper(self.eps_ud)

    @property
    def E(self):
        r"""Elastic modulus :math:`E_p` [MPa].

        Exposed under the common ``E`` name used by the homogenization
        machinery and by sections building lever-arm-weighted moduli.
        """
        return self.Ep

    @property
    def slack_in_compression(self):
        r"""``True`` when the law carries no compression: below
        :attr:`eps_min` (0) it is slack, stress 0, not failed (Phase 40,
        AUD-D-1 / F-4) -- the compressive counterpart of
        :attr:`~gensec.materials.base.Material.cracks_in_tension`."""
        return not self.works_in_compression

    @property
    def eps_min(self):
        """Most compressive admissible strain."""
        return -self.eps_ud if self.works_in_compression else 0.0

    @property
    def eps_max(self):
        """Most tensile admissible strain."""
        return self.eps_ud

    # ------------------------------------------------------------------
    #  Scalar interface
    # ------------------------------------------------------------------

    def stress(self, eps):
        r"""
        Evaluate stress for a single **total** strain value.

        Parameters
        ----------
        eps : float
            Total strain (section strain + locked-in prestrain).

        Returns
        -------
        float
            Stress [MPa].
        """
        if eps >= 0.0:
            if eps <= self.eps_el:
                return self.Ep * eps
            if eps <= self._eps_cut:
                return self.f_p01d + self.E_hard * (eps - self.eps_el)
            return 0.0
        if not self.works_in_compression:
            return 0.0
        ea = -eps
        if ea <= self.eps_el:
            return self.Ep * eps
        if ea <= self._eps_cut:
            return -(self.f_p01d + self.E_hard * (ea - self.eps_el))
        return 0.0

    def tangent(self, eps):
        r"""
        Scalar tangent modulus :math:`E_t = d\sigma_p / d\varepsilon`.

        Returns
        -------
        float
        """
        ea = abs(eps)
        if eps >= 0.0 or self.works_in_compression:
            if ea <= self.eps_el:
                return self.Ep
            if ea <= self._eps_cut:
                return self.E_hard
        return 0.0

    # ------------------------------------------------------------------
    #  Vectorized interface (any-shape, Numba-accelerated when available)
    # ------------------------------------------------------------------

    def stress_array(self, eps):
        r"""
        Vectorized stress computation over **total** strains.

        Accepts arrays of **any shape**.  When *numba* is installed,
        the inner loop is JIT-compiled.

        Parameters
        ----------
        eps : numpy.ndarray
            Total strain array.

        Returns
        -------
        numpy.ndarray
            Stress array [MPa], same shape as *eps*.
        """
        if _HAS_NUMBA:
            flat = np.ascontiguousarray(eps.ravel(), dtype=np.float64)
            return _pssteel_stress_kernel(
                flat, self.Ep, self.eps_el, self.f_p01d, self._eps_cut,
                self.E_hard, self.works_in_compression,
            ).reshape(eps.shape)

        sigma = np.zeros_like(eps, dtype=np.float64)
        ea = np.abs(eps)
        sign = np.sign(eps)

        if self.works_in_compression:
            m_e = ea <= self.eps_el
            m_p = (ea > self.eps_el) & (ea <= self._eps_cut)
        else:
            m_e = (eps >= 0) & (ea <= self.eps_el)
            m_p = (eps >= 0) & (ea > self.eps_el) & (ea <= self._eps_cut)

        sigma[m_e] = self.Ep * eps[m_e]
        sigma[m_p] = sign[m_p] * (
            self.f_p01d + self.E_hard * (ea[m_p] - self.eps_el))
        return sigma

    def tangent_array(self, eps):
        r"""
        Vectorized tangent modulus :math:`E_t = d\sigma_p/d\varepsilon`.

        Parameters
        ----------
        eps : numpy.ndarray

        Returns
        -------
        numpy.ndarray
            Same shape as *eps*.
        """
        if _HAS_NUMBA:
            flat = np.ascontiguousarray(eps.ravel(), dtype=np.float64)
            return _pssteel_tangent_kernel(
                flat, self.Ep, self.eps_el, self._eps_cut,
                self.E_hard, self.works_in_compression,
            ).reshape(eps.shape)

        Et = np.zeros_like(eps, dtype=np.float64)
        ea = np.abs(eps)
        if self.works_in_compression:
            m_e = ea <= self.eps_el
            m_p = (ea > self.eps_el) & (ea <= self._eps_cut)
        else:
            m_e = (eps >= 0) & (ea <= self.eps_el)
            m_p = (eps >= 0) & (ea > self.eps_el) & (ea <= self._eps_cut)
        Et[m_e] = self.Ep
        Et[m_p] = self.E_hard
        return Et
