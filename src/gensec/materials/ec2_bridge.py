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
Bridge between EC2 property classes and GenSec materials.

Provides factory functions that create :class:`Concrete` and
:class:`Steel` GenSec material objects from the EC2 / EN 10025
property classes, automatically extracting all constitutive parameters.

This avoids hard-coding EC2 Table 3.1 values in GenSec — they are
computed once by the EC2 property classes and passed through.

Examples
--------
Create a C30/37 concrete for fundamental ULS, slow loading, at 28 days:

>>> from gensec.materials.ec2_bridge import concrete_from_ec2
>>> c = concrete_from_ec2(fck=30, ls='F', loadtype='slow', TypeConc='R',
...                       NA='French', time=28, enable_tension=False)
>>> c.fcd
17.0
>>> c.eps_cu2
-0.0035

Create an S355 structural steel plate, 20 mm thick:

>>> from gensec.materials.ec2_bridge import steel_from_en10025
>>> s = steel_from_en10025(grade='S355', t=20, young=200000.0,
...                        gamma_s=1.0, eps_su=0.05)
>>> s.fyk
345
"""

import numpy as np
from .concrete import Concrete
from .service_concrete import ServiceConcrete
from .steel import Steel, PrestressingSteel
from .ec2_properties import fben2, ConcClassFck
from .en10025_properties import Steel_EN10025_2
from .prestress_properties import fbpren, PrestressClassData


def concrete_from_ec2(fck, ls, loadtype, TypeConc, NA, time, *,
                      fck_age, enable_tension, tension_fct=None,
                      factors=None):
    r"""
    Create a GenSec :class:`Concrete` from EC2 Table 3.1 properties.

    This function instantiates the EC2 :class:`fben2` class to
    compute all EC2 properties (including the correct
    :math:`\varepsilon_{c2}`, :math:`\varepsilon_{cu2}`, :math:`n`,
    :math:`\alpha_{cc}`, :math:`\gamma_c` for the chosen National Annex
    and limit state), then builds a GenSec ``Concrete`` with those values.

    Parameters
    ----------
    fck : float
        Characteristic cylinder strength [MPa].
    ls : str
        Limit state: ``'F'``, ``'A'``, or a serviceability state
        (``'S'``, ``'QP'``, ``'C'``).
    loadtype : str
        ``'slow'`` or ``'fast'``.
    TypeConc : str
        Cement type: ``'R'``, ``'N'``, or ``'S'``.
    NA : str
        National Annex.
    time : float
        Concrete age [days].
    enable_tension : bool
        Keyword-only and **required**.  If ``True``, the returned
        :class:`Concrete` includes a linear tension branch whose
        tensile strength and modulus are taken from the EC2 property
        object.
    tension_fct : str
        Required when ``enable_tension`` is ``True``, refused when it
        is ``False`` (it would have no effect): ``'fctd'`` for
        :math:`f_{ctd,0.05}`, ``'fctm'`` for :math:`f_{ctm}`, ``'fctk'``
        for :math:`f_{ctk,0.05}`.  Until Phase 39 the branch defaulted
        to off and its strength to ``'fctd'``.

    Returns
    -------
    Concrete
        GenSec material with all parameters from EC2.

    Notes
    -----
    The returned ``Concrete`` object also carries an ``ec2`` attribute
    holding the full :class:`fben2` instance for access to all
    EN 1992-1-1 properties (fcm, fctm, Ecm, etc.).
    """
    # factors: the governing code's own (Phase 44 L-4), with NA None;
    # None: the annex NA states them (fben2 refuses a mix).
    ec2 = fben2(fck=fck, ls=ls, loadtype=loadtype,
                TypeConc=TypeConc, NA=NA, time=time, fck_age=fck_age,
                factors=factors)

    # Resolve tensile strength from the requested source.
    fct_val = 0.0
    Ec_val = 0.0
    if not isinstance(enable_tension, bool):
        raise ValueError(
            f"enable_tension = {enable_tension!r} is not a boolean.")
    if enable_tension and tension_fct is None:
        raise ValueError(
            "enable_tension is True and tension_fct is not declared: it "
            "selects the tensile strength of the branch.\n"
            "    Admissible: ['fctd', 'fctm', 'fctk']")
    if not enable_tension and tension_fct is not None:
        raise ValueError(
            f"tension_fct = {tension_fct!r} is declared with "
            f"enable_tension False, where it has no effect.")
    if enable_tension:
        _fct_map = {
            'fctd': ec2.fctd_005,
            'fctm': ec2.fctm,
            'fctk': ec2.fctk_005,
        }
        key = tension_fct.lower()
        if key not in _fct_map:
            raise ValueError(
                f"Unknown tension_fct='{tension_fct}'. "
                f"Valid: {list(_fct_map.keys())}"
            )
        fct_val = _fct_map[key]
        Ec_val = ec2.ecm

    # Note: fben2 stores eps_c2 and eps_cu2 as POSITIVE values.
    # GenSec uses NEGATIVE convention for compression.
    c = Concrete(
        fck=ec2.fck,
        gamma_c=ec2.gamma_c,
        # The Eurocode's alpha_cc, EN 1992-1-1 §3.1.6(1)P, read off
        # the EC2 property object that owns the clause and handed
        # to the container's neutrally named field.  This line is
        # the whole of the architecture: the value crosses from
        # the normative module into the aggregator exactly once,
        # and the aggregator has no opinion about it.
        long_term_reduction_factor=ec2.alpha_cc,
        n_parabola=ec2.n_exp,
        eps_c2=-ec2.eps_c2,      # convert to negative
        eps_cu2=-ec2.eps_cu2,     # convert to negative
        fct=fct_val,
        Ec=Ec_val,
    )
    # Attach the full EC2 object for downstream access
    c.ec2 = ec2
    # Phase 44 L-3 (D8): the one quantity the kernel reads from it, under
    # a code-neutral name, so that solver/ names no code: the mean
    # cracking strain f_ctm / E_cm of Table 3.1.
    c.mean_cracking_strain = (float(ec2.fctm) / float(ec2.ecm)
                              if ec2.ecm > 0 else None)
    # Phase 41 (M-10): the nationally determined factors and where each
    # came from, in a code-neutral shape the report prints without
    # knowing which document stated them: {name: (value, source)}.
    c.factor_sources = {
        "alpha_cc": (float(ec2.alpha_cc), ec2.annex_sources["alpha_cc"]),
        "alpha_ct": (float(ec2.alpha_ct), ec2.annex_sources["alpha_ct"]),
        "k_t": (float(ec2.k_t), ec2.annex_sources["k_t"]),
        "gamma_c": (float(ec2.gamma_c), ec2.annex_sources["gamma_c"]),
    }
    # Phase 45 N-2: alpha_cc / alpha_ct above include it, as they
    # include k_t; listed only where a document states one.
    if ec2.k_member != 1.0:
        c.factor_sources["member_factor"] = (
            float(ec2.k_member), ec2.annex_sources["member_factor"])
    # Phase 42 S-4 (REVIEW_02 R-4): the annex the factors were read
    # from, under a code-neutral name, so that the governing code can
    # say whether it adopts it (NormativeCode.national_annexes).
    c.national_annex = NA
    return c


def concrete_from_class(conc_class, ls, loadtype, TypeConc, NA, time, *,
                        fck_age, enable_tension, tension_fct=None,
                        factors=None):
    r"""
    Create a GenSec :class:`Concrete` from an EC2 class name.

    Parameters
    ----------
    conc_class : str
        EC2 class name, e.g. ``'C25/30'``, ``'C30/37'``, etc.
    ls, loadtype, TypeConc, NA, time
        Passed through to :func:`concrete_from_ec2`.
    enable_tension, tension_fct
        As in :func:`concrete_from_ec2`: keyword-only, the first
        required, the second required exactly when the first is True.

    Returns
    -------
    Concrete

    Raises
    ------
    ValueError
        If the class name is not recognized.
    """
    if conc_class not in ConcClassFck:
        raise ValueError(
            f"Unknown concrete class '{conc_class}'. "
            f"Valid: {list(ConcClassFck.keys())}"
        )
    return concrete_from_ec2(
        fck=ConcClassFck[conc_class], ls=ls, loadtype=loadtype,
        TypeConc=TypeConc, NA=NA, time=time, fck_age=fck_age,
        enable_tension=enable_tension, tension_fct=tension_fct,
        factors=factors,
    )


def steel_from_en10025(*, grade, t, young, gamma_s, eps_su, eps_uk):
    r"""
    Create a GenSec :class:`Steel` from EN 10025-2 properties.

    This is for **structural steel** (plates, profiles), not
    reinforcing bars. The yield strength depends on thickness.

    Parameters
    ----------
    grade : str
        Steel grade: ``'S235'``, ``'S275'``, or ``'S355'``.
    t : float
        Thickness [mm]; it selects the yield strength band.
    young : float
        Young's modulus [MPa].
    gamma_s : float
        Partial factor on the steel (EN 1993 calls it gamma_M0).
    eps_su : float
        Design ultimate strain, where the law is cut.
    eps_uk : float
        Strain at which the tensile strength :math:`f_u` is reached, the
        end of the hardening line (Phase 44 L-2, R-11);
        ``eps_uk >= eps_su``.

    Every argument is keyword-only and **required** (Phase 39): the
    grade, the thickness band, the modulus, the partial factor and the
    rupture strain were defaults (S355, 0 mm, 200000, 1.0, 0.05).

    Returns
    -------
    Steel
        GenSec material. ``works_in_compression=True`` always for
        structural steel.

    Notes
    -----
    The returned ``Steel`` object also carries an ``en10025``
    attribute with the full :class:`Steel_EN10025_2` instance.
    """
    en = Steel_EN10025_2(grade=grade, t=t, young=young)
    s = Steel(
        fyk=en.f_yk,
        gamma_s=gamma_s,
        Es=young,
        k_hardening=en.f_uk / en.f_yk if en.f_yk > 0 else 1.0,
        eps_su=eps_su,
        works_in_compression=True,
        eps_uk=eps_uk,
    )
    s.en10025 = en
    return s


def prestress_from_ec2(f_p01k, f_pk, eps_uk, Ep, ls, NA,
                       eps_ud_factor, diagram, *,
                       works_in_compression,
                       gamma_s_override=None):
    r"""
    Create a GenSec :class:`PrestressingSteel` from EC2 §3.3 inputs.

    Instantiates the EC2 property class
    :class:`~gensec.materials.prestress_properties.fbpren` to resolve
    :math:`\gamma_S` (from the limit state / National Annex) and the
    design diagram values, then builds a GenSec
    :class:`~gensec.materials.steel.PrestressingSteel`.  This is the
    prestressing-steel analogue of :func:`concrete_from_ec2`.

    Parameters
    ----------
    f_p01k : float
        Characteristic 0.1 % proof stress [MPa].
    f_pk : float
        Characteristic tensile strength [MPa].
    eps_uk : float
        Characteristic strain at maximum force.
    Ep : float, optional
        Modulus of elasticity [MPa].  Default 195000.
    ls : str, optional
        Limit state: ``'F'``, ``'A'`` or ``'S'``.  Default ``'F'``.
    NA : str, optional
        National Annex.  Default ``'EC2'``.
    eps_ud_factor : float, optional
        Factor for :math:`\varepsilon_{ud} = k\,\varepsilon_{uk}`.
        Default 0.9 (EN 1992-1-1 §3.3.6(7)).
    gamma_s_override : float or None, optional
        Explicit :math:`\gamma_S`.  Default ``None`` (use table).
    diagram : {'horizontal', 'inclined'}, optional
        Idealization of the design diagram (EN 1992-1-1 §3.3.6(7)):

        - ``'horizontal'`` — top branch at :math:`f_{p0.1d}` with no
          strain limit need (the limit is still applied at
          :math:`\varepsilon_{ud}`).
        - ``'inclined'`` — branch rising to the interpolated stress at
          :math:`\varepsilon_{ud}` towards :math:`f_{pd}`.

        Default ``'horizontal'``.
    works_in_compression : bool
        Symmetric diagram if ``True``.  Keyword-only and **required**
        (Phase 39, AUD-F-4): until then it defaulted to ``True`` and a
        strand nobody declared carried compression on the hull.

    Returns
    -------
    PrestressingSteel
        GenSec material with design values from EC2.  Carries an
        ``ec2`` attribute holding the :class:`fbpren` instance.

    Notes
    -----
    The ``diagram`` choice maps onto the generic
    :class:`PrestressingSteel` purely through the second-branch
    endpoint stress ``sigma_ud``: ``'horizontal'`` passes
    :math:`f_{p0.1d}` (zero slope), ``'inclined'`` passes the
    interpolated :math:`\sigma_{ud}`.  No constitutive branching is
    needed, which is why the material itself stays idealization-free.
    """
    ec2 = fbpren(f_p01k=f_p01k, f_pk=f_pk, eps_uk=eps_uk, Ep=Ep,
                 ls=ls, NA=NA, eps_ud_factor=eps_ud_factor,
                 gamma_s_override=gamma_s_override)

    if diagram == 'inclined':
        sigma_ud = ec2.sigma_ud_inclined
    elif diagram == 'horizontal':
        sigma_ud = ec2.f_p01d
    else:
        raise ValueError(
            f"Unknown diagram='{diagram}'. Use 'horizontal' or "
            f"'inclined'."
        )

    ps = PrestressingSteel(
        f_p01d=ec2.f_p01d,
        sigma_ud=sigma_ud,
        eps_ud=ec2.eps_ud,
        Ep=ec2.Ep,
        works_in_compression=works_in_compression,
    )
    ps.ec2 = ec2
    # Phase 44 L-3 (D8): what the loss kernel reads, under code-neutral
    # names (solver/ names no code).
    ps.f_pk = ec2.f_pk
    ps.relaxation_class = ec2.relaxation_class
    ps.rho_1000 = ec2.rho_1000
    return ps


def prestress_from_class(ps_class, ls, NA, eps_ud_factor, diagram, *,
                         works_in_compression,
                         gamma_s_override=None):
    r"""
    Create a GenSec :class:`PrestressingSteel` from a standard
    designation (EN 10138).

    Parameters
    ----------
    ps_class : str
        Designation key from
        :data:`~gensec.materials.prestress_properties.PrestressClassData`
        (e.g. ``'Y1860S7'``).
    ls, NA, eps_ud_factor, gamma_s_override, diagram, works_in_compression
        Passed through to :func:`prestress_from_ec2`.

    Returns
    -------
    PrestressingSteel

    Raises
    ------
    ValueError
        If the designation is not recognized.
    """
    if ps_class not in PrestressClassData:
        raise ValueError(
            f"Unknown prestressing-steel class '{ps_class}'. "
            f"Valid: {list(PrestressClassData.keys())}"
        )
    d = PrestressClassData[ps_class]
    return prestress_from_ec2(
        f_p01k=d.f_p01k, f_pk=d.f_pk, eps_uk=d.eps_uk, Ep=d.Ep,
        ls=ls, NA=NA, eps_ud_factor=eps_ud_factor,
        gamma_s_override=gamma_s_override, diagram=diagram,
        works_in_compression=works_in_compression,
    )


#: Which tensile strength the service law cuts its tension branch at.
#: EN 1992-1-1 §7.1(2) admits f_ctm; §3.1.6 gives f_ctk,0.05 for a
#: characteristic reading; §7.3.2 uses f_ctm,fl where flexural
#: restraint governs.  Three different answers, three different
#: cracking moments, and the model picks --- there is no default.
SERVICE_FCT_SOURCES = ("fctm", "fctk_005", "fctd_005")


def service_concrete_from_ec2(fck, fct_eff, *, ls, loadtype, TypeConc,
                              NA, time, fck_age):
    r"""
    Build a :class:`ServiceConcrete` from EN 1992-1-1 Table 3.1.

    The bridge reads the four constants of expression (3.14) at the
    requested age off :class:`fben2`, which owns the normative
    document, and hands them over.  It derives none of them and it
    invents no tensile strength: ``fct_eff`` must be named.

    Parameters
    ----------
    fck : float
        Characteristic cylinder strength at 28 days [MPa].
    fct_eff : str or float
        Either a member of :data:`SERVICE_FCT_SOURCES`, read off
        ``fben2`` **at the requested age**, or a tensile strength in
        MPa given directly.  There is no default: see
        :data:`SERVICE_FCT_SOURCES`.
    ls, loadtype, TypeConc, NA : str
        Passed through to :class:`fben2`.
    time : float
        Age [days].

    Every argument after ``fct_eff`` is keyword-only and has no default
    (Phase 39, AUD-B-5).  ``TypeConc`` drives :math:`\beta_{cc}(t)` and
    therefore :math:`f_{cm}(t)` and :math:`E_{cm}(t)` at any age other
    than 28 days; ``NA`` used not to be passed at all.

    Returns
    -------
    ServiceConcrete

    Raises
    ------
    ValueError
        On an unknown ``fct_eff`` name, or when the constants at the
        requested age are outside the domain ``fben2`` reports
        (below three days it returns ``fcm = 0`` as a marker).

    Examples
    --------
    >>> law = service_concrete_from_ec2(35.0, fct_eff='fctm', ls='QP',
    ...                                 loadtype='slow', TypeConc='N',
    ...                                 NA='French', time=7.0)
    >>> round(law.tangent(0.0) / law.Ecm, 4)
    1.05
    """
    props = fben2(fck=fck, ls=ls, loadtype=loadtype, TypeConc=TypeConc,
                  NA=NA, time=time, fck_age=fck_age)
    if isinstance(fct_eff, str):
        if fct_eff not in SERVICE_FCT_SOURCES:
            raise ValueError(
                f"unknown effective tensile strength {fct_eff!r}; "
                f"name one of {SERVICE_FCT_SOURCES} or give a value "
                f"in MPa.  The choice moves the cracking moment and "
                f"is the model's to make."
            )
        value = float(getattr(props, fct_eff))
    else:
        value = float(fct_eff)
    return ServiceConcrete(
        fcm=float(props.fcm), Ecm=float(props.ecm),
        eps_c1=float(props.eps_c1), eps_cu1=float(props.eps_cu1),
        fct_eff=value, reference_age=float(time),
        name=f"service C{fck:g} @ {time:g} d")
