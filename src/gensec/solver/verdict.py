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
# along with GenSec. If not, see <https://www.gnu.org/licenses/>.
# ---------------------------------------------------------------------------

r"""
The one verdict of GenSec (Phase 42, S-1; decision D1-i of REVIEW_02).

Before Phase 42 every consumer decided "verified" with its own rule: a
demand from :math:`\max\eta \le 1` without asking whether it was inside
the domain, a staged combination after discarding non-finite
:math:`\eta`, an envelope on values already rounded to four decimals (and
with :math:`\eta_{\max} = 0` when it had no member), the governing point
of an anchored combination skipping the points with no result, the
summary statistics by counting :math:`\eta > 1`.  An exterior demand
whose :math:`\eta_{\text{norm}}` collapsed to 1.0000 (REVIEW_02 R-2) was
then verified (R-1, R-17, R-40, R-47).

A verdict is now issued in one place and only from these facts:

- the demand was **solved** -- every enabled metric returned a number;
  a metric that was asked for and could not be computed (``None``, NaN,
  infinite) is a failure, never a skip (D0-4: "non calcolabile = non
  verificato");
- the demand is **inside** the resistance domain;
- no enabled :math:`\eta` exceeds 1;
- where the domain may be non-convex, an admissible state **attains**
  the demand (D0-3 (b)): a failure reason, if any, is passed in.

:math:`\eta` remains information for the report; it no longer decides
alone.  Aggregates (staged combinations, envelopes, anchored
combinations, statistics) are verified iff they have at least one part
and every part is verified.
"""

import math

__all__ = ["issue_verdict", "all_verified", "capacity_format_defects",
           "refuse_unapplied_capacity_format"]


def _finite(value):
    try:
        return value is not None and math.isfinite(float(value))
    except (TypeError, ValueError):
        return False


def issue_verdict(*, inside, etas, attained_failure=None):
    r"""
    Verdict of one demand point on one resistance domain.

    Parameters
    ----------
    inside : bool
        Membership of the demand in the domain (the hull test).
    etas : iterable
        Every **enabled** utilisation metric of the point, unrounded.  A
        metric that could not be computed enters as ``None`` (or a
        non-finite number) and makes the point not verified.
    attained_failure : str or None
        Reason from the attained-moment check, ``None`` when it passed
        or does not apply.

    Returns
    -------
    bool
    """
    if inside is not True:
        return False
    if attained_failure is not None:
        return False
    for eta in etas:
        if not _finite(eta) or float(eta) > 1.0:
            return False
    return True


def all_verified(parts):
    r"""
    Verdict of an aggregate: at least one part, and every part verified.

    Parameters
    ----------
    parts : iterable of dict
        Results that carry their own ``verified``.  A part without the
        key, or with any value other than ``True``, is not verified.

    Returns
    -------
    bool
    """
    parts = list(parts)
    return bool(parts) and all(p.get("verified") is True for p in parts)


def capacity_format_defects(materials):
    r"""
    Why no verdict can be issued under the codes of *materials*, if any.

    A code states where it turns characteristic into design values
    (:meth:`~gensec.materials.codes.NormativeCode.design_reduction`): at
    the material, before integration, or at the capacity, after it.  This
    build integrates the declared laws and verifies the resulting domain
    as it is: it applies no capacity-side factor or cut to the cloud
    (:meth:`~gensec.materials.codes.NormativeCode.capacity_envelope` has no
    caller).  Under a code that reduces at the capacity the domain is
    therefore the **nominal** one, and a verdict on it would publish a
    nominal resistance as a design one (REVIEW_02 R-3, Phase 42 S-3).

    The question is put to each material's code through the slot, never
    by name: any code, present or future, that declares a reduction at the
    capacity is stopped here until the capacity format is wired (roadmap
    02, Phase 44 L-3).

    Parameters
    ----------
    materials : iterable of Material
        The loaded materials; each carries its governing ``code``.

    Returns
    -------
    list of str
        One line per code that reduces at the capacity; empty otherwise.
    """
    from ..materials.base import NormativeChoiceNotDeclared

    seen, defects = set(), []
    for material in materials:
        code = getattr(material, "code", None)
        if code is None or id(code) in seen:
            continue
        try:
            reduction = code.design_reduction(material)
        except NormativeChoiceNotDeclared:
            continue
        if reduction.where == "capacity":
            seen.add(id(code))
            defects.append(
                f"{code.title} reduces the capacity, not the materials "
                f"({reduction.source}); the factor and cut are applied "
                f"to the domain by solver.capacity_format (Phase 44 "
                f"L-3), but the verdict paths that read the nominal "
                f"generator (Mx-My contour, attained check, staged and "
                f"timeline domains) are not routed through it in this "
                f"build, so no verdict is issued under {code.title}")
    return defects


def refuse_unapplied_capacity_format(materials):
    r"""
    Raise :class:`NotImplementedError` when :func:`capacity_format_defects`
    finds any (Phase 42 S-3).  A scope boundary, not a rejected input:
    the CLI reports it as outside GenSec's modelled scope.
    """
    defects = capacity_format_defects(materials)
    if defects:
        raise NotImplementedError(
            "no verdict can be issued:\n"
            + "\n".join(f"  - {d}" for d in defects))
