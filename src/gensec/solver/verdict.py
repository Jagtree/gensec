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

__all__ = ["issue_verdict", "all_verified"]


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
