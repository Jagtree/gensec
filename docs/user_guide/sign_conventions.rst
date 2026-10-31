.. _sign_conventions:

=================
Sign conventions
=================

GenSec uses a consistent right-hand coordinate system throughout.
Understanding the sign conventions is essential for interpreting
results correctly.


Coordinate system
-----------------

The origin is at the **bottom-left corner** of the section bounding box.

- :math:`x`-axis: horizontal, pointing right (section width direction).
- :math:`y`-axis: vertical, pointing up (section height direction).

For sections created with parametric primitives
(:mod:`~gensec.geometry.primitives`) or via YAML, this convention is
enforced automatically.


Strain sign convention
-----------------------

.. math::

   \varepsilon > 0 \quad &\Longrightarrow \quad \text{tension} \\
   \varepsilon < 0 \quad &\Longrightarrow \quad \text{compression}


Force and moment signs
-----------------------

+----------------------------+----------------------------+----------------------------+
| Quantity                   | Positive                   | Negative                   |
+============================+============================+============================+
| :math:`N` (axial force)    | Tension                    | Compression                |
+----------------------------+----------------------------+----------------------------+
| :math:`M_x` (moment        | Bottom edge in compression | Top edge in compression    |
| about :math:`x`)           |                            |                            |
+----------------------------+----------------------------+----------------------------+
| :math:`M_y` (moment        | Right edge in compression  | Left edge in compression   |
| about :math:`y`)           |                            |                            |
+----------------------------+----------------------------+----------------------------+

The moment convention follows directly from the fiber integration
(see :doc:`/theory/fiber_method`), as
:meth:`~gensec.solver.integrator.FiberSolver.integrate` computes it:

.. math::

   M_x &= \sum_i \sigma_i \, A_i \, (y_i - y_{\text{ref}}) \\
   M_y &= -\sum_i \sigma_i \, A_i \, (x_i - x_{\text{ref}})

.. note::

   Until Phase 39 this page stated "M_y positive: left edge in
   compression" and wrote both the moment and the strain plane without
   the minus sign on the :math:`y` terms.  The code has always done
   what is written here (AUD-A-2, measured on a 400 x 400 section with
   one bar at the right edge: the N-My sweep near N = 0 spans
   :math:`M_y \in [-236.81,\,+5.29]` kNm, and
   ``strain_field(0, 0, +1e-5)`` compresses the max-x fibre).  A user
   who followed the old text obtained the capacity of the opposite face
   of an asymmetric section.


Strain plane
------------

The strain at any fiber location :math:`(x_i, y_i)` is given by
(:meth:`~gensec.solver.integrator.FiberSolver.strain_field`):

.. math::

   \varepsilon(x, y) = \varepsilon_0
       + \chi_x \, (y - y_{\text{ref}})
       - \chi_y \, (x - x_{\text{ref}})

where:

- :math:`\varepsilon_0` is the strain at the reference point
  (centroid by default),
- :math:`\chi_x` is the curvature about the :math:`x`-axis
  [1/mm]; :math:`\chi_x > 0` stretches the top edge and compresses the
  bottom one, so it goes with :math:`M_x > 0`,
- :math:`\chi_y` is the curvature about the :math:`y`-axis
  [1/mm]; :math:`\chi_y > 0` compresses the right edge, so it goes
  with :math:`M_y > 0`.  The minus sign makes the pair
  :math:`(\chi_y, M_y)` work like :math:`(\chi_x, M_x)`: positive
  curvature, positive moment.

Uniaxial bending corresponds to :math:`\chi_y = 0`.


Embedded vs. external rebars
-----------------------------

For rebars that lie **inside** the bulk material (the default,
``embedded: true``), GenSec subtracts the displaced bulk material to
avoid double-counting the area occupied by the bar:

.. math::

   F_{\text{net},i} =
       \bigl[\sigma_{\text{rebar}}(\varepsilon_i)
       - \sigma_{\text{bulk}}(\varepsilon_i)\bigr] \, A_{s,i}

For **external** elements — CFRP strips bonded to the surface, steel
plates, external tendons — set ``embedded: false``.  The full rebar
stress is used without subtracting the bulk:

.. math::

   F_{\text{net},i} = \sigma_{\text{rebar}}(\varepsilon_i) \, A_{s,i}

This distinction is critical for accurate results when mixing materials.


Units
-----

GenSec works with a consistent set of units internally:

+-------------------+-------+
| Quantity          | Unit  |
+===================+=======+
| Length            | mm    |
+-------------------+-------+
| Stress            | MPa   |
+-------------------+-------+
| Force             | N     |
+-------------------+-------+
| Moment            | N·mm  |
+-------------------+-------+
| Curvature         | 1/mm  |
+-------------------+-------+
| Strain            | —     |
+-------------------+-------+

YAML input uses **kN** and **kN·m** for demands (``N_kN``, ``Mx_kNm``,
``My_kNm``) for convenience.  The conversion happens automatically in
the YAML loader.
