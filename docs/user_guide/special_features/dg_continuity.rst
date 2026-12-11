.. meta::
   :description: Discontinuous Galerkin continuity equation coupled with the CG momentum equations in ADCIRC
   :keywords: adcirc, discontinuous galerkin, DG, continuity, mass conservation, wetting and drying, rainfall

.. _dg_continuity:

DG Continuity (DG-CG)
=====================

In the standard formulation, ADCIRC solves the Generalized Wave Continuity
Equation (GWCE) for the water surface elevation. As an alternative for 2DDI
runs, ADCIRC can solve the primitive continuity equation with a discontinuous
Galerkin (DG) method, while the momentum equations are still solved with the
usual continuous Galerkin (CG) method. The coupling follows Dawson and Proft
(2002) [1]_. The DG solver is ported from DG-SWEM (Kubatko et al. 2006 [2]_)
and uses the wetting and drying scheme of Bunya et al. (2009) [3]_.

The DG formulation conserves mass locally: the change of water volume in every
element equals the net flux through its edges, to round-off. This makes it
suited to problems in which local mass balance matters, such as wetting and
drying over steep or complex terrain.

Method
------

-  **Continuity**: linear DG on triangles with an orthogonal (Dubiner) basis,
   so the elemental mass matrix is diagonal. The numerical flux is local
   Lax-Friedrichs. The elevation is discontinuous between elements.
-  **Momentum**: the usual lumped CG momentum equations
   (non-conservative form). Because the elevation is discontinuous, the
   pressure gradient is the sum of the elementwise gradients plus a jump term
   on interior edges. At elevation-specified boundary nodes the exact boundary
   elevation is used, and momentum advection is upwinded.
-  **Time stepping**: forward Euler. In each step the elevation is advanced
   first, then the velocity with the new elevation.
-  **Wetting and drying**: Bunya et al. (2009), applied at the start of each
   step: a positive-depth operator, the wet/dry status update, and a slope
   limiter. ADCIRC's own wetting and drying is not used. Elements are wet or
   dry; a node is wet if it belongs to a wet element.

Enabling DG Continuity
----------------------

DG continuity is selected with the model type :ref:`IM <IM>`:

-  ``IM = 4``: barotropic 2DDI run with DG continuity and CG momentum.
-  ``IM = 5``: as ``IM = 4``, with constant rain over the whole domain (see
   :ref:`dg_rainfall`).
-  ``IM = 6``: as ``IM = 4``, with R-CLIPER parametric rain from the storm
   track of :ref:`NWS = 20 <NWS>` (see :ref:`dg_rainfall`).
-  Fine-grained IM with a last digit of 4, 5 or 6, e.g. ``IM = 111114``. The
   fourth digit must be 1 (non-conservative momentum equations); the GWCE
   digits are ignored.

The linear or nonlinear finite-amplitude terms in the DG continuity flux follow
:ref:`NOLIFA <NOLIFA>` (0 = linear). :ref:`NOLICA <NOLICA>` = 0 turns off
momentum advection.

Time Step
~~~~~~~~~

The DG step is explicit. It needs a Courant number of about 1/3 or less on the
smallest element:

.. math::

   \Delta t \lesssim \frac{1}{3} \min_K \frac{h_K}{|u| + \sqrt{g H}}

where :math:`h_K` is the element size. Time steps chosen for GWCE runs are
usually much larger than this.

Parallel Runs
~~~~~~~~~~~~~

DG data are exchanged by element rather than by node. adcprep assigns each
element to exactly one computing subdomain and writes a ``DG.18`` message
passing file into each ``PE`` directory, alongside ``fort.18``. Use an adcprep
built from the same version as padcirc. Parallel results agree with serial
results to round-off.

.. _dg_rainfall:

Rainfall
--------

With ``IM = 5`` or ``6``, rain enters the DG continuity equation as a source
term. Rain also falls on dry elements, so it can wet them.

-  ``IM = 5``: a constant rate over the whole domain, set by ``rainRate`` in
   the :ref:`&dgRainControl <dgRainControl_namelist>` namelist.
-  ``IM = 6``: the R-CLIPER rainfall rate model (Tuleya et al. 2007 [4]_),
   which depends on the distance from the storm center and the storm's
   maximum wind speed. It needs the storm track of the :ref:`Generalized
   Asymmetric Holland Model <gahm>` (NWS = 20).

Rain adds mass but no horizontal momentum, which gives a term :math:`-R\,u/H`
in the non-conservative momentum equations, where :math:`R` is the rain rate.
It is treated implicitly, like linear bottom friction, and can be turned off
with ``rainMomentum=.false.``.

For rain on dry land, use a small minimum wet depth, :ref:`H0 <H0>`
:math:`\approx 10^{-4}` m. With H0 = 1 mm, dried elements keep an immobile
water film of depth H0, and the recession after rain dries far too early.

.. _dgRainControl_namelist:

The &dgRainControl Namelist
~~~~~~~~~~~~~~~~~~~~~~~~~~~

Optional, at the end of the :ref:`fort.15 file <fort15>`; adcprep copies it
into each subdomain fort.15:

.. code-block:: text

   &dgRainControl rainRate=25.4, rainMomentum=.true., rainStop=3600.0 /

.. list-table::
   :header-rows: 1
   :widths: 20 15 65

   * - Variable
     - Default
     - Description
   * - ``rainRate``
     - 25.4
     - Constant rain rate (mm/hr) for ``IM = 5``.
   * - ``rainMomentum``
     - ``.true.``
     - Include the :math:`-R\,u/H` momentum term.
   * - ``rainStop``
     - never
     - Model time (s since cold start) at which the rain stops, for either
       rain type. The time step that contains ``rainStop`` gets the fraction
       of its rain that falls before ``rainStop``, so the rain volume is
       exact.

Requirements and Limitations
----------------------------

-  2DDI only, with the non-conservative momentum equations.
-  :ref:`NRAMP <NRAMP>` must be 0 or 1. Flux settling (NRAMP > 1) is not
   implemented for DG and stops the run.
-  ``NOLICA = 2`` and subgrid are not supported and stop the run.
-  Natural land boundaries (:ref:`IBTYPE <IBTYPE>` 20 and 21) impose zero
   normal velocity, as IBTYPE 0 and 1, because there is no GWCE to impose zero
   normal flow.
-  Velocity output is not masked at dry nodes.
-  Elevation-specified boundaries (periodic and non-periodic), flux-specified
   boundaries and meteorological forcing (tested with NWS = 8 and 12) are
   supported. Boundary type 52 is not supported. Tidal potential, internal
   barriers and weirs, and hot start have not been tested with DG.

.. _dgControl_namelist:

The &dgControl Namelist
-----------------------

Optional run-time settings for DG are given with the ``&dgControl`` namelist
at the end of the :ref:`fort.15 file <fort15>`. adcprep copies it into each
subdomain fort.15. All entries are optional:

.. code-block:: text

   &dgControl massCheck=.true., traceNode=1234, traceStart=3600.0, limNoFlatTol=0.1 /

.. list-table::
   :header-rows: 1
   :widths: 20 15 65

   * - Variable
     - Default
     - Description
   * - ``massCheck``
     - ``.false.``
     - Write the local and global mass balance of every step to
       ``dg_mass_balance.txt`` (rank 0 writes it in parallel runs).
   * - ``traceNode``
     - 0 (off)
     - Full-domain node number whose momentum terms and DG wet/dry state are
       printed to the screen every step. In parallel, only the subdomain that
       computes the node prints. Intended for diagnosing a local instability.
   * - ``traceStart``
     - start of run
     - Model time (s) at which ``traceNode`` output starts.
   * - ``limNoFlatTol``
     - 0.1
     - Slope limiter floor for wet/dry front elements (elements with a vertex
       shared with a dry element). A front element that the limiter would
       flatten to less than ``limNoFlatTol`` times its unlimited slope keeps
       its unlimited slope, which keeps a pressure gradient at draining nodes.
       A value of 0 or less turns this off.

Mass Balance Output
~~~~~~~~~~~~~~~~~~~

With ``massCheck=.true.``, each line of ``dg_mass_balance.txt`` contains:

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Column
     - Description
   * - ``it``, ``time``
     - Time step and model time (s)
   * - ``volume``
     - Total water volume (m³)
   * - ``dV``
     - Change of volume since the start of the run
   * - ``cum_inflow``
     - Cumulative net inflow through the open boundaries
   * - ``global_err``, ``rel_global_err``
     - ``dV - cum_inflow - cum_rain``, and the same divided by the initial
       volume
   * - ``max|r_K|/A_K``, ``sum|r_K|``
     - Largest local mass residual per unit area (m) and the sum of the local
       residuals (m³). The local residual of element K is its volume change
       plus its net edge outflow, minus its rain, over the step.
   * - ``n_wet``
     - Number of wet elements
   * - ``cum_rain``
     - Cumulative rain volume (m³)

All residuals should stay at round-off.

References
----------

.. [1] Dawson, C., Proft, J. (2002). Discontinuous and coupled
   continuous/discontinuous Galerkin methods for the shallow water equations.
   *Computer Methods in Applied Mechanics and Engineering*, 191(41-42),
   4721-4746.

.. [2] Kubatko, E.J., Westerink, J.J., Dawson, C. (2006). hp Discontinuous
   Galerkin methods for advection dominated problems in shallow water flow.
   *Computer Methods in Applied Mechanics and Engineering*, 196(1-3), 437-451.

.. [3] Bunya, S., Kubatko, E.J., Westerink, J.J., Dawson, C. (2009). A wetting
   and drying treatment for the Runge-Kutta discontinuous Galerkin solution to
   the shallow water equations. *Computer Methods in Applied Mechanics and
   Engineering*, 198(17-20), 1548-1562.

.. [4] Tuleya, R.E., DeMaria, M., Kuligowski, R.J. (2007). Evaluation of GFDL
   and simple statistical model rainfall forecasts for U.S. landfalling
   tropical storms. *Weather and Forecasting*, 22(1), 56-70.
