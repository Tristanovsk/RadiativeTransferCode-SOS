Spherical-shell correction (IPSS)
=================================

SOS-ABS solves the transfer equation in a plane-parallel atmosphere. At
large solar or viewing zenith angles (polar regions, edges of wide swaths)
the curvature of the Earth changes the slant paths, and the plane-parallel
radiance at the top of the atmosphere (TOA) is wrong by several percent,
up to 20 % at 84° (table below).

The improved pseudo-spherical shell (IPSS) correction of Zhai and Hu
(2022) keeps the plane-parallel code and rescales its result. It works in
three steps:

1. the single scattering radiance at the TOA, :math:`I_{1,ss}`, is computed
   exactly in a spherical-shell atmosphere;
2. the ratio of the total to the single scattering radiance,
   :math:`I_{pp} / I_{1,pp}`, is taken from the plane-parallel geometry;
3. this ratio is assumed to be the same in both geometries:

.. math::

   I_{ipss} = \frac{I_{pp}}{I_{1,pp}}\, I_{1,ss}, \qquad
   \frac{Q_{ipss}}{I_{ipss}} = \frac{Q_{pp}}{I_{pp}}, \qquad
   \frac{U_{ipss}}{I_{ipss}} = \frac{U_{pp}}{I_{pp}}.

Implementation
--------------

``python/sosabs/spherical_shell.py`` (numpy only, shared with OSOAA)
computes :math:`I_{1,ss}` and :math:`I_{1,pp}` with the same layered profile
and the same integrator, so the factor :math:`I_{1,ss}/I_{1,pp}` does not
depend on the normalisation or the layering of the host code:

- homogeneous spherical layers (extinction constant in each layer); the
  slant paths are exact ray / shell intersections (Eqs. 4-6 of Zhai and
  Hu);
- along a line of sight seen from the TOA, the solar direction and the
  viewing direction are fixed vectors, so the scattering angle does not
  change along the path: :math:`I_{1,ss}` is :math:`P_{11}(\Theta)` times
  an integral of :math:`\beta_{sca}\, e^{-\tau_{sun} - \tau_{view}}`, per
  species (Rayleigh with depolarisation, aerosols);
- ``Profile.refine`` splits the thick layers of the code (120 to 57 km for
  the first SOS-ABS layer) with an exponential profile in each layer;
- the slant paths of the solar beam are tabulated once per profile and
  Earth radius: for a ray of impact parameter :math:`b`, the optical path
  from each level radius to the TOA, versus
  :math:`u = \sqrt{R_j^2 - b^2}`. A point inside a homogeneous layer adds
  its exact path to the level above, and a ray going down adds twice the
  path from its tangent point (or is in the shadow of the ground). A lookup
  costs the same whatever the number of layers: a 30 × 73 (VZA ×
  azimuth) grid of factors takes about 1.3 s for a 158-layer profile,
  instead of 57 s with ray / shell intersections (``exact=True``), with
  differences below :math:`10^{-6}`;
- ``geometry="pss"`` gives the single scattering of the classical
  pseudo-spherical approximation (solar beam attenuated in the spherical
  shell along the vertical of the sensor), for diagnostics.

``sosabs.ipss.run_ipss(params)`` runs SOS-ABS once, reads the profile
(``-AP.Log``) and the aerosol phase function (``-AER.ResFile``), and
returns the :func:`sosabs.run` dataset with ``I_up``, ``Q_up``, ``U_up``
corrected, the plane-parallel values as ``*_up_pp``, the factor
``ipss_factor`` and the flag ``ipss_limb`` (lines of sight from the TOA that
miss the ground: above 79° for a TOA at 120 km).

.. code-block:: python

   from sosabs import ipss
   ds = ipss.run_ipss({"-SOS_Main.Wa": 0.55, "-ANG.Thetas": 80., ...})

The angles of the run are taken at the ground point by default
(``angles_at="boa"``), as in satellite products and LUTs. With
``angles_at="toa"`` they are taken at the TOA (120 km), as in the Korkin et
al. benchmarks: a 70° view at the TOA then reaches the ground at 73°, and the
factor includes this change of angle. Size of the correction on the PSS run
(Rayleigh with gases, black surface, VZA up to 70°):

.. list-table::
   :header-rows: 1

   * - Case
     - ``angles_at="boa"`` (default)
     - ``angles_at="toa"``
   * - 365 nm, SZA 60°
     - −0.9 to 0 %
     - −0.3 to +10 %
   * - 365 nm, SZA 80°
     - −2.5 to +0.3 %
     - −10 to +25 %
   * - 365 nm, SZA 85°
     - −5.4 to +1.8 %
     - −29 to +46 %
   * - 600 nm (ozone), SZA 85°
     - −2.3 to +0.7 %
     - −23 to +36 %

Gaseous absorption with ``-SOS.AbsModeCKD 1``: the run sums the radiances
of the CKD terms with their weights :math:`w_k`. The profile log holds the
profile of each term and, since this version, its weight (line
``CKD term weight AIK``); ``run_ipss`` applies the IPSS assumption to the
weighted sum:

.. math::

   I_{ipss} = I_{run}\,
   \frac{\sum_k w_k I_{1,ss,k}}{\sum_k w_k I_{1,base,k}} .

Check against the exact per-term correction
:math:`\sum_k w_k I_k\, I_{1,ss,k}/I_{1,base,k}` (each term run alone with a
scratch build), PSS base, SZA 80°, aerosols 0.1, black surface, largest
difference for VZA up to 70°:

.. list-table::
   :header-rows: 1

   * - Band
     - CKD terms
     - Correction
     - Last term only (before)
     - Weighted factor
   * - H\ :sub:`2`\ O 940 nm (2 g cm\ :sup:`-2`)
     - 5
     - 20.3 %
     - 5.3 %
     - 0.07 %
   * - O\ :sub:`2`-A 762 nm
     - 5
     - 20.8 %
     - 6.9 %
     - 0.06 %
   * - H\ :sub:`2`\ O 1380 nm (2 g cm\ :sup:`-2`)
     - 3
     - 18.4 %
     - 3.5 %
     - 0.12 %

With ``-SOS.AbsModeCKD 2`` or no absorption the run has one profile and
the factor is unchanged.

Scope: upward radiance at the TOA; the downward field stays
plane-parallel (with ``base="pss"``, pseudo-spherical). The factor is computed for the atmosphere above a black
surface; with a reflecting surface it is applied to the whole signal, a case
Zhai and Hu did not test.

Pseudo-spherical shell in SOS-ABS
---------------------------------

``-SOS.Spherical 1`` (``ispher``, :doc:`parameters`) attenuates the direct
solar beam along its slant path in the spherical shell (Earth radius
``-SOS.EarthRadius``, default 6371 km), to each level of the vertical of
the observed point (classical PSS, Caudill et al. 1997). Multiple
scattering and the viewing paths stay plane-parallel. The slant optical
paths (function ``SOS_PSS_SLANT`` in ``SOS_OS.F``) use the same profile model
as ``Profile.refine``: optical depth log-linear in altitude in each layer,
scale height of the layer below in the top layer. Changed terms:

- the single scattering source (``CH`` in ``SOS_OS``);
- the direct illumination of the surface (Lambertian, BRDF/BPDF boundary
  condition), and the sun glint, Fresnel and BRDF/BPDF terms added at the
  azimuth recombination (solar leg of ``AT_DIR`` in ``SOS_PROC``);
- the flat-sea Fresnel source: incident ray, then the reflected ray from
  the surface back to each level, with the impact parameter of the
  incident ray at the surface;
- the direct transmission and fluxes at the surface (air mass of the slant
  path applied to the true and truncated optical thicknesses).

The diffuse transmissions of ``-SOS.Trans`` for the viewing directions
(reciprocity) stay plane-parallel. With ``-SOS.Spherical 0`` the results
are byte-identical to the previous version. Checks: Earth radius
:math:`10^9` km gives the plane-parallel results to the precision of the
output files (Lambertian, rough and flat sea, aerosols, CKD absorption); the
direct transmission and the first order agree with ``spherical_shell`` to
:math:`2 \times 10^{-4}`.

``run_ipss`` uses this run as the base of IPSS by default
(``base="pss"``): the factor is then :math:`I_{1,ss}/I_{1,pss}`, the
single scattering of the PSS run being computed by the same integrator.

Validation
----------

Single scattering: :math:`I_{1,ss}` against the Monte Carlo (MYSTIC)
values of Korkin et al. (2020), homogeneous Rayleigh atmosphere 0-100 km,
optical thickness 0.25 and 1, 243 geometries including limb views: largest
difference 0.064 %, mean 0.009 % (``python/tests/test_spherical_shell.py``).

Total radiance: SOS-ABS scalar radiance (built with ``CTE_MDF 0``, no
depolarisation, as in the benchmark) against the Monte Carlo totals;
largest error (%) for viewing zenith angles up to 70° at the TOA
(``python/tests/korkin2020_ipss_benchmark.py --pss``). Columns: plane-parallel
run; plane-parallel run times the single scattering PSS factor; IPSS on the
plane-parallel run (Zhai and Hu as written); full PSS run
(``-SOS.Spherical 1``); IPSS on the PSS run (default of ``run_ipss``).

.. list-table::
   :header-rows: 1

   * - :math:`\tau`
     - SZA (TOA)
     - pp
     - pp × PSS ss
     - IPSS (pp)
     - PSS
     - **IPSS (PSS)**
   * - 0.25
     - 0
     - 4.1
     - 4.1
     - 0.09
     - 4.1
     - **0.09**
   * - 0.25
     - 70.47
     - 6.3
     - 5.4
     - 0.23
     - 5.4
     - **0.25**
   * - 0.25
     - 84.26
     - 23.8
     - 11.0
     - 1.03
     - 10.3
     - **0.53**
   * - 1
     - 0
     - 1.1
     - 1.1
     - 0.08
     - 1.1
     - **0.08**
   * - 1
     - 70.47
     - 4.7
     - 3.8
     - 0.94
     - 3.3
     - **0.45**
   * - 1
     - 84.26
     - 16.6
     - 9.5
     - 4.4
     - 7.4
     - **2.05**

On the plane-parallel base, the IPSS errors at :math:`\tau = 0.25` are
those of Zhai and Hu (Fig. 2c: < 0.1, 0.3 and 1 %), but at :math:`\tau = 1`
and 84.26° the error (4.4 %) is twice their ±2 % (Fig. 3c). With the ratio
of total to single scattering taken from a PSS run, the error at 84.26°
drops to 0.53 and 2.05 %, the values of Zhai and Hu: their "plane-parallel"
ratio is probably computed with the PSS attenuation of RTSOS, which they
implemented. Near the ground, at large solar zenith angles, the multiple
scattering source is less attenuated in a spherical shell, and the PSS run
captures this.

For the PSS columns, the benchmark build also replaces the altitudes of
the SOS-ABS levels by those of the homogeneous 0-100 km atmosphere of the
benchmark (see the script header).

References
----------

- Zhai P.-W., Hu Y. (2022). An improved pseudo spherical shell algorithm
  for vector radiative transfer. JQSRT 282, 108132,
  doi:10.1016/j.jqsrt.2022.108132.
- Caudill T. R. et al. (1997). Evaluation of the pseudo-spherical
  approximation for backscattered ultraviolet radiances and ozone
  retrieval. JGR 102(D3), 3881-3890, doi:10.1029/96JD03266.
- Korkin S. et al. (2020). Revised and extended benchmark results for
  Rayleigh scattering of sunlight in spherical atmospheres. JQSRT 254,
  107181, doi:10.1016/j.jqsrt.2020.107181; data doi:10.17632/y92b2h27jv.1
  (CC BY 4.0).
- Korkin S. et al. (2022). Numerical results for polarized light
  scattering in a spherical atmosphere. JQSRT 287, 108194 (polarized,
  inhomogeneous case, not yet used here).
