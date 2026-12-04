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
   ds = ipss.run_ipss({"-SOS_Main.Wa": 0.55, "-ANG.Thetas": 80., ...},
                      angles_at="toa")

Scope: upward radiance at the TOA; the downward field stays
plane-parallel. The factor is computed for the atmosphere above a black
surface; with a reflecting surface it is applied to the whole signal, a case
Zhai and Hu did not test.

Validation
----------

Single scattering: :math:`I_{1,ss}` against the Monte Carlo (MYSTIC)
values of Korkin et al. (2020), homogeneous Rayleigh atmosphere 0-100 km,
optical thickness 0.25 and 1, 243 geometries including limb views: largest
difference 0.064 %, mean 0.009 % (``python/tests/test_spherical_shell.py``).

Total radiance: SOS-ABS scalar plane-parallel radiance (built with
``CTE_MDF 0``, no depolarisation, as in the benchmark) corrected by IPSS,
against the Monte Carlo totals; largest error (%) for viewing zenith
angles up to 70° at the TOA (``python/tests/korkin2020_ipss_benchmark.py``):

.. list-table::
   :header-rows: 1

   * - :math:`\tau`
     - SZA (TOA)
     - plane-parallel
     - PSS (single scattering)
     - IPSS
   * - 0.25
     - 0
     - 4.1
     - 4.1
     - 0.09
   * - 0.25
     - 70.47
     - 6.3
     - 5.4
     - 0.23
   * - 0.25
     - 84.26
     - 23.8
     - 11.0
     - 1.03
   * - 1
     - 0
     - 1.1
     - 1.1
     - 0.08
   * - 1
     - 70.47
     - 4.7
     - 3.8
     - 0.94
   * - 1
     - 84.26
     - 16.6
     - 9.5
     - 4.4

For :math:`\tau = 0.25` the IPSS errors are those of Zhai and Hu (Fig. 2c:
< 0.1, 0.3 and 1 %). For :math:`\tau = 1` at 84.26° the error (-2.8 % at
nadir, -4.4 % at most) is larger than their ±2 % (Fig. 3c). One
explanation to test: their plane-parallel ratio may come from a run in
pseudo-spherical mode. The "PSS (single scattering)" column applies the
single-scattering PSS factor to the plane-parallel run; the full PSS needs
the solar attenuation of the Fortran code (``CH`` in ``SOS_OS``), which is
not implemented yet.

References
----------

- Zhai P.-W., Hu Y. (2022). An improved pseudo spherical shell algorithm
  for vector radiative transfer. JQSRT 282, 108132,
  doi:10.1016/j.jqsrt.2022.108132.
- Korkin S. et al. (2020). Revised and extended benchmark results for
  Rayleigh scattering of sunlight in spherical atmospheres. JQSRT 254,
  107181, doi:10.1016/j.jqsrt.2020.107181; data doi:10.17632/y92b2h27jv.1
  (CC BY 4.0).
- Korkin S. et al. (2022). Numerical results for polarized light
  scattering in a spherical atmosphere. JQSRT 287, 108194 (polarized,
  inhomogeneous case, not yet used here).
