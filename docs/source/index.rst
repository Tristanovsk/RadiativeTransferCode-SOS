SOS-ABS documentation
=====================

**SOS-ABS** (Successive Orders of Scattering method coupled with the gaseous
ABSorptions) is a 1D plane-parallel vector radiative transfer code for the
Earth surface-atmosphere system, from 0.364 to 4 µm. It can be run from the
command line or from Python.

.. include:: _readme.md
   :parser: myst_parser.sphinx_

Quick start
-----------

Build the code (:doc:`installation`), then run it from the command line
(:doc:`running`, :doc:`parameters`) or from Python with the package
``sosabs``, which returns the radiance field as an ``xarray.Dataset``
(:doc:`lut`):

.. code-block:: python

   import sosabs

   ds = sosabs.run({
       "-SOS_Main.Wa": 0.94, "-ANG.Thetas": 40.,      # wavelength (µm), solar zenith angle
       "-ANG.Rad.NbGauss": 24,
       "-AP.AbsProfile.Type": 2, "-AP.H2O": 2.0,      # mid-latitude summer, H2O (g cm-2)
       "-SOS.AbsModeCKD": 1, "-AP.SpectralResol": 10.,  # absorption coupled with scattering
       "-AP.HR": 8., "-AP.AerProfile.Type": 1, "-AP.AerHS.HA": 2.,
       "-AER.Model": 1, "-AER.WMO.Model": 2,           # WMO maritime aerosols
       "-AER.Waref": 0.55, "-AER.AOTref": 0.1,         # AOT(550 nm)
       "-SURF.Type": 1, "-SURF.Ind": 1.33,             # rough sea surface (Cox-Munk)
       "-SURF.Glitter.Wind": 5., "-SURF.Alb": 0.,
       "-SOS.OutputAlt": 0., "-SOS.View.Dphi": 5,
   })
   ds.I_up       # upward radiance (pi L / E0) versus vza and azi

Look-up tables over any grid of parameters are built in parallel with
``sosabs.build_lut`` (:doc:`lut`). The :doc:`tutorials <tutorials/gaseous_coupling>`
show complete studies.

.. toctree::
   :maxdepth: 2
   :caption: Contents:

   installation
   running
   python_binding
   lut
   algorithm
   spherical_shell
   parameters
   input_files
   ckd
   output_files

.. toctree::
   :maxdepth: 1
   :caption: Tutorials

   tutorials/water_vapour_900_1000nm
   tutorials/gaseous_coupling
   tutorials/gaseous_coupling_full_range
   tutorials/opac_aerosol_luts
   tutorials/aerosol_height
   tutorials/rayleigh_latitude_pressure

.. toctree::
   :maxdepth: 2
   :caption: History

   history/radiative_transfer
   history/sos_loa

.. toctree::
   :maxdepth: 2
   :caption: Roadmap

   roadmap/stokes_v

.. toctree::
   :maxdepth: 1
   :caption: Reference

   constants
   references
