C ===================================================================
C  SOS_SPHER.h : pseudo-spherical shell (PSS) attenuation of the direct
C                solar beam (keywords -SOS.Spherical, -SOS.EarthRadius)
C  To be included in the declarations of a routine, after SOS.h.
C ===================================================================
C  SPH_ISPHER : 0 (default) plane-parallel attenuation of the direct
C                 solar beam, exp(-tau/mus);
C               1 pseudo-spherical shell (PSS, Caudill et al. 1997;
C                 Zhai and Hu 2022, JQSRT 282, 108132): the direct solar
C                 beam reaching each level of the vertical of the
C                 observed point is attenuated along its slant path in
C                 the spherical shell (SOS_PSS_SLANT in SOS_OS.F).
C                 Multiple scattering and viewing paths stay
C                 plane-parallel.
C  SPH_RE     : Earth radius (km), default 6371 km.
C  SPH_M0     : effective solar air mass at the surface, slant / vertical
C               optical depth TOA -> surface (1/mus in plane-parallel
C               mode). Set by SOS_OS, used by SOS_PROC for the direct
C               transmissions of the solar beam.
C  SPH_FRES(K): attenuation (divided by 4) of the solar beam reflected
C               by a flat sea, TOA -> surface -> level K (PSS mode only;
C               set by SOS_OS, used by SOS_FSOURCE_DIFF_FRESNEL1).
C ===================================================================
      INTEGER*4 SPH_ISPHER
      DOUBLE PRECISION SPH_RE, SPH_M0
      DOUBLE PRECISION SPH_FRES(0:CTE_OS_NT)
      COMMON /SOS_SPHER/ SPH_RE, SPH_M0, SPH_FRES, SPH_ISPHER
