"""IPSS spherical-shell correction of SOS-ABS runs (Zhai and Hu 2022).

:func:`run_ipss` runs SOS-ABS once, by default with the pseudo-spherical
attenuation of the direct solar beam (``-SOS.Spherical 1``), reads the
vertical profile of the run (``-AP.Log``) and the aerosol phase function
(``-AER.ResFile``), and multiplies the upward Stokes parameters at the TOA
by the factor ``I1_ss / I1_base`` of :mod:`sosabs.spherical_shell` (exact
single scattering in the spherical shell over the single scattering of the
run, Eq. 7). The values of the run are kept as ``*_up_pp`` (``*_up_pss``
with ``base="pss"``).

Scope and approximations:

- upward field at the TOA only (the downward field is left plane-parallel);
- the factor is computed for the atmosphere above a black surface; with a
  reflecting surface it is applied to the whole TOA signal, an extension of
  the IPSS assumption that Zhai and Hu did not test;
- with ``-AER.Tronca 1`` the profile and the aerosol phase function are the
  truncated ones of the plane-parallel run (the factor is a ratio of two
  single scatterings computed with the same optical properties);
- the gaseous absorption enters through the absorption optical thickness
  of the profile (``Habs``); with ``-SOS.AbsModeCKD 1`` the profile log
  holds one CKD term only, use ``-SOS.AbsModeCKD 2`` or no absorption.
"""

import os
import shutil
import tempfile

import numpy as np

from . import params as P
from . import runner
from . import spherical_shell as ss

DEPOL_SOS = 0.0279   # CTE_MDF of inc/SOS.h


def read_profile_log(path):
    """Levels of an ``-AP.Log`` file: dict of arrays ``z``, ``hmol``,
    ``haer``, ``habs``, ``h`` (cumulative optical depths from the TOA).

    With gaseous absorption the file holds the profile without gas first,
    then the profile used by the run: the last table is returned.
    """
    tables, rows, inside = [], [], False
    with open(path) as f:
        for line in f:
            words = line.split()
            if "ALT" in words and "Hmol(I)" in words:
                if rows:
                    tables.append(rows)
                rows, inside = [], True
                continue
            if inside:
                try:
                    vals = [float(x) for x in words]
                except ValueError:
                    vals = None
                if vals and len(vals) == 8:
                    rows.append(vals)
                elif rows:
                    inside = False
    if rows:
        tables.append(rows)
    if not tables:
        raise ValueError("no profile table in %s" % path)
    a = np.array(tables[-1])
    return dict(z=a[:, 1], hmol=a[:, 2], haer=a[:, 3], habs=a[:, 4],
                h=a[:, 5])


def read_aerosol_file(path):
    """Single scattering albedo and Legendre coefficients ``beta11`` of P11
    from an ``-AER.ResFile`` file."""
    ssa, coefs = None, []
    with open(path) as f:
        for line in f:
            if line.startswith("SINGLE SCATTERING ALBEDO"):
                ssa = float(line.split(":")[1])
            words = line.split()
            if len(words) == 4:
                try:
                    coefs.append([float(x) for x in words])
                except ValueError:
                    pass
    beta11 = np.array(coefs)[:, 1] if coefs else np.array([1.0])
    return ssa, beta11


def legendre_p11(beta11):
    """P11(cos Theta) = sum_k beta11_k P_k(cos Theta), normalised to 1."""
    beta = np.asarray(beta11, dtype=float) / beta11[0]

    def p11(mu):
        return np.polynomial.legendre.legval(np.asarray(mu, float), beta)
    return p11


def profile_from_run(profile_log, aerosol_file=None, depol=DEPOL_SOS):
    """:class:`spherical_shell.Profile` of a SOS-ABS run."""
    lev = read_profile_log(profile_log)
    dmol = np.diff(lev["hmol"])
    daer = np.diff(lev["haer"])
    dabs = np.diff(lev["habs"])
    sca = {"rayleigh": dmol}
    phase = {"rayleigh": ss.rayleigh_p11(depol)}
    if daer.sum() > 0:
        if aerosol_file is None:
            raise ValueError("aerosols in the profile: aerosol_file needed")
        ssa, beta11 = read_aerosol_file(aerosol_file)
        sca["aerosol"] = ssa * daer
        phase["aerosol"] = legendre_p11(beta11)
    return ss.Profile(lev["z"], dmol + daer + dabs, sca, phase)


def run_ipss(params, angles_at="toa", re=ss.RE_EARTH, dz_max=1.0,
             base="pss", workdir=None, keep=False, pss=False, **run_kw):
    """SOS-ABS run with the IPSS spherical-shell correction at the TOA.

    Parameters
    ----------
    params : dict
        SOS-ABS parameters (see :func:`sosabs.run`). ``-SOS.OutputAlt``
        must be left at its default (TOA / ground outputs).
    angles_at : {"toa", "boa"}
        Whether the solar and viewing angles of the run are defined at the
        sensor (TOA) or at the ground point.
    re : float
        Earth radius (km).
    dz_max : float
        Maximum thickness (km) of the sublayers of the spherical
        integration (:meth:`spherical_shell.Profile.refine`).
    base : {"pss", "plane"}
        SOS-ABS run multiplied by the factor: pseudo-spherical attenuation
        of the solar beam (``-SOS.Spherical 1``, default: 2.1 % instead of
        4.4 % at SZA 84 deg, tau 1, against the Korkin et al. 2020
        benchmark) or plane-parallel (Zhai and Hu 2022 as written).
    pss : bool
        Also return the classical pseudo-spherical single-scattering factor
        (``pss_factor``, diagnostics).
    workdir, keep, **run_kw
        Passed to :func:`sosabs.run`.

    Returns
    -------
    xarray.Dataset
        :func:`sosabs.run` output with ``I_up``, ``Q_up``, ``U_up``
        corrected, the values of the run as ``*_up_pss`` or ``*_up_pp``
        and the factor ``ipss_factor`` (vza, azi).
    """
    par = P.full_parameters(params)
    if par["zout"] not in (None, -1.0, P.NOT_DBLE):
        raise ValueError("IPSS: TOA output only (-SOS.OutputAlt default)")
    tmp = None
    if workdir is None:
        tmp = workdir = tempfile.mkdtemp(prefix="sosabs_ipss_")
    workdir = os.path.abspath(workdir)
    if base not in ("pss", "plane"):
        raise ValueError("base: pss or plane")
    par["ficprofil_log"] = "Profile_ipss.log"
    par["ispher"] = 1 if base == "pss" else 0
    par["earth_radius"] = re
    try:
        ds = runner.run(par, workdir=workdir, keep=True, **run_kw)
        prof = profile_from_run(
            os.path.join(workdir, "LOG", par["ficprofil_log"]),
            os.path.join(workdir, "SOS", par["ficgranu"]))
    finally:
        if tmp is not None and not keep:
            shutil.rmtree(tmp, ignore_errors=True)
    prof = prof.refine(dz_max)
    sza = float(par["tetas"])
    vza = ds["vza"].values
    azi = ds["azi"].values
    fac = ss.ipss_factor(prof, sza, vza, azi, angles_at=angles_at, re=re,
                         base=base)
    da = ds["I_up"].copy(data=fac.T if ds["I_up"].dims[0] == "azi" else fac)
    suffix = "_pss" if base == "pss" else "_pp"
    for k in ("I_up", "Q_up", "U_up"):
        ds[k + suffix] = ds[k]
        ds[k] = ds[k] * da
        ds[k].attrs = dict(ds[k + suffix].attrs)
        ds[k].attrs["spherical_correction"] = "IPSS (Zhai and Hu 2022)"
    ds["ipss_factor"] = da
    ds["ipss_factor"].attrs = dict(
        long_name="IPSS factor I1_spherical / I1_%s" % (
            "pseudo_spherical" if base == "pss" else "plane_parallel"),
        units="1", angles_at=angles_at, earth_radius_km=re, base=base)
    # limb views: the line of sight from the TOA misses the ground (the
    # plane-parallel radiance has no meaning there)
    if angles_at == "toa":
        horizon = np.degrees(np.arcsin((re + prof.zbot) / (re + prof.ztoa)))
        limb = np.abs(vza) > horizon
    else:
        limb = np.zeros(vza.shape, bool)
    ds["ipss_limb"] = ("vza", limb, dict(
        long_name="line of sight above the horizon of the ground "
                  "(limb view): IPSS factor not applicable",
        units="1"))
    if pss:
        fp = ss.ipss_factor(prof, sza, vza, azi, angles_at=angles_at, re=re,
                            geometry="pss")
        ds["pss_factor"] = ds["I_up"].copy(
            data=fp.T if ds["I_up"].dims[0] == "azi" else fp)
        ds["pss_factor"].attrs = dict(
            long_name="pseudo-spherical single scattering factor "
                      "I1_pss / I1_plane_parallel", units="1")
    ds.attrs["spherical_correction"] = (
        "IPSS, Zhai and Hu (2022), JQSRT 282, 108132, upward TOA field; "
        "base run %s; angles at %s, Earth radius %g km"
        % (base, angles_at, re))
    return ds
