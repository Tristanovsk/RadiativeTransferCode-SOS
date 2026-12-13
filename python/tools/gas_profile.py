"""User gas profiles of SOS-ABS (-AP.AbsProfile.Type 0) built from the built-in US standard 1962 profile.

The US62 data (altitude, pressure, temperature, H2O, CO2, O3, N2O, CO, CH4, O2, density on 50 levels) are read
from the DATA statements of src/SOS_SUB_TRS.F (subroutine USTAD62), NO2 and SO2 from fic/SO2-NO2, so that a
user profile written unchanged reproduces -AP.AbsProfile.Type 6. The profile can then be changed: regridded
(levels added near the surface), cut at a surface altitude (elevated surface), and a gas added in a layer.

File format (docs/source/input_files.rst): 50 lines, no header, of 14 columns: index, altitude (km),
pressure (hPa), temperature (K), H2O, CO2, O3, N2O, CO, CH4, O2 (ppmv), density, NO2, SO2 (ppmv).
"""
import os
import re

import numpy as np

ROOT = os.environ.get("SOS_ABS_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
NLEV = 50
GASES = ["H2O", "CO2", "O3", "N2O", "CO", "CH4", "O2"]
_DATA_NAMES = {"ALT1": "alt", "P1": "p", "T1": "t", "ROH2O1": "H2O", "ROCO21": "CO2", "ROO31": "O3",
               "RON2O1": "N2O", "ROCO1": "CO", "ROCH41": "CH4", "ROO21": "O2", "DENS1": "dens"}
NA, G, M_AIR = 6.02214e23, 9.80665, 28.964e-3          # molec/mol, m s-2, kg/mol


def _fortran_data(subroutine="USTAD62", src=os.path.join(ROOT, "src", "SOS_SUB_TRS.F")):
    text = open(src).read()
    i0 = text.index(f"SUBROUTINE {subroutine}")
    body = text[i0:text.index("END", text.index("RETURN", i0))]
    out = {}
    for name, key in _DATA_NAMES.items():
        m = re.search(rf"^\s+DATA {name}\s*/(.*?)/", body, re.S | re.M)
        lines = [ln[6:] for ln in m.group(1).splitlines()]          # drop the continuation column
        vals = re.findall(r"[-+]?\d*\.?\d+(?:[EeDd][-+]?\d+)?", " ".join(lines))
        out[key] = np.array([float(v.replace("D", "E").replace("d", "e")) for v in vals])
        if len(out[key]) != NLEV:
            raise ValueError(f"{subroutine} {name}: {len(out[key])} values")
    return out


#: built-in profiles of DATATM (-AP.AbsProfile.Type 1-6) and their subroutines
STANDARD = {1: "TROPICA", 2: "MIDLASU", 3: "MIDLAWI", 4: "SUBSUMM", 5: "SUBWINT", 6: "USTAD62"}


def standard(atm_type=6):
    """Built-in profile -AP.AbsProfile.Type `atm_type` (1-6) as a dict of arrays (50 levels, bottom to top);
    NO2 and SO2 of fic/SO2-NO2, as SOS-ABS uses them with every type."""
    prof = _fortran_data(STANDARD[atm_type])
    so2_no2 = np.loadtxt(os.path.join(ROOT, "fic", "SO2-NO2"))[:NLEV]
    prof["SO2"], prof["NO2"] = so2_no2[:, 0], so2_no2[:, 1]
    return prof


def us62():
    """US62 profile (-AP.AbsProfile.Type 6)."""
    return standard(6)


def regrid(prof, alt):
    """Profile on new altitudes (50, km): log(p) and the other columns linear in altitude."""
    alt = np.asarray(alt, float)
    if len(alt) != NLEV or np.any(np.diff(alt) <= 0):
        raise ValueError("50 increasing altitudes needed")
    out = {"alt": alt, "p": np.exp(np.interp(alt, prof["alt"], np.log(prof["p"])))}
    for k in prof:
        if k not in ("alt", "p"):
            out[k] = np.interp(alt, prof["alt"], prof[k])
    return out


def near_surface_grid(extra=(0.25, 0.5, 0.75), drop=(105.0, 110.0, 115.0)):
    """US62 levels with levels added near the surface, the same number removed above 100 km."""
    alt = sorted(set(us62()["alt"]) - set(drop) | set(extra))
    if len(alt) != NLEV:
        raise ValueError(f"{len(alt)} levels")
    return np.array(alt)


def elevated(prof, z0):
    """Surface at altitude z0 (km): the profile above z0 on 50 levels, altitudes counted from the surface.

    The levels of the original profile are compressed into [z0, top]; the altitudes are then shifted so that
    the surface is at 0 (the aerosol profiles of SOS are counted from the surface)."""
    top = prof["alt"][-1]
    new = z0 + prof["alt"] * (top - z0) / top
    out = regrid(prof, new)
    out["alt"] = new - z0
    return out


def add_layer(prof, gas, dc_ppmv, zbot, ztop):
    """Add dc_ppmv to the mixing ratio of gas at the levels in [zbot, ztop]."""
    out = {k: v.copy() for k, v in prof.items()}
    sel = (out["alt"] >= zbot - 1e-9) & (out["alt"] <= ztop + 1e-9)
    out[gas][sel] += dc_ppmv
    return out


def column(prof, gas):
    """Column (molecules cm-2) as SOS-ABS integrates it: layer mean of the mixing ratio times dp."""
    dp = -np.diff(prof["p"]) * 100.0                                   # Pa
    c = 0.5 * (prof[gas][:-1] + prof[gas][1:]) * 1e-6                 # mol/mol
    return float(np.sum(dp * c) / (G * M_AIR) * NA * 1e-4)


def write(prof, path):
    cols = ["alt", "p", "t"] + GASES + ["dens", "NO2", "SO2"]
    with open(path, "w") as f:
        for j in range(NLEV):
            f.write(f"{j + 1:3d} " + " ".join(f"{prof[c][j]:.6e}" for c in cols) + "\n")
    return path
