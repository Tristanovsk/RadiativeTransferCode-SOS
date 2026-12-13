"""Shared pieces of the SOS-ABS simulation tools: OPAC aerosols at any wavelength, CKD wavelengths, and
runs split in parts (one LUT file each) run in parallel, with restart, assembled in one file."""
import os
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

import numpy as np
import xarray as xr

import dust_height_test as dh
import sosabs

MOPSMAP_WL = np.round(np.arange(0.35, 2.6001, 0.05), 2)      # wavelengths of the MOPSMAP files (um)


def ckd_centre(wl_nm, step=10.0):
    """Wavelength (um) of the centre of the CKD interval (step cm-1) containing wl_nm."""
    nu = 1e7 / wl_nm
    return round(float(1e4 / (np.floor(nu / step) * step + step / 2)), 6)


def opac_file(model, wl, ascii_dir=None):
    """MOPSMAP file of model at the file wavelength nearest to wl (um)."""
    w = float(MOPSMAP_WL[np.argmin(np.abs(MOPSMAP_WL - wl))])
    f = dh.opac_file(model, w)
    return f if ascii_dir is None else os.path.join(ascii_dir, os.path.basename(f))


def cext(model, wl, ascii_dir=None):
    """Extinction cross section at wl (um), log-log interpolation between the MOPSMAP files."""
    i = int(np.clip(np.searchsorted(MOPSMAP_WL, wl) - 1, 0, len(MOPSMAP_WL) - 2))
    w0, w1 = MOPSMAP_WL[i], MOPSMAP_WL[i + 1]

    def c(w):
        f = dh.opac_file(model, float(w))
        if ascii_dir is not None:
            f = os.path.join(ascii_dir, os.path.basename(f))
        with open(f) as fh:
            return float(fh.readline().split(":")[1])
    c0, c1 = c(w0), c(w1)
    return float(np.exp(np.interp(np.log(wl), np.log([w0, w1]), np.log([c0, c1]))))


def aerosol(model, wl, ascii_dir=None):
    """Aerosol keywords at wl (um); multiply -AER.AOTref by aot_ratio(model, wl) times AOT(550)."""
    return {"-AER.Model": 4, "-AER.Tronca": 0, "-AER.ExtData": opac_file(model, wl, ascii_dir),
            "-AER.Waref": wl}


def aot_ratio(model, wl, ascii_dir=None):
    return cext(model, wl, ascii_dir) / cext(model, 0.55, ascii_dir)


def rayleigh_ot(wl, psurf):
    return dh.rayleigh_ot(wl) * psurf / dh.PRESSURE


def lut(grid, fixed, out, expand, rename=None, coords=None, nproc=1, cache=None, root=None):
    """One part: sosabs.build_lut (exe backend) checked for NaN and failed runs, written to out."""
    if os.path.exists(out):
        return out
    ds = sosabs.build_lut(grid, fixed, n_workers=nproc, backend="exe", cache_dir=cache, root=root,
                          verbose=False)
    n_nan = int(np.isnan(ds.I_up).sum())
    if n_nan or ds.attrs.get("n_failed_runs", 0):
        raise RuntimeError(f"{out}: {n_nan} NaN, failed runs {ds.attrs.get('failed_runs')}")
    if rename:
        ds = ds.rename(rename)
    if coords:
        ds = ds.assign_coords(coords)
    ds = ds.expand_dims({k: [v] for k, v in expand.items()})
    tmp = out + ".part"
    sosabs.write_netcdf(ds, tmp)
    os.replace(tmp, out)
    return out


def run(parts, nproc, runs_per_part, label=""):
    """parts: list of (name, callable(n_workers) -> file). nproc SOS runs at a time."""
    todo = [(n, f) for n, f in parts]
    n_par = max(1, nproc // runs_per_part)
    n_w = max(1, min(runs_per_part, nproc))
    print(f"{time.strftime('%F %T')} {label}: {len(todo)} parts to run ({runs_per_part} runs each), "
          f"{n_par} parts in parallel, SOS root {os.environ.get('SOS_ABS_ROOT')}", flush=True)
    t0 = time.time()
    with ThreadPoolExecutor(n_par) as ex:
        futs = {ex.submit(f, n_w): n for n, f in todo}
        for i, fut in enumerate(as_completed(futs), 1):
            fut.result()                                    # stops on the first failed part
            print(f"{time.strftime('%F %T')} [{i}/{len(todo)}] {futs[fut]} "
                  f"({(time.time() - t0) / i:.0f} s per part)", flush=True)


def assemble(files, out, attrs, str_coords=()):
    ds = xr.combine_by_coords([xr.open_dataset(f) for f in files], combine_attrs="drop")
    for c in str_coords:
        ds[c] = ds[c].values.astype(str)
        ds[c].encoding = {}
    ds.attrs.update(attrs)
    ds.attrs["history"] = f"created {time.strftime('%F %T')}"
    sosabs.write_netcdf(ds, out)
    print(out)
    return ds


def timed_run(par, label):
    t = time.time()
    ds = sosabs.run(par, backend="exe")
    sza = par.get("-ANG.Thetas", 40.0)
    rho = float(ds.I_up.sel(vza=0, method="nearest").isel(azi=0)) / np.cos(np.radians(sza))
    print(f"{label}: rho_toa(nadir) {rho:.6f} ({time.time() - t:.1f} s)", flush=True)
    return rho


def reload(path):
    """The file loaded in memory and closed, so that it can be written again."""
    with xr.open_dataset(path) as ds:
        return ds.load()
