"""Effect of tropospheric NO2 on the TOA reflectance and on rho_w (400-665 nm).

SOS-ABS takes NO2 from the fixed file fic/SO2-NO2 (a background profile of 5.1e15 molec cm-2, mostly
stratospheric) whatever the gas profile type. Coastal and urban sites (Chesapeake Bay, AAOT, Venice) have
tropospheric columns of 0.5-2e16 molec cm-2 in the boundary layer. The NO2 profile is changed through user gas
profiles (-AP.AbsProfile.Type 0, gas_profile.py), otherwise US62:

    none      no NO2
    strat     NO2 of fic/SO2-NO2 (reference: what SOS-ABS and the GRS tables use)
    bl05 / bl1 / bl2   strat + 0.5 / 1 / 2e16 molec cm-2 in 0-1 km (boundary layer)
    ft1       strat + 1e16 molec cm-2 in 2-5 km (free troposphere, transported)

Atmosphere and aerosols as dust_height_test.py: OPAC WASO and MACL (MOPSMAP, RH 70), exp(-z/2), AOT550 0.1 and
0.3; rough sea (Cox-Munk 5 m s-1) + Lambertian albedo 0 and 0.02 (water signal), diffuse field;
CKD 10 cm-1 (mode 1), 40 Gauss angles, polarisation. 9 wavelengths (centres of the CKD intervals at 400, 412,
443, 470, 490, 510, 560, 620, 665 nm), SZA 20/40/60.

    python no2_test.py check
    runjob -m 8G -n no2 -- python no2_test.py run [nproc]
    python no2_test.py assemble
    python no2_test.py analyze      # TOA and rho_w errors when the tropospheric NO2 is ignored
"""
import os
import sys

import numpy as np
import xarray as xr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sos_parts as sp  # noqa: E402
import gas_profile as gp  # noqa: E402

BASE = "/data/vrtc/xlut/no2"
WORK, CACHE, PROF = (os.path.join(BASE, d) for d in ("parts", "cache", "profiles"))
OUT = os.path.join(BASE, "no2_test.nc")

WLS = [sp.ckd_centre(w) for w in (400, 412, 443, 470, 490, 510, 560, 620, 665)]
MODELS = ["WASO", "MACL"]
TROP = {"none": None, "strat": None, "bl05": (0.5e16, 0, 1), "bl1": (1e16, 0, 1), "bl2": (2e16, 0, 1),
        "ft1": (1e16, 2, 5)}
GRID = {"aot550": [0.1, 0.3], "-ANG.Thetas": [20.0, 40.0, 60.0], "-SURF.Alb": [0.0, 0.02]}
PSURF = 1013.0
FIXED = {"-ANG.Rad.NbGauss": 40, "-ANG.Aer.NbGauss": 40, "-SOS.View.Dphi": 5, "-SOS.IGmax": 500,
         "-SOS.Ipolar": 1, "-AP.Psurf": PSURF, "-AP.HR": 8.0, "-AP.AerProfile.Type": 1, "-AP.AerHS.HA": 2.0,
         "-AP.AbsProfile.Type": 0, "-AP.SpectralResol": 10, "-SOS.AbsModeCKD": 1,
         "-SURF.Type": 1, "-SURF.Glitter.Wind": 5.0, "-SOS.DirectSurf": 0}


def profiles():
    """Write the user profiles; returns {variant: (file, NO2 column)}."""
    os.makedirs(PROF, exist_ok=True)
    base = gp.regrid(gp.us62(), gp.near_surface_grid())
    out = {}
    for v, trop in TROP.items():
        p = {k: a.copy() for k, a in base.items()}
        if v == "none":
            p["NO2"][:] = 0.0
        elif trop is not None:
            col, zb, zt = trop
            unit = gp.column(gp.add_layer({**p, "NO2": np.zeros(gp.NLEV)}, "NO2", 1.0, zb, zt), "NO2")
            p = gp.add_layer(p, "NO2", col / unit, zb, zt)          # 1 ppmv in the layer gives `unit`
        out[v] = (gp.write(p, os.path.join(PROF, f"{v}.txt")), gp.column(p, "NO2"))
    return out


def params(model, variant, wl):
    par = dict(FIXED)
    par.update(sp.aerosol(model, wl))
    par.update({"-SOS_Main.Wa": wl, "-AP.MOT": sp.rayleigh_ot(wl, PSURF), "-SURF.Ind": sp.dh.water_index(wl),
                "-AP.AbsProfile.UserFile": os.path.join(PROF, f"{variant}.txt")})
    return par


def part_file(model, variant, wl):
    return os.path.join(WORK, f"{model}_{variant}_wl{wl:.6f}.nc")


def tasks():
    return [(m, v, w) for m in MODELS for v in TROP for w in WLS]


def make_part(model, variant, wl):
    ratio = sp.aot_ratio(model, wl)
    grid = {"-AER.AOTref": np.array(GRID["aot550"]) * ratio, "-ANG.Thetas": GRID["-ANG.Thetas"],
            "-SURF.Alb": GRID["-SURF.Alb"]}
    return lambda n: sp.lut(grid, params(model, variant, wl), part_file(model, variant, wl),
                            {"model": model, "no2": variant, "wl": wl}, rename={"aot_ref": "aot550"},
                            coords={"aot550": GRID["aot550"]}, nproc=n, cache=CACHE)


def check():
    os.makedirs(CACHE, exist_ok=True)
    cols = profiles()
    for v, (f, c) in cols.items():
        print(f"{v:6s} NO2 column {c:.3e} molec cm-2  {f}")
    wl = WLS[2]
    base = params("WASO", "strat", wl)
    base.update({"-AER.AOTref": 0.1 * sp.aot_ratio("WASO", wl), "-ANG.Thetas": 40.0, "-SURF.Alb": 0.0})
    # the user profile written from US62 must reproduce -AP.AbsProfile.Type 6 (on its own grid)
    us = dict(base)
    us.update({"-AP.AbsProfile.UserFile": gp.write(gp.us62(), os.path.join(PROF, "us62_check.txt"))})
    t6 = {k: v for k, v in base.items() if k != "-AP.AbsProfile.UserFile"}
    t6["-AP.AbsProfile.Type"] = 6
    sp.timed_run(t6, f"{wl * 1e3:.1f} nm Type 6        ")
    sp.timed_run(us, f"{wl * 1e3:.1f} nm user US62     ")
    for v in TROP:
        par = dict(base)
        par["-AP.AbsProfile.UserFile"] = os.path.join(PROF, f"{v}.txt")
        sp.timed_run(par, f"{wl * 1e3:.1f} nm {v:16s}")


def run(nproc):
    for d in (WORK, CACHE):
        os.makedirs(d, exist_ok=True)
    profiles()
    todo = [t for t in tasks() if not os.path.exists(part_file(*t))]
    n_runs = int(np.prod([len(v) for v in GRID.values()]))
    sp.run([(t, make_part(*t)) for t in todo], nproc, n_runs, "no2_test")


def assemble():
    cols = profiles()
    ds = sp.assemble([part_file(*t) for t in tasks()], OUT, {
        "title": "SOS-ABS: effect of tropospheric NO2 on the TOA reflectance",
        "no2_variants": "; ".join(f"{k}: {v}" for k, v in TROP.items()),
        "settings": str(FIXED)}, str_coords=("model", "no2"))
    ds = xr.open_dataset(OUT).load()
    ds["no2_column"] = ("no2", [cols[v][1] for v in ds.no2.values], {"units": "molec cm-2"})
    sza = ds.sza if "sza" in ds else ds.thetas
    ds["rho_toa"] = ds.I_up / np.cos(np.radians(sza))
    sp.sosabs.write_netcdf(ds, OUT)


def analyze(vza=30.0, azi=90.0):
    """Errors when the processing assumes the strat profile: TOA difference (black sea) and rho_w error =
    TOA difference / (d rho_toa / d albedo) of the strat run (albedo 0.02)."""
    ds = xr.open_dataset(OUT)
    sza = "sza" if "sza" in ds.dims else "thetas"
    r = ds.rho_toa.sel(vza=vza, method="nearest").sel(azi=azi, method="nearest")
    ref = r.sel(no2="strat")
    dalb = (ref.sel(alb=0.02) - ref.sel(alb=0.0)) / 0.02 if "alb" in r.dims else None
    alb = "alb" if "alb" in r.dims else "surf_alb"
    if dalb is None:
        dalb = (ref.sel({alb: 0.02}) - ref.sel({alb: 0.0})) / 0.02
    err = (r.sel({alb: 0.02}) - ref.sel({alb: 0.02})) / dalb
    import pandas as pd
    pd.set_option("display.width", 200)
    for m in MODELS:
        for s in (20.0, 60.0):
            t = (1e4 * err.sel(model=m, aot550=0.1, **{sza: s})).to_pandas()
            t.columns = [f"{w * 1e3:.0f}" for w in t.columns]
            print(f"\nrho_w error (x1e-4) if NO2 = strat is assumed: {m}, AOT550 0.1, SZA {s:.0f}, "
                  f"VZA {vza:.0f} / azi {azi:.0f}")
            print(t.loc[[v for v in TROP if v != "strat"]].round(1).to_string())


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "check"
    {"check": check, "assemble": assemble, "analyze": analyze}.get(cmd, lambda: None)()
    if cmd == "run":
        run(int(sys.argv[2]) if len(sys.argv) > 2 else 12)
