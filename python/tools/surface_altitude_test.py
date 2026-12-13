"""Gas absorption over an elevated surface (high-altitude lakes): -AP.Psurf scaling versus the profile cut at
the surface altitude.

With a standard gas profile, -AP.Psurf multiplies the pressure of every level by Psurf / 1013 (DATATM): the
temperatures and mixing ratios stay those of sea level, and every column, ozone included, is scaled by
Psurf / 1013. Before the fix of branch fix/psurf-gas-columns (33593f7) the columns were not scaled at all (only
the pressures of the k(P,T) lookup were): run with SOS_ABS_ROOT set to a build with that fix. Over a lake at
altitude z0 the atmosphere is the part of the profile above z0: colder near the surface, and an ozone column
almost unchanged. The gas-coupling models of the GRS / hGRS tables (gaseous_coupling_full_range) were fitted
at 1013 hPa only.

    psurf   US62 (-AP.AbsProfile.Type 6) with -AP.Psurf = P_US62(z0)
    cut     US62 above z0 (gas_profile.elevated, user profile), same surface pressure
    nogas   no absorption (-AP.AbsProfile.Type 7), same surface pressure: gas transmittance = gas / nogas

z0 = 0, 1, 2, 3, 4.5 km. H2O column set to 1.0 g cm-2 in both (GRS uses the retrieved or CAMS column); the
other columns follow the profile. Rayleigh optical thickness scaled by Psurf. Aerosols OPAC MACL (MOPSMAP,
RH 70), exp(-z/2) above the surface, AOT550 0.1 and 0.3; rough sea (5 m s-1) + albedo 0 and 0.03, diffuse
field; CKD 10 cm-1 mode 1, 40 Gauss angles, scalar. SZA 30 and 60. 17 wavelengths in the absorption bands
used by GRS / hGRS (O3 600, O2-B 687, H2O 719/820/905/940/1130, O2-A 761/765, O2 1268, H2O 1360,
CO2 1580/1610/2010/2060, H2O 2150, CH4 2300 nm).

    python surface_altitude_test.py check
    runjob -m 8G -n zsurf -- python surface_altitude_test.py run [nproc]
    python surface_altitude_test.py assemble
    python surface_altitude_test.py analyze
"""
import os
import sys

import numpy as np
import xarray as xr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sos_parts as sp  # noqa: E402
import gas_profile as gp  # noqa: E402

BASE = "/data/vrtc/xlut/surface_altitude"
WORK, CACHE, PROF = (os.path.join(BASE, d) for d in ("parts", "cache", "profiles"))
OUT = os.path.join(BASE, "surface_altitude_test.nc")

Z0 = [0.0, 1.0, 2.0, 3.0, 4.5]
METHODS = ["psurf", "cut", "nogas"]
WLS = [sp.ckd_centre(w) for w in (600, 687, 719, 761, 765, 820, 905, 940, 1130, 1268, 1360, 1580, 1610,
                                  2010, 2060, 2150, 2300)]
MODEL = "MACL"
H2O = 1.0
GRID = {"aot550": [0.1, 0.3], "-ANG.Thetas": [30.0, 60.0], "-SURF.Alb": [0.0, 0.03]}
FIXED = {"-ANG.Rad.NbGauss": 40, "-ANG.Aer.NbGauss": 40, "-SOS.View.Dphi": 5, "-SOS.IGmax": 500,
         "-SOS.Ipolar": 0, "-AP.HR": 8.0, "-AP.AerProfile.Type": 1, "-AP.AerHS.HA": 2.0,
         "-AP.SpectralResol": 10, "-SOS.AbsModeCKD": 1,
         "-SURF.Type": 1, "-SURF.Glitter.Wind": 5.0, "-SOS.DirectSurf": 0}


def psurf(z0):
    p = gp.us62()
    return float(np.exp(np.interp(z0, p["alt"], np.log(p["p"]))))


def profile_file(z0):
    os.makedirs(PROF, exist_ok=True)
    return gp.write(gp.elevated(gp.us62(), z0), os.path.join(PROF, f"cut_z{z0:.1f}.txt"))


def params(method, z0, wl):
    ps = psurf(z0)
    par = dict(FIXED)
    par.update(sp.aerosol(MODEL, wl))
    par.update({"-SOS_Main.Wa": wl, "-AP.MOT": sp.rayleigh_ot(wl, ps), "-SURF.Ind": sp.dh.water_index(wl),
                "-AP.Psurf": round(ps, 3)})
    if method == "psurf":
        par.update({"-AP.AbsProfile.Type": 6, "-AP.H2O": H2O})
    elif method == "cut":
        par.update({"-AP.AbsProfile.Type": 0, "-AP.AbsProfile.UserFile": profile_file(z0), "-AP.H2O": H2O})
    else:
        par.update({"-AP.AbsProfile.Type": 7})
        for k in ("-AP.SpectralResol", "-SOS.AbsModeCKD"):
            par.pop(k)
    return par


def part_file(method, z0, wl):
    return os.path.join(WORK, f"{method}_z{z0:.1f}_wl{wl:.6f}.nc")


def tasks():
    return [(m, z, w) for m in METHODS for z in Z0 for w in WLS]


def make_part(method, z0, wl):
    grid = {"-AER.AOTref": np.array(GRID["aot550"]) * sp.aot_ratio(MODEL, wl),
            "-ANG.Thetas": GRID["-ANG.Thetas"], "-SURF.Alb": GRID["-SURF.Alb"]}
    return lambda n: sp.lut(grid, params(method, z0, wl), part_file(method, z0, wl),
                            {"method": method, "z0": z0, "wl": wl}, rename={"aot_ref": "aot550"},
                            coords={"aot550": GRID["aot550"]}, nproc=n, cache=CACHE)


def check():
    os.makedirs(CACHE, exist_ok=True)
    for z0 in Z0:
        e = gp.elevated(gp.us62(), z0)
        print(f"z0 {z0:.1f} km: Psurf {psurf(z0):7.2f} hPa (cut profile {e['p'][0]:7.2f}), T {e['t'][0]:.1f} K, "
              f"O3 {gp.column(e, 'O3') / 2.687e16:.0f} DU (psurf scaling: "
              f"{gp.column(gp.us62(), 'O3') / 2.687e16 * psurf(z0) / 1013:.0f} DU)")
    for wl in (sp.ckd_centre(761), sp.ckd_centre(940)):
        for z0 in (0.0, 3.0):
            for m in METHODS:
                par = params(m, z0, wl)
                par.update({"-AER.AOTref": 0.1 * sp.aot_ratio(MODEL, wl), "-ANG.Thetas": 30.0,
                            "-SURF.Alb": 0.03})
                sp.timed_run(par, f"{wl * 1e3:7.2f} nm z0 {z0:.0f} km {m:5s}")


def run(nproc):
    root = sp.sosabs.sos_root()
    if os.system(f"git -C {root} merge-base --is-ancestor 33593f7 HEAD 2>/dev/null") != 0:
        sys.exit(f"{root} does not have the Psurf fix (33593f7): set SOS_ABS_ROOT to a build that has")
    for d in (WORK, CACHE):
        os.makedirs(d, exist_ok=True)
    for z in Z0:
        profile_file(z)
    todo = [t for t in tasks() if not os.path.exists(part_file(*t))]
    n_runs = int(np.prod([len(v) for v in GRID.values()]))
    sp.run([(t, make_part(*t)) for t in todo], nproc, n_runs, "surface_altitude_test")


def assemble():
    sp.assemble([part_file(*t) for t in tasks()], OUT, {
        "title": "SOS-ABS: gas absorption over an elevated surface, Psurf scaling versus cut profile",
        "settings": str(FIXED), "h2o_column": f"{H2O} g cm-2", "aerosol": MODEL}, str_coords=("method",))
    ds = sp.reload(OUT)
    sza = ds.sza if "sza" in ds else ds.thetas
    ds["rho_toa"] = ds.I_up / np.cos(np.radians(sza))
    ds = ds.assign_coords(psurf=("z0", [psurf(z) for z in ds.z0.values]))
    sp.sosabs.write_netcdf(ds, OUT)


def analyze(vza=30.0, azi=90.0):
    """Gas transmittance of the water signal (albedo difference) and of the path (albedo 0), cut vs psurf."""
    ds = xr.open_dataset(OUT)
    sza = "sza" if "sza" in ds.dims else "thetas"
    alb = next(d for d in ds.dims if "alb" in d)
    r = ds.rho_toa.sel(vza=vza, method="nearest").sel(azi=azi, method="nearest").sel(aot550=0.1)
    sig = (r.sel({alb: 0.03}) - r.sel({alb: 0.0}))
    t_sig = sig / sig.sel({"method": "nogas"})
    t_path = r.sel({alb: 0.0}) / r.sel({alb: 0.0}).sel({"method": "nogas"})
    import pandas as pd
    pd.set_option("display.width", 220)
    for name, t in (("water-signal", t_sig), ("path", t_path)):
        for s in (30.0, 60.0):
            d = (t.sel({"method": "cut"}) - t.sel({"method": "psurf"})).sel({sza: s})
            tab = (1e3 * d).to_pandas()
            tab.columns = [f"{w * 1e3:.0f}" for w in tab.columns]
            print(f"\n{name} gas transmittance, cut - psurf (x1e-3), SZA {s:.0f}, AOT550 0.1:")
            print(tab.round(1).to_string())
    tab = t_sig.sel({"method": "psurf", sza: 30.0}).to_pandas()
    tab.columns = [f"{w * 1e3:.0f}" for w in tab.columns]
    print("\nwater-signal gas transmittance, psurf, SZA 30:")
    print(tab.round(3).to_string())


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "check"
    {"check": check, "assemble": assemble, "analyze": analyze}.get(cmd, lambda: None)()
    if cmd == "run":
        run(int(sys.argv[2]) if len(sys.argv) > 2 else 12)
