"""Sensitivity of the Rayleigh (molecular) signal to latitude and surface pressure, 340-700 nm.

The Rayleigh optical thickness is tau_R = sigma(lambda) N_A P / (m_a g): proportional to the surface
pressure P and inversely proportional to the gravity g, which depends on latitude (Bodhaine et al. 1999).
The tables of GRS / hGRS and of the tools here use the OSOAA table (Bodhaine, P = 1013.25 hPa,
CO2 360 ppm) scaled by P / 1013.25. The notebook docs/source/tutorials/rayleigh_latitude_pressure.ipynb
uses the outputs of this script:

    climatology   CAMS mean sea-level pressure of one year (one field a day at 12 UTC) over the sea
                  (|sp - msl| < 1 hPa), zonal statistics per 1 degree band -> msl_zonal_<year>.nc
    pressure      SOS-ABS, tau_R for an equivalent pressure P_eq = P g45 / g (950-1050 hPa), molecules
                  alone (AOT550 0) or with OPAC MACL (AOT550 0.1), HR 8 km -> rayleigh_pressure.nc
    height        SOS-ABS, scale height of the molecules HR 7/8/9 km, P_eq 1013.25 hPa, MACL exp(-z/2)
                  AOT550 0.1 and 0.3 -> rayleigh_height.nc

Common: 13 wavelengths 340-700 nm, no gas (-AP.AbsProfile.Type 7), rough sea (5 m s-1) + albedo 0 and
0.02 (diffuse field), SZA 20/40/60, 40 Gauss angles, polarisation. SOS-ABS uses a fixed depolarisation
factor (CTE_MDF 0.0279, inc/SOS.h). Wavelengths below 364 nm need CTE_WAMIN lowered (branch
feature/uv-wamin): run with SOS_ABS_ROOT set to such a build (checked at start).

    runjob -m 2G -n msl-clim -- python rayleigh_test.py climatology [year]
    python rayleigh_test.py check
    SOS_ABS_ROOT=<uv build> runjob -m 8G -n rayleigh -- python rayleigh_test.py run [nproc]
    python rayleigh_test.py assemble
"""
import glob
import os
import sys

import numpy as np
import xarray as xr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sos_parts as sp  # noqa: E402

BASE = "/data/vrtc/xlut/rayleigh"
WORK, CACHE = (os.path.join(BASE, d) for d in ("parts", "cache"))
CAMS = "/data/cams/world"

WLS = [0.34, 0.35, 0.36, 0.38, 0.40, 0.412, 0.443, 0.49, 0.51, 0.56, 0.62, 0.665, 0.70]
P_EQ = [950.0, 980.0, 1000.0, 1013.25, 1030.0, 1050.0]
HR = [7.0, 8.0, 9.0]
MODEL = "MACL"
SZA = [20.0, 40.0, 60.0]
ALB = [0.0, 0.02]
STUDIES = {"pressure": {"aot550": [0.0, 0.1]}, "height": {"aot550": [0.1, 0.3]}}
FIXED = {"-ANG.Rad.NbGauss": 40, "-ANG.Aer.NbGauss": 40, "-SOS.View.Dphi": 5, "-SOS.IGmax": 500,
         "-SOS.Ipolar": 1, "-AP.AbsProfile.Type": 7, "-AP.AerProfile.Type": 1, "-AP.AerHS.HA": 2.0,
         "-SURF.Type": 1, "-SURF.Glitter.Wind": 5.0, "-SOS.DirectSurf": 0}


def out_file(study):
    return os.path.join(BASE, f"rayleigh_{study}.nc")


# ---------------------------------------------------------------------------
# CAMS sea-level pressure
# ---------------------------------------------------------------------------
def climatology(year=2020):
    """Zonal statistics of the mean sea-level pressure over the sea, one field a day at 12 UTC."""
    files = sorted(glob.glob(os.path.join(CAMS, f"cams_forecast_{year}-??.nc")))
    if len(files) != 12:
        sys.exit(f"{len(files)} monthly files for {year} in {CAMS}")
    bands = np.arange(-90, 91, 1.0)
    samples = [[] for _ in bands[:-1]]
    months = []
    for f in files:
        with xr.open_dataset(f) as ds:
            t = ds.time.where(ds.time.dt.hour == 12, drop=True)
            lat = ds.latitude.values
            idx = np.clip(np.digitize(lat, bands) - 1, 0, len(bands) - 2)
            mon_sum, mon_n = np.zeros(len(bands) - 1), np.zeros(len(bands) - 1)
            for ti in t.values:
                s = ds.sel(time=ti)
                msl, sp_ = s.msl.values / 100, s.sp.values / 100
                sea = np.abs(sp_ - msl) < 1.0
                for k in range(len(bands) - 1):
                    rows = idx == k
                    v = msl[rows][sea[rows]]
                    if v.size:
                        samples[k].append(v.astype(np.float32))
                        mon_sum[k] += v.sum()
                        mon_n[k] += v.size
            with np.errstate(invalid="ignore"):
                mon = mon_sum / mon_n
            months.append(mon)
        print(f"{os.path.basename(f)}: {t.size} fields", flush=True)
    centre = 0.5 * (bands[:-1] + bands[1:])
    q = [5, 25, 50, 75, 95]
    stats = np.full((len(centre), len(q)), np.nan)
    mean, n, pmin, pmax = (np.full(len(centre), np.nan) for _ in range(4))
    for k, s in enumerate(samples):
        if s:
            v = np.concatenate(s)
            stats[k] = np.percentile(v, q)
            mean[k], n[k], pmin[k], pmax[k] = v.mean(), v.size, v.min(), v.max()
    ds = xr.Dataset({"msl_mean": ("lat", mean), "msl_quantile": (("lat", "quantile"), stats),
                     "msl_min": ("lat", pmin), "msl_max": ("lat", pmax), "n": ("lat", n),
                     "msl_month": (("month", "lat"), np.array(months))},
                    coords={"lat": centre, "quantile": q, "month": np.arange(1, 13)},
                    attrs={"title": f"CAMS mean sea-level pressure over the sea, {year}, zonal statistics (hPa)",
                           "source": f"{CAMS}/cams_forecast_{year}-MM.nc, one field a day at 12 UTC",
                           "sea": "|sp - msl| < 1 hPa (surface at sea level: sea and the lowest coasts)"})
    os.makedirs(BASE, exist_ok=True)
    out = os.path.join(BASE, f"msl_zonal_{year}.nc")
    ds.to_netcdf(out)
    print(out)


# ---------------------------------------------------------------------------
# SOS-ABS runs
# ---------------------------------------------------------------------------
def params(wl, p_eq, hr):
    par = dict(FIXED)
    par.update(sp.aerosol(MODEL, wl))
    par.update({"-SOS_Main.Wa": wl, "-AP.MOT": round(sp.rayleigh_ot(wl, p_eq), 6), "-AP.Psurf": p_eq,
                "-AP.HR": hr, "-SURF.Ind": sp.dh.water_index(wl)})
    return par


def tasks():
    t = [("pressure", wl, p, 8.0) for p in P_EQ for wl in WLS]
    t += [("height", wl, 1013.25, h) for h in HR for wl in WLS]
    return t


def part_file(study, wl, p_eq, hr):
    return os.path.join(WORK, f"{study}_wl{wl:.3f}_p{p_eq:.2f}_hr{hr:.1f}.nc")


def make_part(study, wl, p_eq, hr):
    aots = STUDIES[study]["aot550"]
    grid = {"-AER.AOTref": np.array(aots) * sp.aot_ratio(MODEL, wl), "-ANG.Thetas": SZA, "-SURF.Alb": ALB}
    expand = {"wl": wl, "p_eq": p_eq} if study == "pressure" else {"wl": wl, "hr": hr}
    return lambda n: sp.lut(grid, params(wl, p_eq, hr), part_file(study, wl, p_eq, hr), expand,
                            rename={"aot_ref": "aot550"}, coords={"aot550": aots}, nproc=n, cache=CACHE)


def check():
    os.makedirs(CACHE, exist_ok=True)
    for wl in (0.34, 0.443):
        for p in (950.0, 1013.25):
            par = params(wl, p, 8.0)
            par.update({"-AER.AOTref": 0.0, "-ANG.Thetas": 40.0, "-SURF.Alb": 0.0})
            sp.timed_run(par, f"{wl * 1e3:.0f} nm P_eq {p:7.2f} tau_R {par['-AP.MOT']:.4f}")


def run(nproc):
    root = sp.sosabs.sos_root()
    with open(os.path.join(root, "inc", "SOS.h")) as fh:
        wamin = float(next(l.split()[2] for l in fh if l.startswith("#define CTE_WAMIN")))
    if wamin > min(WLS):
        sys.exit(f"{root}: CTE_WAMIN {wamin} um > {min(WLS)}: set SOS_ABS_ROOT to a build of feature/uv-wamin")
    for d in (WORK, CACHE):
        os.makedirs(d, exist_ok=True)
    todo = [t for t in tasks() if not os.path.exists(part_file(*t))]
    sp.run([(t, make_part(*t)) for t in todo], nproc, 12, "rayleigh_test")


def assemble():
    for study in STUDIES:
        files = [part_file(*t) for t in tasks() if t[0] == study]
        out = out_file(study)
        sp.assemble(files, out, {"title": f"SOS-ABS: Rayleigh sensitivity ({study}), 340-700 nm",
                                 "settings": str(FIXED), "aerosol": MODEL,
                                 "rayleigh": "OSOAA table (Bodhaine et al. 1999, 1013.25 hPa, CO2 360 ppm) x "
                                             "P_eq / 1013.25"})
        ds = sp.reload(out)
        sza = ds.sza if "sza" in ds else ds.thetas
        ds["rho_toa"] = ds.I_up / np.cos(np.radians(sza))
        ds["tau_r"] = xr.DataArray([sp.rayleigh_ot(w, 1013.25) for w in ds.wl.values], dims="wl") * (
            ds.p_eq / 1013.25 if "p_eq" in ds.dims else 1.0)
        sp.sosabs.write_netcdf(ds, out)


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "check"
    if cmd == "climatology":
        climatology(int(sys.argv[2]) if len(sys.argv) > 2 else 2020)
    elif cmd == "run":
        run(int(sys.argv[2]) if len(sys.argv) > 2 else 9)
    else:
        {"check": check, "assemble": assemble}.get(cmd, lambda: None)()
