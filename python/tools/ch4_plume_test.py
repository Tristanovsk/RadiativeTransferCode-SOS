"""Signal of a CH4 plume over water in the SWIR (1560-1700 and 2100-2450 nm), off and in the sun glint.

US62 gases (user profile on a grid with levels at 0.25, 0.5 and 0.75 km, gas_profile.py) with CH4 added at the
levels of 0-0.5 km (layers 0-0.5 km at full enhancement, 0.5-0.75 km at half): enhancements of 0, 500, 1000,
2000, 5000 and 10000 ppm m (sum over the layers of the mean enhancement times the thickness). Aerosols OPAC MACL
(MOPSMAP, RH 70), exp(-z/2), AOT550 0.05 and 0.2; rough sea (Cox-Munk 2 and 7 m s-1) with the direct glint
(-SOS.DirectSurf 1), black water; CKD 10 cm-1 mode 1, one interval out of two (20 cm-1 sampling), 40 Gauss
angles, scalar. SZA 30 and 50.

    python ch4_plume_test.py check
    runjob -m 8G -n ch4-plume -- python ch4_plume_test.py run [nproc]
    python ch4_plume_test.py assemble
    python ch4_plume_test.py analyze    # relative change of the TOA reflectance, off glint and in the glint,
                                        # per wavelength and for S2 B11 / B12 (box responses)
"""
import os
import sys

import numpy as np
import xarray as xr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sos_parts as sp  # noqa: E402
import gas_profile as gp  # noqa: E402

BASE = "/data/vrtc/xlut/ch4_plume"
WORK, CACHE, PROF = (os.path.join(BASE, d) for d in ("parts", "cache", "profiles"))
OUT = os.path.join(BASE, "ch4_plume_test.nc")

PPMM = [0, 500, 1000, 2000, 5000, 10000]
PLUME = (0.0, 0.5)                               # km, levels with the full enhancement
NU = np.concatenate([np.arange(4085.0, 4762.0, 20.0), np.arange(5885.0, 6410.0, 20.0)])  # cm-1
WLS = sorted(round(float(1e4 / n), 6) for n in NU)
MODEL = "MACL"
PSURF = 1013.0
GRID = {"aot550": [0.05, 0.2], "-SURF.Glitter.Wind": [2.0, 7.0], "-ANG.Thetas": [30.0, 50.0]}
FIXED = {"-ANG.Rad.NbGauss": 40, "-ANG.Aer.NbGauss": 40, "-SOS.View.Dphi": 5, "-SOS.IGmax": 500,
         "-SOS.Ipolar": 0, "-AP.Psurf": PSURF, "-AP.HR": 8.0, "-AP.AerProfile.Type": 1, "-AP.AerHS.HA": 2.0,
         "-AP.AbsProfile.Type": 0, "-AP.SpectralResol": 10, "-SOS.AbsModeCKD": 1,
         "-SURF.Type": 1, "-SURF.Alb": 0.0, "-SOS.DirectSurf": 1}


def ppm_m(prof, base):
    """Path enhancement (ppm m) of prof over base: layer means of the mixing ratio times thickness."""
    d = prof["CH4"] - base["CH4"]
    return float(np.sum(0.5 * (d[:-1] + d[1:]) * np.diff(base["alt"]) * 1e3))


def profiles():
    os.makedirs(PROF, exist_ok=True)
    base = gp.regrid(gp.us62(), gp.near_surface_grid())
    unit = ppm_m(gp.add_layer(base, "CH4", 1.0, *PLUME), base)
    out = {}
    for e in PPMM:
        p = gp.add_layer(base, "CH4", e / unit, *PLUME) if e else base
        out[e] = (gp.write(p, os.path.join(PROF, f"ch4_{e:05d}ppmm.txt")), ppm_m(p, base),
                  gp.column(p, "CH4") - gp.column(base, "CH4"))
    return out


def params(ppmm, wl):
    par = dict(FIXED)
    par.update(sp.aerosol(MODEL, wl))
    par.update({"-SOS_Main.Wa": wl, "-AP.MOT": sp.rayleigh_ot(wl, PSURF), "-SURF.Ind": sp.dh.water_index(wl),
                "-AP.AbsProfile.UserFile": os.path.join(PROF, f"ch4_{ppmm:05d}ppmm.txt")})
    return par


def part_file(ppmm, wl):
    return os.path.join(WORK, f"ch4_{ppmm:05d}_wl{wl:.6f}.nc")


def tasks():
    return [(e, w) for e in PPMM for w in WLS]


def make_part(ppmm, wl):
    grid = {"-AER.AOTref": np.array(GRID["aot550"]) * sp.aot_ratio(MODEL, wl),
            "-SURF.Glitter.Wind": GRID["-SURF.Glitter.Wind"], "-ANG.Thetas": GRID["-ANG.Thetas"]}
    return lambda n: sp.lut(grid, params(ppmm, wl), part_file(ppmm, wl), {"ppmm": ppmm, "wl": wl},
                            rename={"aot_ref": "aot550"}, coords={"aot550": GRID["aot550"]}, nproc=n,
                            cache=CACHE)


def check():
    os.makedirs(CACHE, exist_ok=True)
    for e, (f, pm, col) in profiles().items():
        print(f"{e:6d} ppm m: profile {pm:8.1f} ppm m, column +{col:.3e} molec cm-2  {f}")
    wl = WLS[int(np.argmin(np.abs(np.array(WLS) - 2.30)))]
    for e in (0, 1000, 10000):
        par = params(e, wl)
        par.update({"-AER.AOTref": 0.05 * sp.aot_ratio(MODEL, wl), "-SURF.Glitter.Wind": 2.0,
                    "-ANG.Thetas": 30.0})
        sp.timed_run(par, f"{wl * 1e3:.1f} nm {e:6d} ppm m")
    print(f"{len(WLS)} wavelengths {WLS[0] * 1e3:.1f}-{WLS[-1] * 1e3:.1f} nm")


def run(nproc):
    for d in (WORK, CACHE):
        os.makedirs(d, exist_ok=True)
    profiles()
    todo = [t for t in tasks() if not os.path.exists(part_file(*t))]
    n_runs = int(np.prod([len(v) for v in GRID.values()]))
    sp.run([(t, make_part(*t)) for t in todo], nproc, n_runs, "ch4_plume_test")


def assemble():
    prof = profiles()
    sp.assemble([part_file(*t) for t in tasks()], OUT, {
        "title": "SOS-ABS: CH4 plume (0-0.5 km) over water in the SWIR", "settings": str(FIXED),
        "aerosol": MODEL})
    ds = xr.open_dataset(OUT).load()
    ds["dch4_column"] = ("ppmm", [prof[e][2] for e in ds.ppmm.values], {"units": "molec cm-2"})
    sza = ds.sza if "sza" in ds else ds.thetas
    ds["rho_toa"] = ds.I_up / np.cos(np.radians(sza))
    sp.sosabs.write_netcdf(ds, OUT)


def analyze():
    ds = xr.open_dataset(OUT)
    sza = "sza" if "sza" in ds.dims else "thetas"
    wind = [d for d in ds.dims if "wind" in d.lower()][0]
    out = []
    for s in ds[sza].values:
        r = ds.rho_toa.sel({sza: s})
        off = r.sel(vza=0.0, method="nearest").isel(azi=0)
        glint = r.sel(vza=s, method="nearest")
        glint = glint.isel(azi=int(glint.sel(ppmm=0).isel(wl=0, aot550=0).sel({wind: 2.0}).argmax("azi")))
        for name, x in (("off-glint (nadir)", off), ("glint (specular)", glint)):
            rel = 100 * (x / x.sel(ppmm=0) - 1)
            wl = ds.wl.values
            b11 = (wl > 1.565) & (wl < 1.655)
            b12 = (wl > 2.100) & (wl < 2.280)
            for e in PPMM[1:]:
                for a in GRID["aot550"]:
                    y = rel.sel(ppmm=e, aot550=a, **{wind: 2.0})
                    xs = x.sel(aot550=a, **{wind: 2.0})
                    out.append({"sza": s, "geometry": name, "ppmm": e, "aot550": a,
                                "rho_2300": float(xs.sel(ppmm=0).sel(wl=2.30, method="nearest")),
                                "max_rel_%": float(y.min()), "wl_max": float(y.wl[int(y.argmin())]) * 1e3,
                                "B11_%": float(100 * (xs.sel(ppmm=e)[b11].mean() / xs.sel(ppmm=0)[b11].mean() - 1)),
                                "B12_%": float(100 * (xs.sel(ppmm=e)[b12].mean() / xs.sel(ppmm=0)[b12].mean() - 1))})
    import pandas as pd
    pd.set_option("display.width", 200)
    df = pd.DataFrame(out)
    df.to_csv(os.path.join(BASE, "ch4_plume_signal.csv"), index=False)
    print(df.round(4).to_string(index=False))


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "check"
    {"check": check, "assemble": assemble, "analyze": analyze}.get(cmd, lambda: None)()
    if cmd == "run":
        run(int(sys.argv[2]) if len(sys.argv) > 2 else 12)
