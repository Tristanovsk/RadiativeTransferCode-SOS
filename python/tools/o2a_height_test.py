"""Depth of the O2-A band versus the height of the aerosol layer (SOS-ABS, CKD gas absorption).

Same atmosphere, aerosols and surface as dust_height_test.py (GRS / hGRS TOA LUT: OPAC models from
MOPSMAP, RH 70 %, MOT(P = 1015.2 hPa) exp(-z/8), rough sea with a black ocean, diffuse field only), plus the
gases of the US standard atmosphere (-AP.AbsProfile.Type 6) with the CKD method at 10 cm-1, fine
absorption/scattering coupling (-SOS.AbsModeCKD 1; mode 2 is 40-70 % too dark in the band centre).

Spectral grid: the centres of the 10 cm-1 CKD intervals from 12905 to 13245 cm-1 (755-775 nm), 35 points.
The aerosol optical properties of the 750 nm MOPSMAP file are used over the whole band (AOT scaled by
Cext(750) / Cext(550)).

Profiles, same AOT(550):
    exp2        exp(-z/2 km), profile of the GRS LUT (reference)
    L0-1 ... L8-9   homogeneous 1 km layers (-AP.AerProfile.Type 2), bottom at 0 to 8 km
Models: DESE (coarse, absorbing), WASO (fine, weakly absorbing). AOT550 0.1, 0.3, 1.0. SZA 40.

    python o2a_height_test.py check                  # timing and profile check
    runjob -m 8G -n o2a-height -- python o2a_height_test.py run [nproc]
    python o2a_height_test.py assemble               # -> OUT
    python o2a_height_test.py analyze                # band averages (OLCI, EnMAP), band depth vs height

Requires the SOS-ABS build with Type 2 + gas (merge of feature/type2-gas); exe backend.
"""
import os
import sys
import time

import numpy as np
import xarray as xr

ROOT = os.environ.setdefault("SOS_ABS_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
sys.path.insert(0, os.path.join(ROOT, "python"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sosabs  # noqa: E402
import dust_height_test as dh  # noqa: E402

BASE = "/data/vrtc/xlut/o2a_height"
WORK = os.path.join(BASE, "parts")
CACHE = os.path.join(BASE, "cache")
OUT = os.path.join(BASE, "o2a_height_test.nc")

MODELS = ["DESE", "WASO"]
PROFILES = {"exp2": {"-AP.AerProfile.Type": 1, "-AP.AerHS.HA": 2.0}}
for _z in range(9):
    PROFILES[f"L{_z}-{_z + 1}"] = {"-AP.AerProfile.Type": 2, "-AP.AerLayer.Zmin": float(_z),
                                   "-AP.AerLayer.Zmax": float(_z + 1)}
NU = np.arange(12905.0, 13246.0, 10.0)          # cm-1, centres of the 10 cm-1 CKD intervals
WLS = [round(float(1e4 / n), 6) for n in NU]           # um
AOT550 = [0.1, 0.3, 1.0]
SZA = [40.0]
WL_AER = 0.75                                    # MOPSMAP file used over the band

GAS = {"-AP.AbsProfile.Type": 6, "-AP.SpectralResol": 10, "-SOS.AbsModeCKD": 1}
FIXED = {**dh.FIXED, **GAS}

# band responses: Gaussian, centre and FWHM (nm)
BANDS = {
    "OLCI_Oa12": (753.75, 7.5), "OLCI_Oa13": (761.25, 2.5), "OLCI_Oa14": (764.375, 3.75),
    "OLCI_Oa15": (767.5, 2.5), "OLCI_Oa16": (778.75, 15.0),
    "EnMAP_756": (756.0, 6.5), "EnMAP_762": (762.0, 6.5), "EnMAP_768": (768.0, 6.5),
}


def params(model, prof, wl):
    par = dict(FIXED)
    par.update(PROFILES[prof])
    par.update({"-SOS_Main.Wa": wl, "-AER.ExtData": dh.opac_file(model, WL_AER), "-AER.Waref": wl,
                "-AP.MOT": dh.rayleigh_ot(wl), "-SURF.Ind": dh.water_index(wl)})
    return par


def aot_ratio(model):
    return dh.cext(model, WL_AER) / dh.cext(model, 0.55)


def part_file(model, prof, wl):
    return os.path.join(WORK, f"{model}_{prof}_wl{wl:.6f}.nc")


def task(args):
    """LUT (aot550 x sza) for one model, profile and wavelength."""
    model, prof, wl, n_workers = args
    out = part_file(model, prof, wl)
    if os.path.exists(out):
        return out
    grid = {"-AER.AOTref": np.array(AOT550) * aot_ratio(model), "-ANG.Thetas": SZA}
    lut = sosabs.build_lut(grid, params(model, prof, wl), n_workers=n_workers, backend="exe",
                           cache_dir=CACHE, verbose=False)
    n_nan = int(np.isnan(lut.I_up).sum())
    if n_nan or lut.attrs.get("n_failed_runs", 0):
        raise RuntimeError(f"{model} {prof} {wl}: {n_nan} NaN, failed runs {lut.attrs.get('failed_runs')}")
    lut = lut.rename(aot_ref="aot550").assign_coords(aot550=AOT550)
    lut = lut.expand_dims(model=[model], profile=[prof], wl=[wl])
    tmp = out + ".part"
    sosabs.write_netcdf(lut, tmp)
    os.replace(tmp, out)
    return out


def tasks():
    return [(m, p, w) for m in MODELS for p in PROFILES for w in WLS]


def check():
    os.makedirs(CACHE, exist_ok=True)
    wl = WLS[int(np.argmin(np.abs(NU - 13145.0)))]     # band centre, 760.7 nm
    for prof in ("exp2", "L0-1", "L4-5", "L8-9"):
        par = params("DESE", prof, wl)
        par.update({"-AER.AOTref": 0.3 * aot_ratio("DESE"), "-ANG.Thetas": 40.0})
        t = time.time()
        ds = sosabs.run(par, backend="exe")
        rho = float(ds.I_up.sel(vza=0, method="nearest").isel(azi=0)) / np.cos(np.radians(40))
        print(f"DESE {wl * 1e3:.2f} nm AOT550 0.3 SZA 40 {prof:5s}: rho_toa(nadir) {rho:.6f} "
              f"({time.time() - t:.1f} s)", flush=True)


def run(nproc):
    """nproc SOS runs at a time: nproc // 3 parts in parallel, 3 runs (AOT550) in each."""
    from concurrent.futures import ThreadPoolExecutor, as_completed
    os.makedirs(WORK, exist_ok=True)
    os.makedirs(CACHE, exist_ok=True)
    todo = [t for t in tasks() if not os.path.exists(part_file(*t))]
    n_runs = len(AOT550) * len(SZA)
    n_parts = max(1, nproc // n_runs)
    print(f"{time.strftime('%F %T')} {len(todo)} / {len(tasks())} parts to run ({n_runs} runs each), "
          f"{n_parts} parts in parallel, SOS root {ROOT}", flush=True)
    t0 = time.time()
    with ThreadPoolExecutor(n_parts) as ex:
        futs = {ex.submit(task, (*t, n_runs)): t for t in todo}
        for i, f in enumerate(as_completed(futs), 1):
            f.result()                      # stops on the first failed part
            print(f"{time.strftime('%F %T')} [{i}/{len(todo)}] {futs[f]} "
                  f"({(time.time() - t0) / i:.0f} s per part)", flush=True)


def assemble():
    ds = xr.combine_by_coords([xr.open_dataset(part_file(*t)) for t in tasks()], combine_attrs="drop")
    for c in ("model", "profile"):
        ds[c] = ds[c].values.astype(str)
        ds[c].encoding = {}
    ds = ds.sel(profile=list(PROFILES))
    ds = ds.assign_coords(wavenumber=("wl", 1e4 / ds.wl.values))
    sza = ds.sza if "sza" in ds else ds.thetas
    ds["rho_toa"] = ds.I_up / np.cos(np.radians(sza))
    ds.attrs.update(
        title="SOS-ABS: O2-A band depth versus height of the aerosol layer",
        profiles="; ".join(f"{k}: {v}" for k, v in PROFILES.items()),
        settings="as dust_height_test.py, with gas: " + str(FIXED),
        aerosols=f"OPAC models, MOPSMAP files {dh.MOPSMAP_DIR}, RH {dh.RH} %, properties at {WL_AER} um",
        history=f"created {time.strftime('%F %T')} by python/tools/o2a_height_test.py")
    sosabs.write_netcdf(ds, OUT)
    print(OUT)


def band_average(ds):
    """Gaussian band responses on the 10 cm-1 grid (each point = one CKD interval, weight dnu = 10 cm-1)."""
    wl_nm = ds.wl.values * 1e3
    out = []
    for b, (c, fwhm) in BANDS.items():
        w = np.exp(-4 * np.log(2) * ((wl_nm - c) / fwhm) ** 2)
        w = xr.DataArray(w / w.sum(), dims="wl", coords={"wl": ds.wl})
        out.append((ds.rho_toa * w).sum("wl").expand_dims(band=[b]))
    return xr.concat(out, "band")


def analyze(vza=0.0, azi=0.0):
    ds = xr.open_dataset(OUT)
    rb = band_average(ds).sel(vza=vza, method="nearest").sel(azi=azi, method="nearest").sel(sza=40.0)
    ratios = {"OLCI Oa13/Oa12": ("OLCI_Oa13", "OLCI_Oa12"), "OLCI Oa14/Oa12": ("OLCI_Oa14", "OLCI_Oa12"),
              "EnMAP 762/756": ("EnMAP_762", "EnMAP_756")}
    rows = []
    for m in MODELS:
        for a in AOT550:
            for p in PROFILES:
                r = {"model": m, "aot550": a, "profile": p}
                for k, (num, den) in ratios.items():
                    r[k] = float(rb.sel(band=num, model=m, aot550=a, profile=p)
                                 / rb.sel(band=den, model=m, aot550=a, profile=p))
                rows.append(r)
    import pandas as pd
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(BASE, "o2a_band_ratios.csv"), index=False)
    pd.set_option("display.width", 200)
    for k in ratios:
        print(f"\n{k} (nadir, SZA 40)")
        print(df.pivot_table(index="profile", columns=["model", "aot550"], values=k, sort=False).round(4)
              .to_string())


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "check"
    if cmd == "check":
        check()
    elif cmd == "run":
        run(int(sys.argv[2]) if len(sys.argv) > 2 else 8)
    elif cmd == "assemble":
        assemble()
    elif cmd == "analyze":
        analyze()
