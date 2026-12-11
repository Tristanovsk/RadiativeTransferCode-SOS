"""Sensitivity of the TOA radiance to the height of the aerosol layer (elevated dust).

Same atmosphere and aerosols as the GRS / hGRS TOA LUT (toa_lut_opac_wind_v3, OSOAA runs of
/data/vrtc/lut/atmo_full) and the SOS-ABS tutorial opac_aerosol_luts.ipynb: OPAC models (MOPSMAP
scattering matrices, RH 70 %), molecules MOT(P = 1015.2 hPa) exp(-z/8), no gas, rough sea with a
black ocean, diffuse field only (-SOS.DirectSurf 0), 60 Gauss angles, no truncation.

Only the vertical distribution of the aerosols changes, at the same AOT(550):
    exp2    exp(-z/2 km): the profile of the GRS LUT (reference)
    bl0-2   homogeneous layer 0-2 km (boundary layer)
    el3-5   homogeneous layer 3-5 km (elevated dust, ATLID / HARP2 2026: mostly 3-5 km)
Layers use -AP.AerProfile.Type 2 (aerosols mixed with molecules between Zmin and Zmax).

Models (fine / coarse x absorbing / weakly absorbing):
    DESE  desert, coarse, absorbing in the blue (ssa 0.80 at 400 nm, 0.91 at 600 nm)
    MACL  maritime clean, coarse, non-absorbing (ssa 0.995)
    URBA  urban, fine, strongly absorbing (ssa 0.75)
    WASO  water soluble, fine, weakly absorbing (ssa 0.97)

    python dust_height_test.py check                 # one run: timing and profile check
    runjob -m 12G -n dust-height -- python dust_height_test.py run [nproc]
    python dust_height_test.py assemble              # -> OUT (one file)
    python dust_height_test.py figures               # figures and tables of the docs page
                                                     # (docs/source/tutorials/aerosol_height.md)
"""
import os
import sys
import time

import numpy as np
import xarray as xr

ROOT = os.environ.setdefault("SOS_ABS_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
sys.path.insert(0, os.path.join(ROOT, "python"))
import sosabs  # noqa: E402

MOPSMAP_DIR = "/DATA/git/vrtc/mopsmap_tbx/scatmat/ascii"
BODHAINE = "/DATA/VRTC/OSOAA_profile/exe/src/rayleigh_bodhaine.txt"
WORK = "/data/vrtc/xlut/dust_height/parts"
CACHE = "/data/vrtc/xlut/dust_height/cache"
OUT = "/data/vrtc/xlut/dust_height/dust_height_test.nc"

PRESSURE, RH, WIND = 1015.2, 70, 2.0
MODELS = ["DESE", "MACL", "URBA", "WASO"]
PROFILES = {
    "exp2": {"-AP.AerProfile.Type": 1, "-AP.AerHS.HA": 2.0},
    "bl0-2": {"-AP.AerProfile.Type": 2, "-AP.AerLayer.Zmin": 0.0, "-AP.AerLayer.Zmax": 2.0},
    "el3-5": {"-AP.AerProfile.Type": 2, "-AP.AerLayer.Zmin": 3.0, "-AP.AerLayer.Zmax": 5.0},
}
WLS = [0.40, 0.45, 0.50, 0.55, 0.65, 0.85]
AOT550 = [0.1, 0.3, 0.6, 1.0]
SZA = [20.0, 40.0, 60.0]

FIXED = {
    "-ANG.Rad.NbGauss": 60, "-ANG.Aer.NbGauss": 60, "-SOS.View.Dphi": 5,
    "-SOS.IGmax": 500, "-SOS.Ipolar": 1,
    "-AP.Psurf": PRESSURE, "-AP.HR": 8.0, "-AP.AbsProfile.Type": 7,
    "-AER.Model": 4, "-AER.Tronca": 0,
    "-SURF.Type": 1, "-SURF.Alb": 0.0, "-SURF.Glitter.Wind": WIND,
    "-SOS.DirectSurf": 0,
}

_ray = np.loadtxt(BODHAINE, comments=("/", "!"))


def rayleigh_ot(wl):
    """Rayleigh optical thickness at wl (um), table of OSOAA (Bodhaine et al. 1999), at PRESSURE."""
    return float(np.interp(wl * 1e3, _ray[:, 0], _ray[:, 1])) * PRESSURE / 1013.25


def water_index(wl):
    """Sea water refractive index of the tutorial (Harmel et al. 2018 composite, 15 C, 33 PSU)."""
    sys.path.insert(0, "/DATA/VRTC/OSOAA_profile/exe/src/water_refractive_index")
    import auxdata
    return float(auxdata.water_refractive_index().n_harmel(np.array([wl * 1e3]), 15.0, 33.0)[0])


def opac_file(model, wl):
    return os.path.join(MOPSMAP_DIR, f"scat_mat_opac_{model}_rh{RH}_wl{wl * 1e3:.1f}.csv")


def cext(model, wl):
    with open(opac_file(model, wl)) as f:
        return float(f.readline().split(":")[1])


def ssa(model, wl):
    with open(opac_file(model, wl)) as f:
        c_ext = float(f.readline().split(":")[1])
        c_sca = float(f.readline().split(":")[1])
    return c_sca / c_ext


def params(model, prof, wl):
    par = dict(FIXED)
    par.update(PROFILES[prof])
    par.update({"-SOS_Main.Wa": wl, "-AER.ExtData": opac_file(model, wl), "-AER.Waref": wl,
                "-AP.MOT": rayleigh_ot(wl), "-SURF.Ind": water_index(wl)})
    return par


def part_file(model, prof, wl):
    return os.path.join(WORK, f"{model}_{prof}_wl{wl:.2f}.nc")


def task(args):
    """LUT (aot550 x sza) for one model, profile and wavelength."""
    model, prof, wl, n_workers = args
    out = part_file(model, prof, wl)
    if os.path.exists(out):
        return out
    ratio = cext(model, wl) / cext(model, 0.55)
    grid = {"-AER.AOTref": np.array(AOT550) * ratio, "-ANG.Thetas": SZA}
    lut = sosabs.build_lut(grid, params(model, prof, wl), n_workers=n_workers, cache_dir=CACHE, verbose=False)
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
    for prof in PROFILES:
        par = params("DESE", prof, 0.45)
        par.update({"-AER.AOTref": 0.5 * cext("DESE", 0.45) / cext("DESE", 0.55), "-ANG.Thetas": 40.0})
        t = time.time()
        ds = sosabs.run(par)
        rho = float(ds.I_up.sel(vza=0, method="nearest").isel(azi=0)) / np.cos(np.radians(40))
        print(f"DESE 450 nm AOT550 0.5 SZA 40 {prof:6s}: rho_toa(nadir) {rho:.5f}  ({time.time() - t:.1f} s)")


def run(nproc):
    os.makedirs(WORK, exist_ok=True)
    os.makedirs(CACHE, exist_ok=True)
    todo = [t for t in tasks() if not os.path.exists(part_file(*t))]
    print(f"{time.strftime('%F %T')} {len(todo)} / {len(tasks())} parts to run, {nproc} runs in parallel",
          flush=True)
    for i, t in enumerate(todo, 1):
        t0 = time.time()
        task((*t, nproc))
        print(f"{time.strftime('%F %T')} [{i}/{len(todo)}] {t} {time.time() - t0:.0f} s", flush=True)


def assemble():
    ds = xr.combine_by_coords([xr.open_dataset(part_file(*t)) for t in tasks()], combine_attrs="drop")
    ds["ssa"] = (("model", "wl"), np.array([[ssa(m, w) for w in WLS] for m in MODELS]),
                 {"long_name": "aerosol single scattering albedo (MOPSMAP OPAC, RH 70 %)"})
    ds["aot"] = (("model", "wl", "aot550"),
                 np.array([[[a * cext(m, w) / cext(m, 0.55) for a in AOT550] for w in WLS] for m in MODELS]),
                 {"long_name": "aerosol optical thickness at wl"})
    ds["rho_toa"] = ds.I_up / np.cos(np.radians(ds.sza if "sza" in ds else ds.thetas))
    ds.attrs.update(
        title="SOS-ABS: sensitivity of the TOA radiance to the aerosol vertical profile",
        profiles="; ".join(f"{k}: {v}" for k, v in PROFILES.items()),
        settings="as GRS toa_lut_opac_wind_v3 / tutorial opac_aerosol_luts: " + str(FIXED),
        aerosols=f"OPAC models, MOPSMAP files {MOPSMAP_DIR}, RH {RH} %",
        history=f"created {time.strftime('%F %T')} by python/tools/dust_height_test.py")
    sosabs.write_netcdf(ds, OUT)
    print(OUT)


# ---------------------------------------------------------------------------
# Figures and tables of docs/source/tutorials/aerosol_height.md
# ---------------------------------------------------------------------------
FIG_DIR = os.path.join(ROOT, "docs", "source", "tutorials", "figures")
COLORS = {"exp2": "#555555", "bl0-2": "#257de0", "el3-5": "#f47230"}   # reference grey, then slots 1-2
LABELS = {"exp2": "exp(-z/2 km) (GRS LUT)", "bl0-2": "layer 0-2 km", "el3-5": "layer 3-5 km"}
NAMES = {"DESE": "DESE: desert (coarse, absorbing)", "MACL": "MACL: maritime clean (coarse, non-absorbing)",
         "URBA": "URBA: urban (fine, strongly absorbing)", "WASO": "WASO: water soluble (fine, weakly absorbing)"}
GEOM = dict(vza=30.0, azi=90.0)        # side view, away from the glint


def rho_view(ds, vza=GEOM["vza"], azi=GEOM["azi"]):
    return ds.rho_toa.sel(vza=vza, method="nearest").sel(azi=azi)


def rho_w_error(ds, model, prof, sza, wl, vza=GEOM["vza"], azi=GEOM["azi"], wl_fit=0.85):
    """Error on rho_w = pi Rrs when the AOT is fitted at wl_fit with the exp2 table (black ocean):
    TOA reflectance of the true profile minus the path reflectance predicted by exp2, for each AOT550."""
    x = rho_view(ds, vza, azi).sel(model=model, sza=sza)
    ref = x.sel(profile="exp2")
    aots = ds.aot550.values
    out = []
    for a in aots:
        a_fit = np.interp(float(x.sel(profile=prof, aot550=a, wl=wl_fit)), ref.sel(wl=wl_fit).values, aots)
        out.append(float(x.sel(profile=prof, aot550=a, wl=wl)) - np.interp(a_fit, aots, ref.sel(wl=wl).values))
    return np.array(out)


def _style(ax):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.grid(True, color="#e6e6e6", lw=0.6)
    ax.set_axisbelow(True)


def figures():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 10.5, "axes.titlesize": 10.5, "lines.linewidth": 2})
    ds = xr.open_dataset(OUT)
    wl_nm = ds.wl.values * 1e3
    os.makedirs(FIG_DIR, exist_ok=True)

    # 1. profiles and single scattering albedo
    fig, (a0, a1) = plt.subplots(1, 2, figsize=(10, 3.8), gridspec_kw={"width_ratios": [1, 1.4]})
    z = np.linspace(0, 8, 801)
    ext = {"exp2": np.exp(-z / 2) / 2, "bl0-2": np.where(z <= 2, 1 / 2, 0), "el3-5": np.where((z >= 3) & (z <= 5), 1 / 2, 0)}
    for p, e in ext.items():
        a0.plot(e, z, color=COLORS[p], label=LABELS[p])
    a0.set(xlabel="aerosol extinction / AOT (km$^{-1}$)", ylabel="altitude (km)", ylim=(0, 8), xlim=(0, 0.6))
    a0.legend(frameon=False, loc="upper right")
    a0.set_title("(a) vertical profiles, same AOT", loc="left")
    dy = {"WASO": 5, "DESE": -5}             # end labels of WASO and DESE would overlap at 850 nm
    for m in MODELS:
        a1.plot(wl_nm, ds.ssa.sel(model=m), color="#555555", marker="o", ms=4)
        a1.annotate(m, (wl_nm[-1], float(ds.ssa.sel(model=m, wl=WLS[-1]))), xytext=(6, dy.get(m, 0)),
                    textcoords="offset points", va="center", color="#333333")
    a1.set(xlabel="wavelength (nm)", ylabel="single scattering albedo", xlim=(390, 900))
    a1.set_title("(b) OPAC models (MOPSMAP, RH 70 %)", loc="left")
    for ax in (a0, a1):
        _style(ax)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "aerosol_height_setup.png"), dpi=150)
    plt.close(fig)

    # 2. relative TOA difference versus wavelength, one panel per model
    r = rho_view(ds)
    rel = 100 * (r / r.sel(profile="exp2") - 1)
    fig, axs = plt.subplots(1, 4, figsize=(14, 3.8), sharey=True)
    for ax, m in zip(axs, MODELS):
        ax.axhline(0, color="#999999", lw=1)
        for p in ("bl0-2", "el3-5"):
            for a, ls in ((1.0, "-"), (0.3, "--")):
                y = rel.sel(model=m, profile=p, aot550=a, sza=40.0)
                ax.plot(wl_nm, y, color=COLORS[p], ls=ls, marker="o", ms=4,
                        label=f"{LABELS[p]}, AOT {a:g}")
        ax.set_title(NAMES[m], loc="left", fontsize=9.5)
        ax.set_xlabel("wavelength (nm)")
        _style(ax)
    axs[0].set_ylabel("TOA reflectance vs exp(-z/2) (%)")
    handles, labels = axs[0].get_legend_handles_labels()
    fig.legend(handles, labels, frameon=False, ncol=4, loc="upper center", bbox_to_anchor=(0.5, 1.0))
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    fig.savefig(os.path.join(FIG_DIR, "aerosol_height_toa.png"), dpi=150)
    plt.close(fig)

    # 3. error on rho_w at 400 and 450 nm versus AOT (AOT fitted at 850 nm with exp2)
    fig, axs = plt.subplots(1, 4, figsize=(14, 3.8), sharey=True)
    for ax, m in zip(axs, MODELS):
        ax.axhline(0, color="#999999", lw=1)
        for p in ("bl0-2", "el3-5"):
            for wl, ls in ((0.40, "-"), (0.45, "--")):
                ax.plot(ds.aot550, 1e3 * rho_w_error(ds, m, p, 40.0, wl), color=COLORS[p], ls=ls,
                        marker="o", ms=4, label=f"{LABELS[p]}, {wl * 1e3:.0f} nm")
        ax.set_title(NAMES[m], loc="left", fontsize=9.5)
        ax.set_xlabel("AOT(550)")
        _style(ax)
    axs[0].set_ylabel(r"error on $\rho_w$ ($\times 10^{-3}$)")
    handles, labels = axs[0].get_legend_handles_labels()
    fig.legend(handles, labels, frameon=False, ncol=4, loc="upper center", bbox_to_anchor=(0.5, 1.0))
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    fig.savefig(os.path.join(FIG_DIR, "aerosol_height_rhow.png"), dpi=150)
    plt.close(fig)

    # tables of the page (markdown)
    print("TOA table (SZA 40, VZA 30, azi 90): relative % at 400 nm and 850 nm, AOT 0.3 / 1.0")
    for m in MODELS:
        cells = []
        for p in ("bl0-2", "el3-5"):
            for w in (0.40, 0.85):
                v = [float(rel.sel(model=m, profile=p, aot550=a, sza=40.0, wl=w)) for a in (0.3, 1.0)]
                cells.append(f"{v[0]:+.1f} / {v[1]:+.1f}")
        print(f"| {m} | {float(ds.ssa.sel(model=m, wl=0.45)):.2f} | " + " | ".join(cells) + " |")
    print("rho_w error x1e3 at 400 / 450 nm, layer 3-5 km, AOT 0.1 and 0.3")
    for m in ("DESE", "URBA"):
        for sza in SZA:
            for vza, azi in ((0.0, 0.0), (30.0, 90.0), (45.0, 135.0)):
                e = {w: 1e3 * rho_w_error(ds, m, "el3-5", sza, w, vza, azi) for w in (0.40, 0.45)}
                i1, i3 = AOT550.index(0.1), AOT550.index(0.3)
                print(f"| {m} | {sza:.0f} | {vza:.0f} / {azi:.0f} | {e[0.40][i1]:+.1f} / {e[0.45][i1]:+.1f}"
                      f" | {e[0.40][i3]:+.1f} / {e[0.45][i3]:+.1f} |")


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "check"
    if cmd == "check":
        check()
    elif cmd == "run":
        run(int(sys.argv[2]) if len(sys.argv) > 2 else 8)
    elif cmd == "assemble":
        assemble()
    elif cmd == "figures":
        figures()
