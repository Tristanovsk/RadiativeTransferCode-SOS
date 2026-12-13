"""Sensitivity of the TOA reflectance and of the aerosol correction to the shape of desert dust particles.

The OPAC DESE files of the GRS / hGRS tables (MOPSMAP, mopsmap_tbx) treat the mineral components (MINM, MIAM,
MICM) as spheroids with the aspect-ratio distribution of Kandler et al. (2009, Saharan dust); WASO stays
spherical. Here DESE (RH 70) is recomputed with MOPSMAP for three shapes of the mineral components:

    kandler   spheroids, Kandler distribution (as the tables; recomputed here as a check of the pipeline)
    dubovik   spheroids, Dubovik et al. (2006) distribution (AERONET retrievals)
    sphere    spheres (Mie)

then run in SOS-ABS with the set-up of dust_height_test.py (exp(-z/2), black rough sea, no gas, 60 Gauss
angles, polarisation): 8 wavelengths 400-2200 nm, AOT550 0/0.02/0.05/0.1/0.3/0.6, SZA 20/40/60. The AOT550
nodes 0.02 and 0.05 (parts *_low.nc), then 0 (*_zero.nc, Rayleigh only, the same for all shapes), were added
so that the AOT fitted on the kandler table is not clamped at the lowest node.

    python dust_shape_test.py mie       # MOPSMAP scattering matrices -> SCATMAT/ascii (SOS-ABS format)
    python dust_shape_test.py check     # file check against the table files, one run per shape
    runjob -m 8G -n dust-shape -- python dust_shape_test.py run [nproc]
    python dust_shape_test.py assemble
    python dust_shape_test.py analyze   # TOA differences and rho_w errors (AOT fitted at 865 or 2200 nm
                                        # with the kandler table) when the truth is dubovik or sphere
"""
import os
import sys

import numpy as np
import xarray as xr

os.environ.setdefault("MOPSMAP_DIR", "/data/vrtc/aerosol/mopsmap")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, "/DATA/git/vrtc/mopsmap_tbx")
import sos_parts as sp  # noqa: E402

BASE = "/data/vrtc/xlut/dust_shape"
WORK, CACHE, SCATMAT = (os.path.join(BASE, d) for d in ("parts", "cache", "scatmat"))
OUT = os.path.join(BASE, "dust_shape_test.nc")

TYPE, RH = "DESE", 70
SHAPES = ["kandler", "dubovik", "sphere"]
WLS = [0.40, 0.45, 0.50, 0.55, 0.65, 0.85, 1.60, 2.20]
# AOT550 nodes, one group of parts per set (the first set was run first; the low nodes were added after)
AOT_GROUPS = {"": [0.1, 0.3, 0.6], "_low": [0.02, 0.05], "_zero": [0.0]}
AOT550 = sorted(a for g in AOT_GROUPS.values() for a in g)
SZA = [20.0, 40.0, 60.0]
FIXED = {**sp.dh.FIXED, **sp.dh.PROFILES["exp2"]}


def ascii_dir(shape):
    return os.path.join(SCATMAT, shape, "ascii")


def mie():
    """MOPSMAP runs of DESE for each shape (mineral components only change), written as SOS-ABS files."""
    from mopsmap_tbx.opac_mopsmap import MOPSMAP_DATA, MOPSMAP_EXE, input_info, load_components, load_types
    comps, types = load_components(), load_types()
    opac = types.loc[TYPE]
    rh_num = RH / 100
    for shape in SHAPES:
        os.makedirs(ascii_dir(shape), exist_ok=True)
        prefix = os.path.join(SCATMAT, shape, f"{TYPE}_rh{RH}")
        if not os.path.exists(prefix + ".scattering_matrix"):
            # netcdf output of this MOPSMAP build crashes (segfault with the current libnetcdf): ASCII output
            info = input_info(output_file="unused.nc", dataroot=MOPSMAP_DATA)
            norm = np.sum(opac.iloc[1:])
            text, imode = "", 0
            for comp, ni in opac.iloc[1:].items():
                if ni == 0:
                    continue
                imode += 1
                c = comps.loc[comp]
                growth = (1 + c["kappa"] * rh_num / (1 - rh_num)) ** (1 / 3)
                rmax = c["rmax"]
                if 2 * np.pi * rmax / 0.35 * growth > 1010:   # MOPSMAP size-parameter limit, as opac_gen (wl_min 0.35)
                    rmax = 1010 * 0.35 / (2 * np.pi * growth)
                if c["shape"] == "sphere" or shape == "sphere":
                    shp = "sphere"
                else:
                    shp = f'spheroid distr_file "{os.path.join(MOPSMAP_DATA, "ar_" + shape)}"'
                text += info.write_mode(imode, c.rmed_N, c.sigma, Nparticle=ni / norm, r_max=rmax,
                                        refra_file=c.refrac_index_file, shape=shp, kappa=c["kappa"])
            text += info.write_info(wavelength="list " + " ".join(f"{w:.3f}" for w in WLS), rel_humidity=RH)
            text = text.replace('output netcdf "unused.nc" reff\n', "")
            # an absolute path in ascii_file writes nothing: run in the output directory with a relative name
            text += (f"output integrated\noutput scattering_matrix\noutput digits 15\n"
                     f"output ascii_file {os.path.basename(prefix)}\n")
            with open(prefix + ".inp", "w") as fh:
                fh.write(text)
            import subprocess
            log = subprocess.run([MOPSMAP_EXE, os.path.basename(prefix) + ".inp"], cwd=os.path.dirname(prefix),
                                 capture_output=True, text=True).stdout
            if "rror" in log or not os.path.exists(prefix + ".scattering_matrix"):
                raise RuntimeError(f"MOPSMAP {shape}: {log[-2000:]}")
        write_ascii(prefix, shape)


def write_ascii(prefix, shape):
    """SOS-ABS external aerosol files, same format as mopsmap_tbx/opac_osoaa_ascii.py: Cext, Csca, then
    angle, F11 (normalised: 1/2 int F11 sin = 1), -F12/F11, F22/F11, F33/F11, angles increasing.
    MOPSMAP ASCII columns: integrated: wl, ext, ssa, g, ...; scattering_matrix: wl, angle, a1 (F11), a2 (F22),
    a3 (F33), a4 (F44), b1 (F12), b2 (F34)."""
    integ = np.atleast_2d(np.genfromtxt(prefix + ".integrated"))
    sm = np.loadtxt(prefix + ".scattering_matrix")
    for row in integ:
        wl, ext, ssa = row[0], row[1], row[2]
        m = sm[np.isclose(sm[:, 0], wl)]
        ang, a1, a2, a3, b1 = m[:, 1], m[:, 2], m[:, 3], m[:, 4], m[:, 6]
        th = np.radians(ang)
        a1n = a1 / (0.5 * np.trapezoid(a1 * np.sin(th), th))
        f = os.path.join(ascii_dir(shape), f"scat_mat_opac_{TYPE}_rh{RH}_wl{wl * 1000:.1f}.csv")
        with open(f, "w") as fp:
            fp.write(f"Cext : {ext:12.6e}\nCsca : {ssa * ext:12.6e}\nNb angles : {len(ang)}\n")
            fp.write("angle s11 minus_s12 s22 s33\n")
            for k in range(len(ang)):
                fp.write(f"{ang[k]:.8e} {a1n[k]:.8e} {-b1[k] / a1[k]:.8e} {a2[k] / a1[k]:.8e} {a3[k] / a1[k]:.8e}\n")


def read_file(f):
    with open(f) as fh:
        cext = float(fh.readline().split(":")[1])
        csca = float(fh.readline().split(":")[1])
    m = np.loadtxt(f, skiprows=4)
    g = 0.5 * np.trapezoid(m[:, 1] * np.cos(np.radians(m[:, 0])) * np.sin(np.radians(m[:, 0])),
                           np.radians(m[:, 0])) / (0.5 * np.trapezoid(m[:, 1] * np.sin(np.radians(m[:, 0])),
                                                                      np.radians(m[:, 0])))
    return cext, csca / cext, g, m


def params(shape, wl):
    par = dict(FIXED)
    f = os.path.join(ascii_dir(shape), f"scat_mat_opac_{TYPE}_rh{RH}_wl{wl * 1000:.1f}.csv")
    par.update({"-SOS_Main.Wa": wl, "-AER.ExtData": f, "-AER.Waref": wl, "-AP.MOT": sp.dh.rayleigh_ot(wl),
                "-SURF.Ind": sp.dh.water_index(wl)})
    return par


def aot_ratio(shape, wl):
    c = lambda w: read_file(os.path.join(ascii_dir(shape), f"scat_mat_opac_{TYPE}_rh{RH}_wl{w * 1000:.1f}.csv"))[0]
    return c(wl) / c(0.55)


def part_file(shape, wl, group=""):
    return os.path.join(WORK, f"{shape}_wl{wl:.2f}{group}.nc")


def tasks():
    return [(s, w, g) for g in AOT_GROUPS for s in SHAPES for w in WLS]


def make_part(shape, wl, group):
    aots = AOT_GROUPS[group]
    grid = {"-AER.AOTref": np.array(aots) * aot_ratio(shape, wl), "-ANG.Thetas": SZA}
    return lambda n: sp.lut(grid, params(shape, wl), part_file(shape, wl, group), {"shape": shape, "wl": wl},
                            rename={"aot_ref": "aot550"}, coords={"aot550": aots}, nproc=n, cache=CACHE)


def check():
    os.makedirs(CACHE, exist_ok=True)
    print("wl     shape     Cext/Cext550  ssa     g       F11(180)/F11(120)   [table file: Cext ratio, ssa, g]")
    for wl in WLS:
        t = read_file(sp.dh.opac_file(TYPE, wl))
        t550 = read_file(sp.dh.opac_file(TYPE, 0.55))
        for s in SHAPES:
            c, w, g, m = read_file(os.path.join(ascii_dir(s), f"scat_mat_opac_{TYPE}_rh{RH}_wl{wl * 1000:.1f}.csv"))
            back = m[np.argmin(np.abs(m[:, 0] - 180)), 1] / m[np.argmin(np.abs(m[:, 0] - 120)), 1]
            ref = f"  [{t[0] / t550[0]:.4f} {t[1]:.4f} {t[2]:.4f}]" if s == "kandler" else ""
            print(f"{wl:.2f}  {s:8s}  {aot_ratio(s, wl):.4f}        {w:.4f}  {g:.4f}  {back:.3f}{ref}")
    for s in SHAPES:
        par = params(s, 0.45)
        par.update({"-AER.AOTref": 0.3 * aot_ratio(s, 0.45), "-ANG.Thetas": 40.0})
        sp.timed_run(par, f"450 nm AOT550 0.3 SZA 40 {s:8s}")


def run(nproc):
    for d in (WORK, CACHE):
        os.makedirs(d, exist_ok=True)
    todo = [t for t in tasks() if not os.path.exists(part_file(*t))]
    sp.run([(t, make_part(*t)) for t in todo], nproc, len(AOT_GROUPS[todo[0][2]]) * len(SZA) if todo else 0,
           "dust_shape_test")


def assemble():
    sp.assemble([part_file(*t) for t in tasks()], OUT, {
        "title": "SOS-ABS: sensitivity to the shape of desert dust (OPAC DESE, MOPSMAP)",
        "settings": str(FIXED), "shapes": "; ".join(SHAPES)}, str_coords=("shape",))
    ds = sp.reload(OUT)
    sza = ds.sza if "sza" in ds else ds.thetas
    ds["rho_toa"] = ds.I_up / np.cos(np.radians(sza))
    sp.sosabs.write_netcdf(ds, OUT)


def analyze(vza=30.0, azi=90.0):
    ds = xr.open_dataset(OUT)
    sza = "sza" if "sza" in ds.dims else "thetas"
    r = ds.rho_toa.sel(vza=vza, method="nearest").sel(azi=azi, method="nearest")
    rel = 100 * (r / r.sel(shape="kandler") - 1)
    import pandas as pd
    pd.set_option("display.width", 200)
    for s in ("dubovik", "sphere"):
        t = rel.sel(shape=s, **{sza: 40.0}).to_pandas()
        t.columns = [f"{w * 1e3:.0f}" for w in t.columns]
        print(f"\nTOA reflectance {s} vs kandler (%), SZA 40, VZA {vza:.0f} / azi {azi:.0f}")
        print(t.round(2).to_string())
    aots = np.array(AOT550)
    for wl_fit in (0.85, 2.20):
        print(f"\nrho_w error (x1e-3) with the AOT fitted at {wl_fit * 1e3:.0f} nm on the kandler table, SZA 40")
        for s in ("dubovik", "sphere"):
            for a in AOT550:
                x = r.sel(shape=s, aot550=a, **{sza: 40.0})
                ref = r.sel(shape="kandler", **{sza: 40.0})
                a_fit = np.interp(float(x.sel(wl=wl_fit)), ref.sel(wl=wl_fit).values, aots)
                e = [1e3 * (float(x.sel(wl=w)) - np.interp(a_fit, aots, ref.sel(wl=w).values)) for w in WLS[:5]]
                print(f"  {s:8s} AOT550 {a:.2f}: fitted {a_fit:.3f}; " +
                      " ".join(f"{w * 1e3:.0f}: {v:+.2f}" for w, v in zip(WLS[:5], e)))


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "check"
    {"mie": mie, "check": check, "assemble": assemble, "analyze": analyze}.get(cmd, lambda: None)()
    if cmd == "run":
        run(int(sys.argv[2]) if len(sys.argv) > 2 else 9)
