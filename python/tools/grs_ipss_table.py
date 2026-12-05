"""IPSS factor table on the grid of the GRS / hGRS TOA LUT (toa_lut_opac_wind_v3.nc).

The GRS LUT is made of plane-parallel OSOAA_profile runs (RTxploitation
case_study/aerosol/lut_generator_grs_v2_opac.py, runs in /data/vrtc/lut/atmo_full).
The factor ``I1_spherical / I1_plane`` (Zhai and Hu 2022, Eq. 7a) multiplies the
upward TOA Stokes vector of the LUT (I, Q, U):

    I_ipss = I_lut * factor(model, aot_ref, wl, sza, vza, azi)

It does not depend on the wind (atmosphere above a black surface). Angles are
taken at the ground point (``angles_at="boa"``), as in satellite products.

Atmosphere of each node, as in the OSOAA runs (OSOAA_PROFILE.F): vertical
optical depths from the TOA (300 km) ``MOT exp(-z/8)`` (molecules,
depolarization DPOL.AIR) and ``aot exp(-z/2)`` (aerosols, single scattering
albedo ``ssa`` of the LUT, phase function of the MOPSMAP file given to OSOAA by
-AER.ExtData).

    python grs_ipss_table.py check            # one node: timing, profile check
    runjob -m 8G -n grs-ipss -- python grs_ipss_table.py run [nproc]
    python grs_ipss_table.py assemble         # -> OUT
"""
import glob
import os
import sys
import time

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np
import xarray as xr

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from sosabs import spherical_shell as ss  # noqa: E402

LUT = os.path.expanduser("~/.local/share/grs/lut/toa_lut_opac_wind_v3.nc")
RUNS = "/data/vrtc/lut/atmo_full"
SCATMAT = "/home/harmel/Dropbox/Dropbox/work/git/vrtc/mopsmap_tbx/scatmat/ascii"
WORK = "/data/vrtc/xlut/ipss_grs_parts"
OUT = "/data/vrtc/xlut/ipss_factor_opac_v3.nc"
ZTOA, HR, HA = 300.0, 8.0, 2.0
ZGRID = np.concatenate([np.arange(0.0, 30.0, 0.25), np.arange(30.0, 100.0, 2.0),
                        [100., 120., 150., 200., ZTOA]])[::-1]


def grid():
    lut = xr.open_dataset(LUT)
    g = {k: lut[k].values for k in ("model", "aot_ref", "wl", "sza", "vza", "azi")}
    opt = lut[["aot", "ssa"]].isel(wind=0).load()
    lut.close()
    return g, opt


def molecular(wl):
    """MOT and DPOL.AIR of the OSOAA runs at wl (um)."""
    f = sorted(glob.glob(os.path.join(RUNS, "osoaa_atmo_full_aot0.1_aerCOAV_rh70_*_wl%.3f.nc" % wl)))[0]
    a = xr.open_dataset(f).attrs
    return float(a["AP.MOT"]), float(a["DPOL.AIR"])


def phase(model, wl):
    f = os.path.join(SCATMAT, "scat_mat_opac_%s_wl%.1f.csv" % (model, 1000 * wl))
    a = np.loadtxt(f, skiprows=4)
    return ss.tabulated_p11(a[:, 0], a[:, 1])


def profile(model, wl, aot, ssa):
    mot, depol = molecular(wl)
    d_r = np.diff(mot * np.exp(-ZGRID / HR) - mot * np.exp(-ZTOA / HR))
    sca, ph = {"rayleigh": d_r}, {"rayleigh": ss.rayleigh_p11(depol)}
    d_a = np.zeros_like(d_r)
    if aot > 0:
        d_a = np.diff(aot * np.exp(-ZGRID / HA) - aot * np.exp(-ZTOA / HA))
        sca["aerosol"] = ssa * d_a
        ph["aerosol"] = phase(model, wl)
    return ss.Profile(ZGRID, d_r + d_a, sca, ph)


def factors(prof, g):
    """(sza, vza, azi) float32."""
    out = np.empty((g["sza"].size, g["vza"].size, g["azi"].size), np.float32)
    for i, s in enumerate(g["sza"]):
        out[i] = ss.ipss_factor(prof, float(s), g["vza"], g["azi"], angles_at="boa", base="plane")
    return out


def task(args):
    im, ia = args
    g, opt = grid()
    path = os.path.join(WORK, "f_m%d_a%d.npy" % (im, ia))
    if os.path.exists(path):
        return path
    res = []
    for iw, wl in enumerate(g["wl"]):
        o = opt.isel(model=im, aot_ref=ia, wl=iw)
        res.append(factors(profile(str(g["model"][im]), float(wl), float(o.aot), float(o.ssa)), g))
    np.save(path + ".tmp.npy", np.stack(res))
    os.replace(path + ".tmp.npy", path)
    return path


def tasks():
    g, _ = grid()
    out = [(0, 0)]                       # aot_ref 0: no aerosol, same for every model
    out += [(im, ia) for im in range(g["model"].size) for ia in range(1, g["aot_ref"].size)]
    return out


def assemble():
    g, opt = grid()
    f = np.empty((g["model"].size, g["aot_ref"].size, g["wl"].size, g["sza"].size, g["vza"].size,
                  g["azi"].size), np.float32)
    zero = np.load(os.path.join(WORK, "f_m0_a0.npy"))
    for im in range(g["model"].size):
        f[im, 0] = zero
        for ia in range(1, g["aot_ref"].size):
            f[im, ia] = np.load(os.path.join(WORK, "f_m%d_a%d.npy" % (im, ia)))
    ds = xr.Dataset(dict(ipss_factor=(("model", "aot_ref", "wl", "sza", "vza", "azi"), f, dict(
        long_name="IPSS factor I1_spherical / I1_plane_parallel of the upward TOA Stokes vector",
        units="1"))), coords={k: g[k] for k in g})
    ds.attrs.update(
        method="IPSS, Zhai and Hu (2022), JQSRT 282, 108132, Eq. 7a; I_ipss = I_lut * ipss_factor (also Q, U)",
        lut=os.path.basename(LUT), base="plane-parallel OSOAA runs", angles_at="boa (ground point)",
        earth_radius_km=ss.RE_EARTH, ztoa_km=ZTOA, scale_heights_km="molecules %g, aerosols %g" % (HR, HA),
        aerosol_phase="MOPSMAP OPAC files %s" % SCATMAT,
        scope="upward TOA field only; the factor is for the atmosphere above a black surface and "
              "does not depend on the wind; Ed and transmittances are not corrected",
        code="RadiativeTransferCode-SOS python/tools/grs_ipss_table.py, sosabs.spherical_shell sha256 %s"
             % _sha(), history="created %s" % time.strftime("%Y-%m-%d %H:%M"))
    enc = {"ipss_factor": dict(zlib=True, complevel=4, shuffle=True)}
    ds.to_netcdf(OUT, encoding=enc)
    return OUT


def _sha():
    import hashlib
    return hashlib.sha256(open(ss.__file__, "rb").read()).hexdigest()


def check():
    g, opt = grid()
    im = list(g["model"]).index("COAV_rh70")
    ia, iw = int(np.argmin(np.abs(g["aot_ref"] - 0.1))), int(np.argmin(np.abs(g["wl"] - 0.5)))
    o = opt.isel(model=im, aot_ref=ia, wl=iw)
    prof = profile("COAV_rh70", 0.5, float(o.aot), float(o.ssa))
    # against the levels stored in the run
    f = os.path.join(RUNS, "osoaa_atmo_full_aot0.1_aerCOAV_rh70_HR8.0_HA2.0_ws2_wl0.500.nc")
    st = xr.open_dataset(f, group="profile/atmosphere")
    z = st.z.values / (1000. if st.z.values.max() > 1000 else 1.)
    tau = np.interp(-z, -prof.z, prof.tau_levels)
    m = st.TOT_ext.values > 1e-6
    print("profile vs run levels: max |tau rel| %.1e, total tau %.5f vs %.5f" % (
        np.max(np.abs(tau[m] / st.TOT_ext.values[m] - 1)), prof.tau_levels[-1], st.TOT_ext.values.max()))
    t = time.time()
    fs = ss.ipss_factor(prof, 80.0, g["vza"], g["azi"], angles_at="boa")
    dt = time.time() - t
    print("one sza (34 x 73): %.2f s -> %.1f h single core for %d tasks x 10 wl x 45 sza; factor at sza 80: %.4f..%.4f"
          % (dt, dt * 45 * 10 * len(tasks()) / 3600, len(tasks()), fs.min(), fs.max()))


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "check"
    if cmd == "check":
        check()
    elif cmd == "run":
        from multiprocessing import Pool
        os.makedirs(WORK, exist_ok=True)
        n = int(sys.argv[2]) if len(sys.argv) > 2 else 8
        t0 = time.time()
        with Pool(n) as pool:
            for i, p in enumerate(pool.imap_unordered(task, tasks()), 1):
                print("%d/%d %s %.0f s" % (i, len(tasks()), os.path.basename(p), time.time() - t0), flush=True)
    elif cmd == "assemble":
        print(assemble())
