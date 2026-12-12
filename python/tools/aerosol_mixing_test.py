"""Error of mixing aerosol end-members in radiance instead of in optical properties (GRS WP10).

The GRS roadmap (WP10, aerosol types study) replaces the 6 fixed OPAC models of the TOA LUT by end-members
(fine / coarse x non-absorbing / absorbing) mixed on the image. The cheap way is to mix the end-member LUTs in
reflectance; the exact way is to mix their optical properties and run the radiative transfer. This tool measures
the difference, criterion 5e-4 in reflectance at 443 nm.

Truth: external mixtures of two end-members A and B, with a fraction eta of the AOT(550) from A. Their optical
properties are exact combinations of the end-member files (no new Mie / T-matrix computation):
    tau_i(wl) = w_i tau550 Cext_i(wl) / Cext_i(550),   w_A = eta, w_B = 1 - eta
    tau_s,i  = tau_i ssa_i
    F11      = sum tau_s,i F11_i / sum tau_s,i
    F12/F11, F22/F11, F33/F11: weighted by tau_s,i F11_i
written as MOPSMAP-format files (Cext = tau(wl) / tau550 of the mixture, per unit AOT(550)).

Approximations tested in `analyze` (end-member LUTs only):
    aot550   rho_mix(tau550) = eta rho_A(tau550) + (1 - eta) rho_B(tau550)
    aotwl    same, weights and end-member AOTs at the wavelength (Wang and Gordon 1994): each end-member is
             taken at the AOT(wl) of the mixture, weighted by its share of the AOT(wl)
and the closed loop of GRS: AOT(550) fitted at 2200 nm (or 865 nm) with the approximate mixture at the right eta,
then the error on rho_w = rho_toa(true) - rho_path(approximation, fitted AOT) at the other wavelengths.

Atmosphere and surface as the GRS / hGRS TOA LUT and dust_height_test.py: MOPSMAP OPAC types (RH 70 %), molecules
MOT(P = 1015.2 hPa) exp(-z/8), aerosols exp(-z/2), no gas, rough sea with a black ocean (wind 2 m/s), diffuse
field only (-SOS.DirectSurf 0), 60 Gauss angles, no truncation.

End-members (only the OPAC types are on disk, not the components: SOOT, SSCM, MIxM would be more extreme):
    WASO  fine, weakly absorbing      URBA  fine, strongly absorbing
    MACL  coarse, non-absorbing       DESE  coarse, absorbing (spheroids)
Pairs: WASO+MACL (fine fraction, marine), WASO+URBA (absorbing fraction of the fine mode), WASO+DESE (fine + dust),
MACL+DESE (sea salt + dust); eta = 0.25, 0.5, 0.75.

    python aerosol_mixing_test.py mix                    # mixed scattering matrix files
    python aerosol_mixing_test.py check                  # file checks and one run per aerosol
    runjob -m 12G -n aer-mixing -- python aerosol_mixing_test.py run [nproc]
    python aerosol_mixing_test.py assemble               # -> OUT
    python aerosol_mixing_test.py analyze                # tables of the errors
"""
import os
import subprocess
import sys
import time

import numpy as np
import xarray as xr

ROOT = os.environ.setdefault("SOS_ABS_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
sys.path.insert(0, os.path.join(ROOT, "python"))
import sosabs  # noqa: E402

MOPSMAP_DIR = "/DATA/git/vrtc/mopsmap_tbx/scatmat/ascii"
BODHAINE = "/DATA/VRTC/OSOAA_profile/exe/src/rayleigh_bodhaine.txt"
BASE = "/data/vrtc/xlut/aerosol_mixing"
MIX_DIR = os.path.join(BASE, "scatmat")
WORK = os.path.join(BASE, "parts")
CACHE = os.path.join(BASE, "cache")
OUT = os.path.join(BASE, "aerosol_mixing_test.nc")

PRESSURE, RH, WIND = 1015.2, 70, 2.0
END_MEMBERS = ["WASO", "URBA", "MACL", "DESE"]
PAIRS = [("WASO", "MACL"), ("WASO", "URBA"), ("WASO", "DESE"), ("MACL", "DESE")]
ETAS = [0.25, 0.5, 0.75]
WLS = [0.40, 0.45, 0.50, 0.55, 0.65, 0.85, 1.60, 2.20]
AOT550 = [0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.8]
SZA = [20.0, 40.0, 60.0]

FIXED = {
    "-ANG.Rad.NbGauss": 60, "-ANG.Aer.NbGauss": 60, "-SOS.View.Dphi": 5,
    "-SOS.IGmax": 500, "-SOS.Ipolar": 1,
    "-AP.Psurf": PRESSURE, "-AP.HR": 8.0, "-AP.AbsProfile.Type": 7,
    "-AP.AerProfile.Type": 1, "-AP.AerHS.HA": 2.0,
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


# ---------------------------------------------------------------------------
# Aerosols: end-member files and mixed files
# ---------------------------------------------------------------------------
def mix_name(a, b, eta):
    return f"{a}{round(eta * 100):02d}{b}"


def aerosols():
    """Names of all the aerosols: end-members, then mixtures."""
    return END_MEMBERS + [mix_name(a, b, e) for a, b in PAIRS for e in ETAS]


def em_file(model, wl):
    return os.path.join(MOPSMAP_DIR, f"scat_mat_opac_{model}_rh{RH}_wl{wl * 1e3:.1f}.csv")


def aer_file(name, wl):
    if name in END_MEMBERS:
        return em_file(name, wl)
    return os.path.join(MIX_DIR, f"scat_mat_mix_{name}_rh{RH}_wl{wl * 1e3:.1f}.csv")


def read_scatmat(path):
    with open(path) as f:
        c_ext = float(f.readline().split(":")[1])
        c_sca = float(f.readline().split(":")[1])
        n = int(f.readline().split(":")[1])
    a = np.loadtxt(path, skiprows=4)
    if len(a) != n:
        raise ValueError(f"{path}: {len(a)} angles, header {n}")
    return c_ext, c_sca, a


def cext(name, wl):
    return read_scatmat(aer_file(name, wl))[0]


def ssa(name, wl):
    c_ext, c_sca, _ = read_scatmat(aer_file(name, wl))
    return c_sca / c_ext


def mixed_matrix(a, b, eta, wl):
    """Exact external mixture of a and b, eta = fraction of AOT(550) from a: (Cext, Csca per unit AOT(550),
    matrix: angle, F11, -F12/F11, F22/F11, F33/F11)."""
    tau, tau_s, f11, num = 0.0, 0.0, 0.0, 0.0
    angles = None
    for model, w in ((a, eta), (b, 1.0 - eta)):
        c_ext, c_sca, m = read_scatmat(em_file(model, wl))
        if angles is None:
            angles = m[:, 0]
        elif not np.array_equal(angles, m[:, 0]):
            raise ValueError(f"angle grids of {a} and {b} differ at {wl} um")
        t = w * c_ext / read_scatmat(em_file(model, 0.55))[0]
        ts = t * c_sca / c_ext
        tau, tau_s = tau + t, tau_s + ts
        f11 = f11 + ts * m[:, 1]
        num = num + ts * m[:, 1][:, None] * m[:, 2:5]
    ratios = num / f11[:, None]
    f11 = f11 / tau_s
    return tau, tau_s, np.column_stack([angles, f11, ratios])


def mix():
    os.makedirs(MIX_DIR, exist_ok=True)
    for a, b in PAIRS:
        for eta in ETAS:
            for wl in WLS + [0.55]:
                c_ext, c_sca, m = mixed_matrix(a, b, eta, wl)
                with open(aer_file(mix_name(a, b, eta), wl), "w") as f:
                    f.write(f"Cext : {c_ext:.8e}\nCsca : {c_sca:.8e}\nNb angles : {len(m)}\n"
                            "angle s11 minus_s12 s22 s33\n")
                    np.savetxt(f, m, fmt="%.8e")
    print(f"{len(PAIRS) * len(ETAS)} mixtures x {len(WLS)} wavelengths written to {MIX_DIR}")


# ---------------------------------------------------------------------------
# Runs
# ---------------------------------------------------------------------------
def params(name, wl):
    par = dict(FIXED)
    par.update({"-SOS_Main.Wa": wl, "-AER.ExtData": aer_file(name, wl), "-AER.Waref": wl,
                "-AP.MOT": rayleigh_ot(wl), "-SURF.Ind": water_index(wl)})
    return par


def part_file(name, wl):
    return os.path.join(WORK, f"{name}_wl{wl:.2f}.nc")


def task(args):
    """LUT (aot550 x sza) for one aerosol and wavelength."""
    name, wl, n_workers = args
    out = part_file(name, wl)
    if os.path.exists(out):
        return out
    ratio = cext(name, wl) / cext(name, 0.55)
    grid = {"-AER.AOTref": np.array(AOT550) * ratio, "-ANG.Thetas": SZA}
    lut = sosabs.build_lut(grid, params(name, wl), n_workers=n_workers, cache_dir=CACHE, verbose=False)
    n_nan = int(np.isnan(lut.I_up).sum())
    if n_nan or lut.attrs.get("n_failed_runs", 0):
        raise RuntimeError(f"{name} {wl}: {n_nan} NaN, failed runs {lut.attrs.get('failed_runs')}")
    lut = lut.rename(aot_ref="aot550").assign_coords(aot550=AOT550)
    lut = lut.expand_dims(aerosol=[name], wl=[wl])
    tmp = out + ".part"
    sosabs.write_netcdf(lut, tmp)
    os.replace(tmp, out)
    return out


def tasks():
    return [(n, w) for n in aerosols() for w in WLS]


def check():
    """Mixed files (closure of the end-members, ssa, asymmetry) and one run per aerosol at 450 nm."""
    os.makedirs(CACHE, exist_ok=True)
    for wl in (0.45, 2.20):
        print(f"water index {wl} um: {water_index(wl):.4f}; Rayleigh OT {rayleigh_ot(wl):.5f}")
    for name in aerosols():
        for wl in WLS:
            if not os.path.exists(aer_file(name, wl)):
                sys.exit(f"missing {aer_file(name, wl)}: run `mix` first")
        c_ext, c_sca, m = read_scatmat(aer_file(name, 0.45))
        t = np.radians(m[:, 0])
        norm = np.trapezoid(m[:, 1] * np.sin(t), t) / 2
        g = np.trapezoid(m[:, 1] * np.sin(t) * np.cos(t), t) / 2 / norm
        par = params(name, 0.45)
        par.update({"-AER.AOTref": 0.2 * c_ext / cext(name, 0.55), "-ANG.Thetas": 40.0})
        t0 = time.time()
        ds = sosabs.run(par)
        rho = float(ds.I_up.sel(vza=0, method="nearest").isel(azi=0)) / np.cos(np.radians(40))
        print(f"{name:12s} 450 nm: AOT/AOT550 {c_ext / cext(name, 0.55):.3f} ssa {c_sca / c_ext:.3f} g {g:.3f} "
              f"norm {norm:.4f}; AOT550 0.2 SZA 40 rho_toa(nadir) {rho:.5f} ({time.time() - t0:.1f} s)")


def run(nproc):
    os.makedirs(WORK, exist_ok=True)
    os.makedirs(CACHE, exist_ok=True)
    commit = subprocess.run(["git", "-C", ROOT, "describe", "--always", "--dirty"], capture_output=True,
                            text=True).stdout.strip()
    todo = [t for t in tasks() if not os.path.exists(part_file(*t))]
    print(f"{time.strftime('%F %T')} SOS-ABS {commit}; {len(todo)} / {len(tasks())} parts to run, "
          f"{nproc} runs in parallel", flush=True)
    for i, t in enumerate(todo, 1):
        t0 = time.time()
        task((*t, nproc))
        print(f"{time.strftime('%F %T')} [{i}/{len(todo)}] {t} {time.time() - t0:.0f} s", flush=True)


def assemble():
    ds = xr.combine_by_coords([xr.open_dataset(part_file(*t)) for t in tasks()], combine_attrs="drop")
    # the string dtype of the first part (e.g. <U4 for WASO) would truncate the longer names on writing
    ds["aerosol"] = ds.aerosol.values.astype(str)
    ds.aerosol.encoding = {}
    names = list(ds.aerosol.values)
    ds["ssa"] = (("aerosol", "wl"), np.array([[ssa(n, w) for w in WLS] for n in names]),
                 {"long_name": "aerosol single scattering albedo"})
    ds["aot_ratio"] = (("aerosol", "wl"), np.array([[cext(n, w) / cext(n, 0.55) for w in WLS] for n in names]),
                       {"long_name": "AOT(wl) / AOT(550)"})
    ds["rho_toa"] = ds.I_up / np.cos(np.radians(ds.sza if "sza" in ds else ds.thetas))
    ds.attrs.update(
        title="SOS-ABS: aerosol end-members mixed in optical properties (exact) vs in reflectance",
        pairs="; ".join(f"{a}+{b}" for a, b in PAIRS), etas=str(ETAS),
        mixing="external mixture, eta = fraction of AOT(550) of the first end-member, files in " + MIX_DIR,
        settings="as GRS toa_lut_opac_wind_v3 / dust_height_test.py: " + str(FIXED),
        aerosols=f"OPAC types, MOPSMAP files {MOPSMAP_DIR}, RH {RH} %",
        history=f"created {time.strftime('%F %T')} by python/tools/aerosol_mixing_test.py")
    sosabs.write_netcdf(ds, OUT)
    print(OUT)


# ---------------------------------------------------------------------------
# Analysis
# ---------------------------------------------------------------------------
def _sza(ds):
    return "sza" if "sza" in ds.dims else "thetas"


def approx(ds, a, b, eta, method):
    """Reflectance of the mixture from the end-members only (aerosol dimension removed)."""
    ra, rb = ds.rho_toa.sel(aerosol=a), ds.rho_toa.sel(aerosol=b)
    if method == "aot550":
        return eta * ra + (1 - eta) * rb
    # aotwl: end-members at the AOT(wl) of the mixture, weights = their shares of AOT(wl)
    qa, qb = ds.aot_ratio.sel(aerosol=a), ds.aot_ratio.sel(aerosol=b)
    q = eta * qa + (1 - eta) * qb
    wa = eta * qa / q
    out = []
    for wl in ds.wl.values:
        # AOT(550) of each end-member giving the AOT(wl) of the mixture
        x = ds.aot550 * float(q.sel(wl=wl))
        ia = ra.sel(wl=wl).interp(aot550=x / float(qa.sel(wl=wl)), kwargs={"fill_value": "extrapolate"})
        ib = rb.sel(wl=wl).interp(aot550=x / float(qb.sel(wl=wl)), kwargs={"fill_value": "extrapolate"})
        ia, ib = ia.assign_coords(aot550=ds.aot550), ib.assign_coords(aot550=ds.aot550)
        out.append(float(wa.sel(wl=wl)) * ia + (1 - float(wa.sel(wl=wl))) * ib)
    return xr.concat(out, dim="wl")


def closed_loop(true, model, wl_fit):
    """rho_w error: AOT(550) fitted at wl_fit on the model table (for each true AOT), then true - model at every
    wavelength."""
    def one(t, mt, ma):
        a_fit = np.interp(t, mt, true.aot550.values)
        return np.stack([np.interp(a_fit, true.aot550.values, ma[:, k]) for k in range(ma.shape[1])], -1)

    m_at = xr.apply_ufunc(one, true.sel(wl=wl_fit), model.sel(wl=wl_fit), model,
                          input_core_dims=[["aot550"], ["aot550"], ["aot550", "wl"]],
                          output_core_dims=[["aot550", "wl"]], vectorize=True)
    return true - m_at.transpose(*true.dims)


def analyze(vza_max=60.0):
    ds = xr.open_dataset(OUT)
    ds = ds.sel(vza=ds.vza[ds.vza <= vza_max])
    rows = []
    for a, b in PAIRS:
        for eta in ETAS:
            true = ds.rho_toa.sel(aerosol=mix_name(a, b, eta))
            for method in ("aot550", "aotwl"):
                m = approx(ds, a, b, eta, method).transpose(*true.dims)
                d = true - m
                for wl in (0.45, 0.55, 0.85):
                    for aot in (0.1, 0.3):
                        x = d.sel(wl=wl, aot550=aot)
                        rows.append(dict(pair=f"{a}+{b}", eta=eta, method=method, test="direct", wl=wl, aot550=aot,
                                         median=float(x.median()), p95_abs=float(abs(x).quantile(0.95)),
                                         max_abs=float(abs(x).max())))
                for wl_fit in (0.85, 2.20):
                    e = closed_loop(true, m, wl_fit)
                    for wl in (0.45, 0.55):
                        for aot in (0.1, 0.3):
                            x = e.sel(wl=wl, aot550=aot)
                            rows.append(dict(pair=f"{a}+{b}", eta=eta, method=method, test=f"fit{wl_fit:.2f}",
                                             wl=wl, aot550=aot, median=float(x.median()),
                                             p95_abs=float(abs(x).quantile(0.95)), max_abs=float(abs(x).max())))
    import pandas as pd
    r = pd.DataFrame(rows)
    r.to_csv(os.path.join(BASE, "mixing_errors.csv"), index=False, float_format="%.3e")
    pd.set_option("display.width", 200)
    for test in ("direct", "fit2.20", "fit0.85"):
        x = r[(r.test == test) & (r.wl == 0.45)]
        print(f"\n{test}: error at 450 nm (true - approximation), p95 of |error| over the geometries (vza <= "
              f"{vza_max:.0f}), criterion 5e-4")
        print(x.pivot_table(index=["pair", "eta"], columns=["method", "aot550"], values="p95_abs")
              .map(lambda v: f"{v:.1e}").to_string())
    print(f"\n-> {os.path.join(BASE, 'mixing_errors.csv')}")


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "check"
    if cmd == "mix":
        mix()
    elif cmd == "check":
        check()
    elif cmd == "run":
        run(int(sys.argv[2]) if len(sys.argv) > 2 else 8)
    elif cmd == "assemble":
        assemble()
    elif cmd == "analyze":
        analyze()
