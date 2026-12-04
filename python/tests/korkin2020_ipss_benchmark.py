"""IPSS of SOS-ABS against the Korkin et al. (2020) Monte Carlo totals.

Not a pytest test: it runs SOS-ABS (6 plane-parallel runs, ~30 s). The
benchmark is scalar Rayleigh scattering without depolarization, so it needs
an executable built with ``CTE_MDF 0.0`` in ``inc/SOS.h``::

    R=/path/to/sos_depol0; mkdir -p $R/obj $R/exe
    cp -r src inc gen $R/ && ln -s $PWD/fic $R/fic
    sed -i 's/#define CTE_MDF 0.0279/#define CTE_MDF 0.0/' $R/inc/SOS.h
    (cd $R && SOS_ABS_ROOT=$R make -f gen/Makefile.gfortran)
    python python/tests/korkin2020_ipss_benchmark.py $R [out.csv]

The plane-parallel run uses the exponential molecular profile of SOS-ABS:
for a conservative, single-species atmosphere the plane-parallel radiance
only depends on the total optical thickness. The IPSS factor uses the
homogeneous 0-100 km atmosphere of the benchmark.
"""

import os
import shutil
import sys
import tempfile

import numpy as np
import pandas as pd

import sosabs
from sosabs import spherical_shell as ss

HERE = os.path.dirname(os.path.abspath(__file__))


def main(root, out=None):
    bench = pd.read_csv(os.path.join(HERE, "data", "korkin2020_total.csv"),
                        comment="#")
    work = tempfile.mkdtemp(prefix="korkin_ipss_")
    angfile = os.path.join(work, "vza_korkin.txt")
    with open(angfile, "w") as f:                 # 0 -> 0.001 (user angle)
        f.write("\n".join("%g" % max(v, 0.001)
                          for v in sorted(bench.vza.unique())))
    rows = []
    try:
        for (tau, sza), grp in bench.groupby(["tau", "sza"]):
            prof = ss.Profile.homogeneous(tau, ztoa=100.0, nlayers=100)
            ds = sosabs.run({
                "-SOS_Main.Wa": 0.55, "-ANG.Thetas": sza,
                "-ANG.Rad.NbGauss": 40, "-ANG.Rad.UserAngFile": angfile,
                "-AP.MOT": tau, "-AP.HR": 8., "-AER.AOTref": 0.0,
                "-AER.Waref": 0.55, "-AP.AerProfile.Type": 1,
                "-AP.AerHS.HA": 2., "-AP.AbsProfile.Type": 7,
                "-SURF.Type": 0, "-SURF.Alb": 0., "-SOS.View.Dphi": 45,
                "-SOS.Ipolar": 0}, backend="exe", root=root,
                workdir=os.path.join(work, "run"))
            user = ds.where(ds.user_angle == 1, drop=True)
            for r in grp.itertuples():
                v = user.vza.values[np.argmin(abs(user.vza.values
                                                  - max(r.vza, 0.001)))]
                ipp = float(user.I_up.sel(vza=v, azi=r.phi))
                f = ss.ipss_factor(prof, sza, r.vza, r.phi)[0, 0]
                fp = ss.ipss_factor(prof, sza, r.vza, r.phi,
                                    geometry="pss")[0, 0]
                rows.append(dict(tau=tau, sza=sza, phi=r.phi, vza=r.vza,
                                 I_mc=r.I, I_pp=ipp, I_pss_ss=ipp * fp,
                                 I_ipss=ipp * f))
    finally:
        shutil.rmtree(work, ignore_errors=True)
    df = pd.DataFrame(rows)
    for k in ("pp", "pss_ss", "ipss"):
        df["err_" + k] = 100 * (df["I_" + k] / df.I_mc - 1)
    if out:
        df.to_csv(out, index=False)
    ok = df[df.vza <= 70]
    print("max |error| (%), vza <= 70 deg at TOA:")
    print(ok.groupby(["tau", "sza"])[["err_pp", "err_pss_ss", "err_ipss"]]
          .agg(lambda e: np.abs(e).max()).round(2).to_string())
    return df


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)
