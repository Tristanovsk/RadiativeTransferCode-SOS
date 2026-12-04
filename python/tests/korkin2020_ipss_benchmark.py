"""IPSS of SOS-ABS against the Korkin et al. (2020) Monte Carlo totals.

Not a pytest test: it runs SOS-ABS (6 plane-parallel runs, ~30 s). The
benchmark is scalar Rayleigh scattering without depolarization, so it needs
an executable built with ``CTE_MDF 0.0`` in ``inc/SOS.h``::

    R=/path/to/sos_depol0; mkdir -p $R/obj $R/exe
    cp -r src inc gen $R/ && ln -s $PWD/fic $R/fic
    sed -i 's/#define CTE_MDF 0.0279/#define CTE_MDF 0.0/' $R/inc/SOS.h
    (cd $R && SOS_ABS_ROOT=$R make -f gen/Makefile.gfortran)
    python python/tests/korkin2020_ipss_benchmark.py $R [out.csv] [--pss]

With ``--pss`` each case is also run with ``-SOS.Spherical 1`` (classical
pseudo-spherical shell, PSS) and IPSS is also evaluated on the PSS base,
``I_pss * I1_ss / I1_pss``. The PSS direct beam must then see the
homogeneous 0-100 km atmosphere of the benchmark: in the benchmark build
only, add at the start of the ``IF (SPH_ISPHER.EQ.1)`` block of ``SOS_OS``::

    DO I=0,NT
       ZPROF(I) = 100.D+00*(1.D+00-H(I)/H(NT))
    ENDDO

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


def main(root, out=None, pss=False):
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
            par = {
                "-SOS_Main.Wa": 0.55, "-ANG.Thetas": sza,
                "-ANG.Rad.NbGauss": 40, "-ANG.Rad.UserAngFile": angfile,
                "-AP.MOT": tau, "-AP.HR": 8., "-AER.AOTref": 0.0,
                "-AER.Waref": 0.55, "-AP.AerProfile.Type": 1,
                "-AP.AerHS.HA": 2., "-AP.AbsProfile.Type": 7,
                "-SURF.Type": 0, "-SURF.Alb": 0., "-SOS.View.Dphi": 45,
                "-SOS.Ipolar": 0}
            runs = {"pp": par}
            if pss:
                runs["pss"] = dict(par, **{"-SOS.Spherical": 1})
            users = {}
            for k, p in runs.items():
                ds = sosabs.run(p, backend="exe", root=root,
                                workdir=os.path.join(work, "run_" + k))
                users[k] = ds.where(ds.user_angle == 1, drop=True)
            for r in grp.itertuples():
                vals = {}
                for k, user in users.items():
                    v = user.vza.values[np.argmin(abs(user.vza.values
                                                      - max(r.vza, 0.001)))]
                    vals[k] = float(user.I_up.sel(vza=v, azi=r.phi))
                f = ss.ipss_factor(prof, sza, r.vza, r.phi)[0, 0]
                fp = ss.ipss_factor(prof, sza, r.vza, r.phi,
                                    geometry="pss")[0, 0]
                row = dict(tau=tau, sza=sza, phi=r.phi, vza=r.vza,
                           I_mc=r.I, I_pp=vals["pp"],
                           I_pss_ss=vals["pp"] * fp,
                           I_ipss=vals["pp"] * f)
                if pss:
                    # full PSS run, and IPSS on the PSS base
                    row["I_pss"] = vals["pss"]
                    row["I_ipss_pssbase"] = vals["pss"] * f / fp
                rows.append(row)
    finally:
        shutil.rmtree(work, ignore_errors=True)
    df = pd.DataFrame(rows)
    keys = ["pp", "pss_ss", "ipss"] + (["pss", "ipss_pssbase"] if pss
                                        else [])
    for k in keys:
        df["err_" + k] = 100 * (df["I_" + k] / df.I_mc - 1)
    if out:
        df.to_csv(out, index=False)
    ok = df[df.vza <= 70]
    print("max |error| (%), vza <= 70 deg at TOA:")
    print(ok.groupby(["tau", "sza"])[["err_" + k for k in keys]]
          .agg(lambda e: np.abs(e).max()).round(2).to_string())
    return df


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if a != "--pss"]
    main(args[0], args[1] if len(args) > 1 else None,
         pss="--pss" in sys.argv)
