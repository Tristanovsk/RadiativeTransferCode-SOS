"""Tests of sosabs.spherical_shell (IPSS core, Zhai and Hu 2022).

No SOS-ABS run is needed: ``pytest python/tests``.
"""

import os

import numpy as np
import pandas as pd
import pytest

from sosabs import spherical_shell as ss

DATA = os.path.join(os.path.dirname(__file__), "data")


@pytest.fixture(scope="module")
def homog():
    return {tau: ss.Profile.homogeneous(tau) for tau in (0.25, 1.0)}


def test_nadir_sun_and_view_equal_plane_parallel(homog):
    p = homog[0.25]
    i_sph = ss.single_scattering(p, 0.0, 0.0, 0.0)
    i_pp = ss.single_scattering(p, 0.0, 0.0, 0.0, geometry="plane")
    assert i_sph == pytest.approx(i_pp, rel=1e-10)


@pytest.mark.parametrize("re, tol", [(6371e2, 3e-4), (6371e6, 1e-6)])
def test_large_radius_tends_to_plane_parallel(homog, re, tol):
    p = homog[0.25]
    raa = np.array([0.0, 90.0, 180.0])
    i_sph = ss.single_scattering(p, 60.0, 50.0, raa, re=re)
    i_pp = ss.single_scattering(p, 60.0, 50.0, raa, geometry="plane")
    np.testing.assert_allclose(i_sph, i_pp, rtol=tol)


def test_plane_parallel_analytic_homogeneous(homog):
    """Single layer formula: I = w P / 4 * mus / (mus + muv) (1 - e^-tau m)."""
    p = ss.Profile.homogeneous(0.25, nlayers=1)
    sza, vza, raa = 40.0, 30.0, 60.0
    mus, muv = np.cos(np.radians([sza, vza]))
    mu = np.cos(np.radians(ss.scattering_angle(sza, vza, raa)))
    ref = (ss.rayleigh_p11()(mu) / 4 * mus / (mus + muv)
           * (1 - np.exp(-0.25 * (1 / mus + 1 / muv))))
    assert ss.single_scattering(p, sza, vza, raa, geometry="plane") == \
        pytest.approx(ref, rel=1e-12)


def test_phase_functions_normalised():
    mu, w = np.polynomial.legendre.leggauss(64)
    for f in (ss.rayleigh_p11(0.0), ss.rayleigh_p11(0.0279)):
        assert 0.5 * np.sum(w * f(mu)) == pytest.approx(1.0, rel=1e-12)
    ang = np.linspace(0, 180, 721)
    tab = ss.tabulated_p11(ang, 3 * np.exp(-ang / 30))
    assert 0.5 * np.sum(w * tab(mu)) == pytest.approx(1.0, rel=1e-3)


def test_refine_conserves_optical_thickness():
    p = ss.Profile.exponential(0.25, tau_aer=0.2, phase_aer=ss.rayleigh_p11())
    coarse = ss.Profile(p.z[::20], np.add.reduceat(p.dtau_ext, np.arange(
        0, p.dtau_ext.size, 20)), {k: np.add.reduceat(v, np.arange(
            0, v.size, 20)) for k, v in p.dtau_sca.items()}, p.phase)
    fine = coarse.refine(0.5)
    assert fine.tau_levels[-1] == pytest.approx(coarse.tau_levels[-1])
    for k in coarse.dtau_sca:
        assert fine.dtau_sca[k].sum() == pytest.approx(
            coarse.dtau_sca[k].sum())
    # log-linear refinement recovers the exponential profile
    np.testing.assert_allclose(
        np.interp(-fine.z, -p.z, p.tau_levels), fine.tau_levels,
        rtol=2e-2, atol=1e-6 * p.tau_levels[-1])


def test_sun_below_horizon_gives_infinite_slant_path(homog):
    p = homog[0.25]
    point = np.array([0.0, 0.0, ss.RE_EARTH + 1.0])
    sun = np.array([np.sin(np.radians(95)), 0.0, np.cos(np.radians(95))])
    assert np.isinf(ss.slant_optical_depth(point, sun, p))


def test_single_scattering_korkin2020(homog):
    """Exact spherical single scattering vs the Monte Carlo (MYSTIC) values
    of Korkin et al. (2020), limb views (vza >= 80 at TOA) included."""
    df = pd.read_csv(os.path.join(DATA, "korkin2020_single_scattering.csv"),
                     comment="#")
    calc = np.array([float(ss.single_scattering(homog[r.tau], r.sza, r.vza,
                                                r.phi))
                     for r in df.itertuples()])
    err = np.abs(calc / df.I.values - 1)
    assert err.max() < 1e-3          # 0.064 % max at the MC noise level
    assert err.mean() < 2e-4


def test_pss_errors_zhai_hu_fig2(homog):
    """PSS / IPSS single scattering at vza = 70 (TOA), tau = 0.25: close to
    the PSS errors of Zhai and Hu (2022) Fig. 2b (-4; -6/-4/-2;
    -11/-4/+5 % for phi = 0/90/180)."""
    p = homog[0.25]
    expected = {0.0: [-4, -4, -4], 70.47: [-6, -4, -2], 84.26: [-11, -4, 5]}
    for sza, ref in expected.items():
        f_ss = ss.ipss_factor(p, sza, 70.0, [0, 90, 180])[0]
        f_ps = ss.ipss_factor(p, sza, 70.0, [0, 90, 180], geometry="pss")[0]
        np.testing.assert_allclose(100 * (f_ps / f_ss - 1), ref, atol=1.0)


def test_ipss_keeps_polarization_ratios():
    i, q, u = 0.2, -0.05, 0.01
    I, Q, U = ss.ipss(1.3, i, q, u)
    assert (I, Q / I, U / I) == pytest.approx((0.26, q / i, u / i))


def test_ipss_factor_pss_base(homog):
    """base="pss": factor I1_ss / I1_pss = (I1_ss / I1_pp) / (I1_pss / I1_pp)."""
    p = homog[1.0]
    raa = [0.0, 90.0, 180.0]
    f_pp = ss.ipss_factor(p, 84.26, [0.0, 50.0], raa)
    f_pss_num = ss.ipss_factor(p, 84.26, [0.0, 50.0], raa, geometry="pss")
    f_pssbase = ss.ipss_factor(p, 84.26, [0.0, 50.0], raa, base="pss")
    np.testing.assert_allclose(f_pssbase, f_pp / f_pss_num, rtol=1e-12)
    # sun at the zenith: PSS and plane-parallel bases coincide
    np.testing.assert_allclose(ss.ipss_factor(p, 0.0, 30.0, raa, base="pss"),
                               ss.ipss_factor(p, 0.0, 30.0, raa), rtol=1e-10)
    with pytest.raises(ValueError):
        ss.ipss_factor(p, 30.0, 30.0, raa, base="spherical")


def test_slant_table_matches_exact_paths():
    """Tabulated slant paths (default) vs ray / shell intersections, for
    random points and solar directions: upward, downward through a tangent
    point, and sun hidden by the ground."""
    rng = np.random.default_rng(1)
    z = np.concatenate([np.linspace(300, 30, 10), np.linspace(30, 0, 150)[1:]])
    cum = 0.1 * np.exp(-z / 8.0) + 0.1 * np.exp(-z / 2.0)
    dtau = np.diff(cum - cum[0])
    p = ss.Profile(z, dtau, {"rayleigh": dtau}, {"rayleigh": ss.rayleigh_p11()})
    tab = ss._slant_table(p, ss.RE_EARTH)
    layer = rng.integers(0, dtau.size, 20000)
    zz = p.z[layer + 1] + rng.random(layer.size) * (p.z[layer] - p.z[layer + 1])
    mu = rng.uniform(-1, 1, layer.size)
    pts = np.stack([np.zeros_like(zz), np.zeros_like(zz), ss.RE_EARTH + zz], 1)
    sun = np.stack([np.sqrt(1 - mu ** 2), np.zeros_like(mu), mu], 1)
    exact = ss.slant_optical_depth(pts, sun, p)
    approx = tab.tau(ss.RE_EARTH + zz, mu, layer)
    np.testing.assert_array_equal(np.isinf(exact), np.isinf(approx))
    fin = np.isfinite(exact)
    assert np.isinf(exact).sum() > 1000          # shadowed points tested
    np.testing.assert_allclose(approx[fin], exact[fin], rtol=1e-5)


def test_ipss_factor_tabulated_vs_exact(homog):
    p = homog[1.0]
    raa = np.arange(0, 181, 30.0)
    for base in ("plane", "pss"):
        f_tab = ss.ipss_factor(p, 84.26, [0.0, 40.0, 70.0], raa, base=base)
        f_ex = ss.ipss_factor(p, 84.26, [0.0, 40.0, 70.0], raa, base=base,
                              exact=True)
        np.testing.assert_allclose(f_tab, f_ex, rtol=1e-5)


def test_ipss_factor_ckd_terms():
    """Several profiles (CKD terms): sum_k w_k I1_ss,k / sum_k w_k I1_base,k;
    one profile in a list gives the single-profile factor."""
    terms = [ss.Profile.homogeneous(0.25, omega=om) for om in (1.0, 0.6, 0.2)]
    w = np.array([0.5, 0.3, 0.2])
    raa = [0.0, 90.0, 180.0]
    f = ss.ipss_factor(terms, 80.0, [0.0, 60.0], raa, base="pss", weights=w)
    num = sum(wk * np.array([ss.single_scattering(p, 80.0, v, raa)
                             for v in (0.0, 60.0)]) for wk, p in zip(w, terms))
    den = sum(wk * np.array([ss.single_scattering(p, 80.0, v, raa,
                                                  geometry="pss")
                             for v in (0.0, 60.0)]) for wk, p in zip(w, terms))
    np.testing.assert_allclose(f, num / den, rtol=1e-12)
    np.testing.assert_allclose(
        ss.ipss_factor([terms[1]], 80.0, 60.0, raa, weights=[1.0]),
        ss.ipss_factor(terms[1], 80.0, 60.0, raa), rtol=1e-14)
    with pytest.raises(ValueError):
        ss.ipss_factor(terms, 80.0, 60.0, raa, weights=[1.0, 1.0])
