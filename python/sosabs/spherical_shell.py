"""Spherical-shell corrections of a plane-parallel radiative transfer code.

Implementation of the improved pseudo-spherical shell (IPSS) correction of
Zhai and Hu (2022, JQSRT 282, 108132, doi:10.1016/j.jqsrt.2022.108132):

I.   the single scattering radiance at the top of the atmosphere (TOA) is
     computed exactly in a spherical-shell atmosphere,
     :func:`single_scattering` with ``geometry="spherical"``;
II.  the ratio of the total to the single scattering radiance is taken from
     the host code, run plane-parallel or, better, with the classical
     pseudo-spherical (PSS) attenuation of the direct solar beam
     (``base="pss"`` of :func:`ipss_factor`; on the Korkin et al. 2020
     benchmark at SZA 84.26 deg, tau = 1: 2.1 % instead of 4.4 %);
III. this ratio is assumed to be the same in both geometries (Eq. 7a), and
     the polarized components keep their plane-parallel ratios to I
     (Eq. 7b-d), :func:`ipss`.

The single scattering in the plane-parallel geometry is computed with the
same profile and the same integrator (``geometry="plane"``), so that the
correction factor ``I1_ss / I1_pp`` (:func:`ipss_factor`) does not depend on
the normalisation, the layering or the angle conventions of the host code;
only the scattering by the atmosphere enters it (the first order of a
coupled code at TOA also contains the surface or sea contribution, which is
not what Eq. 7a refers to). ``geometry="pss"`` gives the single scattering
of the classical pseudo-spherical approximation (solar beam attenuated in
the spherical shell along the vertical of the sensor, viewing path
plane-parallel), for diagnostics.

The module only depends on numpy: it is shared by the SOS-ABS and OSOAA
adapters (no import of either code).

Conventions
-----------
- Altitudes in km, the Earth radius ``re`` = 6371 km by default.
- The atmosphere is a set of homogeneous spherical layers: the extinction
  and scattering coefficients are constant in each layer (optical thickness
  linear in altitude within a layer, Eq. 5 of Zhai and Hu).
- Angles in degrees. ``sza`` and ``vza`` are the solar and viewing zenith
  angles in the local frame of the anchor point, the sensor at TOA
  (``angles_at="toa"``, Zhai and Hu Sect. 3.1) or the ground point seen by
  the sensor (``angles_at="boa"``, Korkin et al. 2022, Sect. 3.2 of Zhai and
  Hu). ``raa`` is the relative azimuth of SOS-ABS: 0 when the sun and the
  observer are in opposite half-planes (forward scattering side), i.e.
  ``cos(Theta) = -mu_s mu_v + sin(theta_s) sin(theta_v) cos(raa)``.
- Phase functions are normalised to 1 over the sphere,
  ``(1 / 4 pi) int P11 dOmega = 1``. Radiances are given for a solar
  irradiance ``e0`` = pi on a surface perpendicular to the beam, so that
  ``I`` is the reflectance-like normalised radiance ``pi L / E0`` of
  SOS-ABS.

The spherical integration is exact for the geometry (ray / shell
intersections); its only discretisation is a Gauss-Legendre quadrature
along the line of sight in each layer, refined when the optical thickness
crossed in a segment exceeds ``max_dtau``.
"""

import numpy as np

RE_EARTH = 6371.0  # km

__all__ = [
    "RE_EARTH", "Profile", "rayleigh_p11", "tabulated_p11",
    "scattering_angle", "path_lengths_in_layers", "slant_optical_depth",
    "single_scattering", "ipss_factor", "ipss",
]


# ---------------------------------------------------------------------------
# Phase functions
# ---------------------------------------------------------------------------


def rayleigh_p11(depol=0.0):
    """P11(cos Theta) of Rayleigh scattering with depolarization ``depol``.

    ``P11 = 3 / (4 (1 + 2 g)) [(1 + 3 g) + (1 - g) cos^2 Theta]`` with
    ``g = depol / (2 - depol)``, normalised to 1 over the sphere.
    """
    g = depol / (2.0 - depol)

    def p11(mu):
        mu = np.asarray(mu, dtype=float)
        return 3.0 / (4.0 * (1.0 + 2.0 * g)) * ((1.0 + 3.0 * g)
                                                + (1.0 - g) * mu * mu)
    return p11


def tabulated_p11(angle_deg, p11, normalize=True):
    """P11(cos Theta) interpolated in a table versus the scattering angle.

    With ``normalize``, the table is rescaled so that
    ``(1/2) int P11 d(cos Theta) = 1`` (trapezoidal rule on the table).
    """
    ang = np.asarray(angle_deg, dtype=float)
    val = np.asarray(p11, dtype=float)
    order = np.argsort(ang)
    ang, val = ang[order], val[order]
    if normalize:
        mu = np.cos(np.radians(ang))
        trapz = getattr(np, "trapezoid", None) or np.trapz
        norm = 0.5 * abs(trapz(val, mu))
        val = val / norm

    def f(mu):
        theta = np.degrees(np.arccos(np.clip(mu, -1.0, 1.0)))
        return np.interp(theta, ang, val)
    return f


def scattering_angle(sza, vza, raa):
    """Scattering angle (degrees) for the SOS-ABS azimuth convention."""
    ts, tv, ph = np.radians(sza), np.radians(vza), np.radians(raa)
    mu = -np.cos(ts) * np.cos(tv) + np.sin(ts) * np.sin(tv) * np.cos(ph)
    return np.degrees(np.arccos(np.clip(mu, -1.0, 1.0)))


# ---------------------------------------------------------------------------
# Atmospheric profile
# ---------------------------------------------------------------------------


class Profile:
    """Layered atmosphere: levels, extinction and scattering per species.

    Parameters
    ----------
    z : array (N+1,)
        Altitudes of the levels (km), in any order; the top level is the
        TOA, the lowest one the surface (or the bottom of the profile).
    dtau_ext : array (N,)
        Extinction optical thickness of each layer (layers ordered as the
        sorted levels, top to bottom, see :attr:`z`).
    dtau_sca : dict of array (N,)
        Scattering optical thickness of each layer, per species.
    phase : dict of callable
        ``P11(cos Theta)`` per species (same keys as ``dtau_sca``).

    The arrays given in the order of ``z`` are reordered from the TOA to
    the bottom.
    """

    def __init__(self, z, dtau_ext, dtau_sca, phase):
        z = np.asarray(z, dtype=float)
        dtau_ext = np.asarray(dtau_ext, dtype=float)
        if z.ndim != 1 or dtau_ext.shape != (z.size - 1,):
            raise ValueError("z must have one more element than dtau_ext")
        dtau_sca = {k: np.asarray(v, dtype=float) for k, v in
                    dtau_sca.items()}
        if z[0] < z[-1]:                      # ascending: reverse
            z = z[::-1]
            dtau_ext = dtau_ext[::-1]
            dtau_sca = {k: v[::-1] for k, v in dtau_sca.items()}
        if np.any(np.diff(z) >= 0):
            raise ValueError("altitudes must be strictly monotonic")
        if set(phase) != set(dtau_sca):
            raise ValueError("phase and dtau_sca must have the same species")
        tot_sca = sum(dtau_sca.values())
        if np.any(tot_sca > dtau_ext * (1 + 1e-9) + 1e-15):
            raise ValueError("scattering larger than extinction in a layer")
        self.z = z
        self.dtau_ext = dtau_ext
        self.dtau_sca = dtau_sca
        self.phase = dict(phase)
        dz = z[:-1] - z[1:]
        self.beta_ext = dtau_ext / dz                       # km-1
        self.beta_sca = {k: v / dz for k, v in dtau_sca.items()}

    @property
    def ztoa(self):
        return self.z[0]

    @property
    def zbot(self):
        return self.z[-1]

    @property
    def tau_levels(self):
        """Vertical extinction optical depth at each level (0 at TOA)."""
        return np.concatenate([[0.0], np.cumsum(self.dtau_ext)])

    @property
    def omega(self):
        """Single scattering albedo of each layer."""
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.where(self.dtau_ext > 0,
                            sum(self.dtau_sca.values()) / self.dtau_ext, 0.)

    def refine(self, dz_max=1.0):
        """Profile split into sublayers of at most ``dz_max`` km.

        The cumulative optical depth of each quantity (scattering of each
        species, and absorption = extinction - scattering) is interpolated
        log-linearly in altitude inside each layer (exponential profile
        between two levels, as in the host codes, whose top layer can be
        tens of km thick). In the top layer, where the cumulative optical
        depth is 0 at the TOA, the scale height of the layer below is used.
        Extinction and scattering are conserved in each original layer.
        """
        z = self.z
        n = np.maximum(1, np.ceil((z[:-1] - z[1:]) / dz_max).astype(int))
        znew = np.concatenate(
            [np.linspace(z[i], z[i + 1], n[i] + 1)[:-1]
             for i in range(z.size - 1)] + [[z[-1]]])
        layer = np.repeat(np.arange(z.size - 1), n)
        tot_sca = sum(self.dtau_sca.values())
        absorb = np.maximum(self.dtau_ext - tot_sca, 0.0)
        qty = dict(self.dtau_sca)
        qty["__abs__"] = absorb
        new = {k: np.diff(_loglinear_cumulative(z, np.concatenate(
            [[0.0], np.cumsum(v)]), znew, layer)) for k, v in qty.items()}
        ext = sum(new.values())
        sca = {k: new[k] for k in self.dtau_sca}
        return Profile(znew, ext, sca, self.phase)

    @classmethod
    def homogeneous(cls, tau, ztoa=100.0, nlayers=100, omega=1.0,
                    phase=None):
        """Homogeneous Rayleigh atmosphere between 0 and ``ztoa`` km.

        Korkin et al. (2020) benchmark: ``tau`` = 0.25 or 1, ``ztoa`` = 100.
        """
        z = np.linspace(ztoa, 0.0, nlayers + 1)
        dtau = np.full(nlayers, tau / nlayers)
        return cls(z, dtau, {"rayleigh": omega * dtau},
                   {"rayleigh": phase or rayleigh_p11(0.0)})

    @classmethod
    def korkin_inhomogeneous(cls, tau, ztoa=100.0, nlayers=100):
        """Rayleigh atmosphere with ``omega = exp(-tau)`` (Korkin et al. 2022).

        ``nlayers`` layers of equal optical thickness; the single scattering
        albedo of a layer is evaluated at its mid-optical depth.
        """
        z = np.linspace(ztoa, 0.0, nlayers + 1)
        dtau = np.full(nlayers, tau / nlayers)
        tau_mid = (np.arange(nlayers) + 0.5) * tau / nlayers
        return cls(z, dtau, {"rayleigh": np.exp(-tau_mid) * dtau},
                   {"rayleigh": rayleigh_p11(0.0)})

    @classmethod
    def exponential(cls, tau_mol, h_mol=8.0, tau_aer=0.0, h_aer=2.0,
                    omega_aer=1.0, phase_aer=None, depol=0.0,
                    ztoa=120.0, dz=0.5):
        """Molecules and aerosols with exponential vertical profiles."""
        z = np.arange(ztoa, -dz / 2, -dz)
        z[-1] = 0.0

        def layers(tau, h):
            cum = tau * (np.exp(-z / h) - np.exp(-ztoa / h)) / (
                1.0 - np.exp(-ztoa / h))
            return np.diff(cum)

        dmol = layers(tau_mol, h_mol)
        sca = {"rayleigh": dmol}
        phase = {"rayleigh": rayleigh_p11(depol)}
        ext = dmol.copy()
        if tau_aer > 0:
            daer = layers(tau_aer, h_aer)
            sca["aerosol"] = omega_aer * daer
            phase["aerosol"] = phase_aer
            ext = ext + daer
        return cls(z, ext, sca, phase)


def _loglinear_cumulative(z, cum, znew, layer):
    """Cumulative optical depth ``cum`` (at the levels ``z``, TOA first)
    interpolated at ``znew``; ``layer[j]`` is the original layer of the
    sublayer starting at ``znew[j]``."""
    out = np.empty(znew.size)
    out[-1] = cum[-1]
    for j in range(znew.size - 1):
        i = layer[j]
        zt, zb, ct, cb = z[i], z[i + 1], cum[i], cum[i + 1]
        f = (zt - znew[j]) / (zt - zb)
        if cb <= ct:                                 # nothing in the layer
            out[j] = ct
        elif ct > 0:                                 # exponential profile
            out[j] = ct * (cb / ct) ** f
        else:                                        # top layer: cum(TOA)=0
            h = None
            if i + 2 < z.size and cum[i + 2] > cb > 0:
                h = (z[i + 1] - z[i + 2]) / np.log(cum[i + 2] / cb)
            if h is None or not np.isfinite(h) or h <= 0:
                out[j] = cb * f                      # linear fallback
            else:
                e = np.exp(-(zt - zb) / h)
                out[j] = cb * (np.exp(-(znew[j] - zb) / h) - e) / (1 - e)
    return out


# ---------------------------------------------------------------------------
# Geometry
# ---------------------------------------------------------------------------


def _length_inside(p, u, radius):
    """Length of the half-ray ``p + s u`` (s >= 0) inside a sphere.

    ``p`` (..., 3) points, ``u`` (..., 3) unit directions, ``radius``
    (M,): result (..., M).
    """
    b = np.einsum("...i,...i->...", p, u)[..., None]
    c = np.einsum("...i,...i->...", p, p)[..., None] - radius ** 2
    disc = b * b - c
    sq = np.sqrt(np.maximum(disc, 0.0))
    s1 = np.maximum(-b - sq, 0.0)
    s2 = np.maximum(-b + sq, 0.0)
    return np.where(disc > 0, s2 - s1, 0.0)


def path_lengths_in_layers(p, u, z_levels, re=RE_EARTH):
    """Geometrical length (km) of the half-ray ``p + s u`` in each layer.

    ``z_levels`` from the top to the bottom (N+1); result (..., N). The
    ray is not stopped by the ground: see :func:`slant_optical_depth`.
    """
    inside = _length_inside(p, u, re + np.asarray(z_levels))
    return inside[..., :-1] - inside[..., 1:]


def slant_optical_depth(p, u, profile, re=RE_EARTH, chunk=4_000_000):
    """Optical path from points ``p`` to the TOA along directions ``u``.

    ``p`` and ``u`` (..., 3) broadcast together. ``inf`` when the half-ray
    hits the bottom of the profile (sun below the local horizon of the
    point). Computed by chunks of about ``chunk`` point-level pairs.
    """
    p, u = np.broadcast_arrays(np.asarray(p, float), np.asarray(u, float))
    shape = p.shape[:-1]
    p, u = p.reshape(-1, 3), u.reshape(-1, 3)
    radii = re + profile.z
    out = np.empty(p.shape[0])
    step = max(1, chunk // radii.size)
    for i in range(0, p.shape[0], step):
        sl = slice(i, i + step)
        inside = _length_inside(p[sl], u[sl], radii)
        tau = (inside[:, :-1] - inside[:, 1:]) @ profile.beta_ext
        out[sl] = np.where(inside[:, -1] > 1e-9, np.inf, tau)
    return out.reshape(shape)


class _SlantTable:
    """Tabulated slant optical paths to the TOA of a :class:`Profile`.

    For a straight ray of impact parameter ``b`` (km), ``F_j(b)`` is the
    optical path from the level radius ``R_j = re + z_j`` outward to the
    TOA. It is tabulated versus ``x`` with ``u = sqrt(R_j^2 - b^2) =
    R_j x^2`` (smooth near grazing rays, ``u -> 0``), ``nx`` points, and
    interpolated linearly. A point at radius ``r`` in the layer ``L``
    (``R_{L+1} <= r <= R_L``), seeing the sun at the local zenith cosine
    ``mu``, has the slant path

    - ``mu >= 0``: ``F_L(b) + beta_L (u_L - r mu)``;
    - ``mu < 0``: ``2 T(b) - [F_L(b) + beta_L (u_L + r mu)]``, with ``T(b)``
      the path from the tangent point (radius ``b``) to the TOA, or
      ``inf`` when the tangent point is below the bottom of the profile.

    Exact for the homogeneous layers of the profile, up to the
    interpolation in ``x`` (relative error ~1e-6, see the tests).
    """

    def __init__(self, profile, re, nx=2001):
        self.R = re + profile.z                          # (N+1,) decreasing
        self.beta = profile.beta_ext                     # (N,)
        self.nx = nx
        x = np.linspace(0.0, 1.0, nx)
        n = self.R.size
        F = np.zeros((n, nx))
        for j in range(1, n):
            u2 = (self.R[j] * x * x) ** 2                # (nx,)
            # R_k^2 - R_j^2 for the levels above j, as a product (precision)
            d = (self.R[:j + 1] - self.R[j]) * (self.R[:j + 1] + self.R[j])
            sq = np.sqrt(d[:, None] + u2[None, :])       # (j+1, nx)
            F[j] = self.beta[:j] @ (sq[:-1] - sq[1:])
        self.F = F

    def _interp(self, j, u):
        """F_j at u (arrays of the same shape)."""
        x = np.sqrt(np.clip(u / self.R[j], 0.0, 1.0))
        t = x * (self.nx - 1)
        i0 = np.minimum(t.astype(int), self.nx - 2)
        w = t - i0
        return self.F[j, i0] * (1.0 - w) + self.F[j, i0 + 1] * w

    def tau(self, r, mu, layer):
        """Slant optical path to the TOA (broadcast arrays)."""
        r, mu, layer = np.broadcast_arrays(r, mu, layer)
        R, beta = self.R, self.beta
        rmu = r * mu
        b2 = np.maximum(r * r - rmu * rmu, 0.0)
        uL = np.sqrt(np.maximum((R[layer] - r) * (R[layer] + r)
                                + rmu * rmu, 0.0))
        up = self._interp(layer, uL) + beta[layer] * (uL - np.abs(rmu))
        out = up
        down = mu < 0
        if np.any(down):
            b = np.sqrt(b2[down])
            hidden = b <= R[-1]
            # layer containing the tangent point: R_{t+1} <= b < R_t
            t = np.clip(np.searchsorted(-R, -b, side="right") - 1, 0,
                        beta.size - 1)
            ut = np.sqrt(np.maximum((R[t] - b) * (R[t] + b), 0.0))
            tan = self._interp(t, ut) + beta[t] * ut
            # from the point down to the tangent point (tan - up), then up
            # to the TOA (tan)
            val = 2.0 * tan - up[down]
            out = out.copy()
            out[down] = np.where(hidden, np.inf, val)
        return out


def _slant_table(profile, re, nx=2001):
    """Cached :class:`_SlantTable` of a profile."""
    cache = profile.__dict__.setdefault("_slant_cache", {})
    key = (float(re), int(nx))
    if key not in cache:
        cache[key] = _SlantTable(profile, re, nx)
    return cache[key]


def _sun_tau(profile, pts, layer, s, re, exact):
    """Slant optical path of the solar beam from the points ``pts`` (Q, 3)
    of the layers ``layer`` (Q,), for the solar directions ``s`` (A, 3):
    (A, Q)."""
    if exact:
        return slant_optical_depth(pts[None, :, :], s[:, None, :], profile,
                                   re)
    r = np.linalg.norm(pts, axis=1)                          # (Q,)
    mu = (s @ pts.T) / r[None, :]                            # (A, Q)
    return _slant_table(profile, re).tau(r[None, :], mu, layer[None, :])


def _gauss(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (x + 1.0), 0.5 * w


def single_scattering(profile, sza, vza, raa, geometry="spherical",
                      angles_at="toa", re=RE_EARTH, ngauss=8, max_dtau=0.05,
                      e0=np.pi, exact=False):
    """Single scattering radiance I at the TOA (black surface).

    Parameters
    ----------
    profile : Profile
    sza, vza : float
        Solar and viewing zenith angles (degrees) at the anchor point, see
        the module conventions.
    raa : float or array
        Relative azimuth(s) (degrees, SOS-ABS convention); the result has
        the shape of ``raa``.
    geometry : {"spherical", "plane", "pss"}
        Exact spherical shell, plane-parallel, or classical
        pseudo-spherical (solar attenuation in the spherical shell along
        the vertical of the sensor, plane-parallel viewing path).
    angles_at : {"toa", "boa"}
        Anchor point of the angles: the sensor at the TOA or the ground
        point seen by the sensor. Plane-parallel: no difference.
    re : float
        Earth radius (km).
    ngauss, max_dtau : quadrature along the line of sight (spherical and
        pss): ``ngauss`` Gauss points per segment, segments split so that
        each crosses at most ``max_dtau`` of optical thickness.
    e0 : float
        Solar irradiance (pi: normalised radiance pi L / E0).
    exact : bool
        Slant paths of the solar beam by ray / shell intersections
        (:func:`slant_optical_depth`, cost proportional to the number of
        layers) instead of the tabulated ones (:class:`_SlantTable`,
        computed once per profile and Earth radius; default).

    Returns
    -------
    float or array
        ``I1`` in the units of ``e0`` (sr-1).
    """
    raa_arr = np.atleast_1d(np.asarray(raa, dtype=float))
    if geometry == "plane":
        out = _ss_plane(profile, sza, vza, raa_arr, e0)
    elif geometry == "pss":
        out = _ss_pss(profile, sza, vza, raa_arr, re, ngauss, max_dtau, e0,
                      exact)
    elif geometry == "spherical":
        out = _ss_spherical(profile, sza, vza, raa_arr, angles_at, re,
                            ngauss, max_dtau, e0, exact)
    else:
        raise ValueError("geometry: spherical, plane or pss")
    return out[0] if np.ndim(raa) == 0 else out.reshape(np.shape(raa))


def _phase_sca(profile, mu_scat, coef):
    """sum_k coef_k (N,) P11_k(mu_scat) -> (A, N) for mu_scat (A,)."""
    return sum(profile.phase[k](mu_scat)[:, None] * coef[k][None, :]
               for k in profile.phase)


def _ss_plane(profile, sza, vza, raa, e0):
    """Analytic layer-by-layer plane-parallel single scattering."""
    mus, muv = np.cos(np.radians(sza)), np.cos(np.radians(vza))
    mu_scat = np.cos(np.radians(scattering_angle(sza, vza, raa)))
    m = 1.0 / mus + 1.0 / muv
    tau = profile.tau_levels
    dtau = profile.dtau_ext
    # int over the layer of (dtau_sca / dtau) exp(-t m) dt / muv
    with np.errstate(invalid="ignore", divide="ignore"):
        frac = np.where(dtau > 0, -np.expm1(-dtau * m) / (dtau * m), 1.0)
    weight = np.exp(-tau[:-1] * m) * frac / muv               # (N,)
    p_sca = _phase_sca(profile, mu_scat, profile.dtau_sca)    # (A, N)
    return e0 / (4.0 * np.pi) * (p_sca @ weight)


def _segments(profile, a, d, t_end, re, ngauss, max_dtau):
    """Quadrature points along ``a + t d``, t in [0, t_end].

    Returns the abscissae t (Q,), weights (Q,), layer index (Q,) and the
    optical depth from ``a`` (Q,) along the path.
    """
    radii = re + profile.z
    b = np.dot(a, d)
    cc = np.dot(a, a) - radii ** 2
    disc = b * b - cc
    sq = np.sqrt(np.maximum(disc, 0.0))
    cross = np.concatenate([(-b - sq)[disc > 0], (-b + sq)[disc > 0]])
    cross = cross[(cross > 0) & (cross < t_end)]
    knots = np.unique(np.concatenate([[0.0, t_end], cross]))
    x, w = _gauss(ngauss)
    beta_ext = profile.beta_ext
    t0, t1 = knots[:-1], knots[1:]
    dt = t1 - t0
    tm = 0.5 * (t0 + t1)
    rm = np.sqrt(np.dot(a, a) + 2.0 * tm * b + tm * tm)        # |a + tm d|
    layer = np.clip(np.searchsorted(-radii, -rm) - 1, 0, beta_ext.size - 1)
    be = beta_ext[layer]
    tau_start = np.concatenate([[0.0], np.cumsum(be * dt)[:-1]])
    # sub-segments crossing at most max_dtau of optical thickness
    nsub = np.maximum(1, np.ceil(be * dt / max_dtau).astype(int))
    seg = np.repeat(np.arange(dt.size), nsub)
    first = np.repeat(np.cumsum(nsub) - nsub, nsub)
    j = np.arange(seg.size) - first                            # rank in seg
    width = dt[seg] / nsub[seg]
    start = t0[seg] + j * width
    tq = (start[:, None] + x[None, :] * width[:, None]).ravel()
    wq = (w[None, :] * width[:, None]).ravel()
    lq = np.repeat(layer[seg], x.size)
    sq = np.repeat(seg, x.size)
    taus = tau_start[sq] + be[sq] * (tq - t0[sq])
    return tq, wq, lq, taus


def _ss_pss(profile, sza, vza, raa, re, ngauss, max_dtau, e0, exact=False):
    """Pseudo-spherical single scattering: spherical solar path from the
    vertical of the sensor, plane-parallel viewing path."""
    muv = np.cos(np.radians(vza))
    mu_scat = np.cos(np.radians(scattering_angle(sza, vza, raa)))
    # quadrature along the vertical of the sensor, from the TOA down
    a = np.array([0.0, 0.0, re + profile.ztoa])
    d = np.array([0.0, 0.0, -1.0])
    t, w, layer, tau = _segments(profile, a, d, profile.ztoa - profile.zbot,
                                 re, ngauss, max_dtau)
    s = np.array([np.sin(np.radians(sza)), 0.0, np.cos(np.radians(sza))])
    pts = a[None, :] + t[:, None] * d[None, :]
    tsun = _sun_tau(profile, pts, layer, s[None, :], re, exact)[0]
    weight = w * np.exp(-tsun - tau / muv) / muv               # (Q,)
    p_sca = _phase_sca(profile, mu_scat, profile.beta_sca)     # (A, N)
    return e0 / (4.0 * np.pi) * (p_sca[:, layer] @ weight)


def _ss_spherical(profile, sza, vza, raa, angles_at, re, ngauss, max_dtau,
                  e0, exact=False):
    """Exact spherical-shell single scattering, vectorised over azimuth.

    Frame of the anchor point: z along its vertical, the line of sight in
    the (x, z) plane; the sun is rotated by the relative azimuth:
    ``s = (sin ts cos raa, sin ts sin raa, cos ts)`` points to the sun,
    ``v = (-sin tv, 0, cos tv)`` is the direction of propagation of the
    observed light, so that ``cos(Theta) = -s.v`` follows the SOS-ABS
    convention.
    """
    ts, tv, ph = np.radians(sza), np.radians(vza), np.radians(raa)
    if angles_at == "toa":
        anchor_alt = profile.ztoa
    elif angles_at == "boa":
        anchor_alt = profile.zbot
    else:
        raise ValueError("angles_at: toa or boa")
    anchor = np.array([0.0, 0.0, re + anchor_alt])
    s = np.stack([np.sin(ts) * np.cos(ph), np.sin(ts) * np.sin(ph),
                  np.full(ph.shape, np.cos(ts))], axis=-1)        # (A, 3)
    v = np.array([-np.sin(tv), 0.0, np.cos(tv)])
    mu_scat = -(s @ v)

    rtoa = re + profile.ztoa
    rbot = re + profile.zbot
    # sensor position A: intersection of the line of sight with the TOA
    if angles_at == "toa":
        a = anchor
    else:
        b = np.dot(anchor, v)
        c = np.dot(anchor, anchor) - rtoa ** 2
        a = anchor + (-b + np.sqrt(b * b - c)) * v
    # march from A along -v until the ground, or back to the TOA (limb)
    d = -v
    b = np.dot(a, d)
    disc = b * b - (np.dot(a, a) - rbot ** 2)
    if disc > 0 and -b - np.sqrt(disc) > 0:
        t_end = -b - np.sqrt(disc)
    else:
        t_end = -2.0 * b if b < 0 else 0.0
    if t_end <= 0:
        return np.zeros(ph.shape)
    t, w, layer, tau_view = _segments(profile, a, d, t_end, re, ngauss,
                                      max_dtau)
    pts = a[None, :] + t[:, None] * d[None, :]                   # (Q, 3)
    tsun = _sun_tau(profile, pts, layer, s, re, exact)           # (A, Q)
    att = w[None, :] * np.exp(-tsun - tau_view[None, :])          # (A, Q)
    p_sca = _phase_sca(profile, mu_scat, profile.beta_sca)        # (A, N)
    return e0 / (4.0 * np.pi) * np.einsum("aq,aq->a", p_sca[:, layer], att)


# ---------------------------------------------------------------------------
# IPSS
# ---------------------------------------------------------------------------


def ipss_factor(profile, sza, vza, raa, angles_at="toa", re=RE_EARTH,
                geometry="spherical", base="plane", weights=None, **kw):
    """Correction factor ``I1_ss / I1_base`` of Eq. 7a (Zhai and Hu 2022).

    Parameters
    ----------
    profile : Profile or sequence of Profile
        A sequence gives the terms of a k-distribution (CKD) whose
        radiances the host code sums with ``weights``: the factor is then
        ``sum_k w_k I1_ss,k / sum_k w_k I1_base,k``, i.e. the IPSS
        assumption (same ratio of total to single scattering in both
        geometries) applied to the weighted sum.
    sza : float
        Solar zenith angle (degrees).
    vza, raa : float or 1-D array
        Viewing zenith angles and relative azimuths (degrees); a negative
        VZA is taken as the azimuth ``raa + 180``.
    angles_at, re, **kw : see :func:`single_scattering`.
    geometry : {"spherical", "pss"}
        Numerator: exact spherical single scattering (IPSS) or classical
        pseudo-spherical one (diagnostics).
    base : {"plane", "pss"}
        Geometry of the host-code run whose radiance is multiplied by the
        factor: plane-parallel, or pseudo-spherical attenuation of the
        direct solar beam (SOS-ABS ``-SOS.Spherical 1``, OSOAA
        ``-ATM.Spherical 1``). The denominator is the single scattering of
        that geometry, computed with the same integrator.
    weights : sequence of float, optional
        Weights of the profiles (default: equal weights).

    Returns
    -------
    array (nvza, nraa)
        The single scattering of the denominator uses the angles of the
        anchor point, as the host code does.
    """
    if base not in ("plane", "pss"):
        raise ValueError("base: plane or pss")
    profiles = [profile] if isinstance(profile, Profile) else list(profile)
    if weights is None:
        weights = np.ones(len(profiles))
    weights = np.asarray(weights, dtype=float)
    if weights.shape != (len(profiles),):
        raise ValueError("one weight per profile")
    vza = np.atleast_1d(np.asarray(vza, dtype=float))
    raa = np.atleast_1d(np.asarray(raa, dtype=float))
    out = np.empty((vza.size, raa.size))
    for i, v in enumerate(vza):
        phi = raa + 180.0 if v < 0 else raa
        i_pp = i_ss = 0.0
        for w, p in zip(weights, profiles):
            i_pp = i_pp + w * single_scattering(p, sza, abs(v), phi,
                                                geometry=base, re=re, **kw)
            i_ss = i_ss + w * single_scattering(
                p, sza, abs(v), phi, geometry=geometry,
                angles_at=angles_at, re=re, **kw)
        with np.errstate(invalid="ignore", divide="ignore"):
            out[i] = np.where(i_pp > 0, i_ss / i_pp, np.nan)
    return out


def ipss(factor, I_pp, Q_pp=None, U_pp=None, V_pp=None):
    """IPSS Stokes vector from the plane-parallel one (Eq. 7).

    ``I = I_pp * factor``; Q, U and V keep their ratios to I (Eq. 7b-d),
    i.e. they are multiplied by the same factor.
    """
    out = [np.asarray(I_pp) * factor]
    for x in (Q_pp, U_pp, V_pp):
        if x is not None:
            out.append(np.asarray(x) * factor)
    return out[0] if len(out) == 1 else tuple(out)
