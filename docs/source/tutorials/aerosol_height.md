# Height of the aerosol layer: elevated dust and absorbing aerosols

Atmospheric correction look-up tables usually fix the shape of the aerosol profile. The GRS / hGRS
TOA table (`toa_lut_opac_wind_v3`, OSOAA runs) and the SOS-ABS tutorial {doc}`opac_aerosol_luts` use
$\tau_a(z) \propto \exp(-z/2\ \mathrm{km})$: most of the aerosols sit in the boundary layer, below
most of the molecules. Saharan dust, however, often travels above the boundary layer: comparisons
with the EarthCARE lidar (ATLID) put the dust layers mostly between 3 and 5 km
([AMT 19, 5843, 2026](https://amt.copernicus.org/articles/19/5843/2026/);
[egusphere-2026-1490](https://egusphere.copernicus.org/preprints/2026/egusphere-2026-1490/egusphere-2026-1490.pdf)),
and the PACE polarimeters now retrieve the aerosol layer height together with the absorption of the
fine and coarse modes ([egusphere-2026-5990](https://egusphere.copernicus.org/preprints/2026/egusphere-2026-5990/)).

This page measures how much the height of the layer changes the TOA reflectance, for fine and coarse,
absorbing and non-absorbing aerosols, and what it does to the water reflectance retrieved with the
exponential profile of the table.

## Set-up

Everything but the aerosol profile is the set-up of {doc}`opac_aerosol_luts` (and of the GRS table):

| | |
|---|---|
| molecules | Rayleigh optical thickness of Bodhaine et al. (1999) at 1015.2 hPa, scale height 8 km, no gas (`-AP.AbsProfile.Type 7`) |
| aerosols | OPAC models, MOPSMAP scattering matrices, RH 70 % (`-AER.Model 4`, no truncation), same AOT(550) for every profile |
| surface | rough sea (Cox-Munk, 2 m s$^{-1}$), black water, diffuse field only (`-SOS.DirectSurf 0`) |
| angles | 60 Gauss angles, azimuth step 5°, polarised radiative transfer |
| grid | 400, 450, 500, 550, 650, 850 nm; AOT(550) 0.1, 0.3, 0.6, 1.0; SZA 20°, 40°, 60° |

Three aerosol profiles at the same AOT:

| name | profile | SOS-ABS options |
|---|---|---|
| `exp2` | $\exp(-z/2\ \mathrm{km})$, the profile of the GRS table (reference) | `-AP.AerProfile.Type 1 -AP.AerHS.HA 2` |
| `bl0-2` | homogeneous layer 0-2 km (boundary layer) | `-AP.AerProfile.Type 2 -AP.AerLayer.Zmin 0 -AP.AerLayer.Zmax 2` |
| `el3-5` | homogeneous layer 3-5 km (elevated dust) | `-AP.AerProfile.Type 2 -AP.AerLayer.Zmin 3 -AP.AerLayer.Zmax 5` |

With `-AP.AerProfile.Type 2`, the aerosols are mixed with the molecules between `Zmin` and `Zmax`,
with pure molecular layers above and below (see {doc}`../parameters`).

Four OPAC models cover fine and coarse modes, absorbing and (almost) non-absorbing:

| model | mode | absorption |
|---|---|---|
| DESE (desert) | coarse | absorbing in the blue (single scattering albedo 0.80 at 400 nm, 0.93 at 850 nm) |
| MACL (maritime clean) | coarse | non-absorbing (0.995) |
| URBA (urban) | fine | strongly absorbing (0.75 to 0.68) |
| WASO (water soluble) | fine | weakly absorbing (0.98 to 0.94) |

```{figure} figures/aerosol_height_setup.png
:width: 100%

(a) The three aerosol profiles, normalised to the same AOT. (b) Single scattering albedo of the four
OPAC models.
```

The 864 runs take about 45 minutes with 8 runs in parallel (script `python/tools/dust_height_test.py`,
see [Reproducing](aerosol-height-reproducing)).

## TOA reflectance

```{figure} figures/aerosol_height_toa.png
:width: 100%

TOA reflectance $\rho_{TOA} = \pi L / (E_0 \cos\theta_s)$ of the two layers relative to the exponential
profile, SZA 40°, VZA 30°, relative azimuth 90° (side view, away from the sun glint).
```

Relative difference with the exponential profile (%), AOT(550) 0.3 / 1.0, same geometry:

| model | SSA (450 nm) | 0-2 km, 400 nm | 0-2 km, 850 nm | 3-5 km, 400 nm | 3-5 km, 850 nm |
|---|---|---|---|---|---|
| DESE | 0.85 | +1.3 / +4.3 | −1.0 / −0.2 | **−2.9 / −6.0** | −1.0 / −0.3 |
| MACL | 1.00 | −0.3 / −0.2 | −1.3 / −0.4 | −0.1 / +0.1 | −0.9 / −0.1 |
| URBA | 0.75 | +2.2 / +6.5 | −0.7 / −0.8 | **−4.3 / −7.1** | −1.7 / −2.3 |
| WASO | 0.98 | −0.1 / +0.2 | −0.8 / −0.8 | −0.4 / −0.9 | −0.6 / −0.7 |

- **Absorption decides, not the size of the particles.** For the non- or weakly absorbing models (MACL,
  WASO), fine or coarse, the height of the layer changes the TOA reflectance by less than 1.3 %. For the
  absorbing models (DESE, URBA), it changes the blue by several percent.
- **An elevated absorbing layer darkens the blue.** Above most of the molecules, the layer absorbs part of
  the Rayleigh radiance scattered below it, on its way up, and part of the solar beam before it reaches
  the molecules. In the boundary layer, the same aerosols are below most of the molecules, and the TOA
  reflectance is higher than with the exponential profile.
- The effect grows towards the blue, with the Rayleigh optical thickness and, for DESE, with the
  absorption of the dust; it is small at 850 nm, where there are few molecules.

## Error on the water reflectance

An atmospheric correction with the exponential table typically fixes the aerosol load in the near
infrared and extrapolates the aerosol radiance to the visible. The simplest version is used here: the
AOT is fitted at 850 nm on the `exp2` table, which gives the path reflectance at the other wavelengths;
over the black ocean of the simulations, the difference with the TOA reflectance of the true profile is
the error made on the water reflectance $\rho_w = \pi R_{rs}$.

```{figure} figures/aerosol_height_rhow.png
:width: 100%

Error on $\rho_w$ at 400 and 450 nm when the AOT is fitted at 850 nm with the exponential profile,
SZA 40°, VZA 30°, relative azimuth 90°. The fitted AOT is within 2 % of the true one (3 % for URBA
in the 3-5 km layer): the error comes from the profile, not from the aerosol load.
```

The error depends on the geometry. Error on $\rho_w$ ($\times 10^{-3}$) at 400 / 450 nm for the 3-5 km
layer:

| model | SZA | VZA / azimuth | AOT(550) 0.1 | AOT(550) 0.3 |
|---|---|---|---|---|
| DESE | 20° | nadir | −1.8 / −0.9 | −4.0 / −2.0 |
| DESE | 40° | 30° / 90° | −2.0 / −1.0 | −4.7 / −2.3 |
| DESE | 60° | 30° / 90° | −2.7 / −1.4 | −6.3 / −3.3 |
| DESE | 60° | 45° / 135° | −5.1 / −3.0 | −12.0 / −7.2 |
| URBA | 40° | 30° / 90° | −3.2 / −1.8 | −7.0 / −3.8 |
| URBA | 60° | 45° / 135° | −8.5 / −5.4 | −18.0 / −11.6 |

- With elevated dust, the water reflectance is **underestimated** in the blue: about $-2 \times 10^{-3}$ at
  400 nm already at AOT 0.1, $-4$ to $-12 \times 10^{-3}$ at AOT 0.3 depending on the air mass. In clear
  waters ($\rho_w(400) \approx 0.02$-$0.04$) this is 10 to 30 % at AOT 0.3; in dark or turbid waters it
  can give negative reflectances in the blue.
- With the dust in the boundary layer, the sign is reversed and the error is about half as large
  ($+2.2 \times 10^{-3}$ at 400 nm, AOT 0.3, for DESE).
- The error grows with the solar and viewing zenith angles, with the path through the layer.
- For the non-absorbing models, the error stays below $0.5 \times 10^{-3}$ (MACL) and $1.7 \times 10^{-3}$
  (WASO, AOT 1).

## Limits

- **OPAC dust absorbs more in the blue than most measured Saharan dust.** DESE has a single scattering
  albedo of 0.80 at 400 nm and 0.85 at 450 nm, against about 0.90-0.93 at 440 nm in AERONET retrievals.
  The errors for real dust are probably about one half to two thirds of the DESE values.
- Black water, no gas, plane-parallel atmosphere (see {doc}`../spherical_shell` for the correction of
  the Earth's curvature, which also depends on the profile).
- Two layer heights only, each 2 km thick; one wind speed.
- The fit at one near-infrared wavelength is the simplest correction. A correction that fits the
  aerosol model too (several wavelengths) can compensate part of the error with a wrong model.

(aerosol-height-reproducing)=
## Reproducing

```bash
cd python/tools
python dust_height_test.py check                       # 3 runs, timing and values
runjob -m 12G -n dust-height -- python dust_height_test.py run 8
python dust_height_test.py assemble                    # -> dust_height_test.nc
python dust_height_test.py figures                     # figures and tables of this page
```

The runs are made in parts (one per model, profile and wavelength) that are kept when the job is
stopped and restarted. A part is not written if a run fails or returns NaN.

```{note}
The aerosol layers (`-AP.AerProfile.Type 2`) need the fix of `SOS_PROFILE` of December 2026
(commit `bdd6820`). Before it, the top of the profile was used before being set, and every run that read
the surface matrix file from the cache (as {func}`sosabs.build_lut` does) returned NaN without an error.
Look-up tables made with aerosol layers before this fix should be checked for NaN.
```
