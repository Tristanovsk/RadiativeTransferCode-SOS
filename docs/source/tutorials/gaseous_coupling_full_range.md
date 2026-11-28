# Gaseous coupling over 364-2500 nm: results

This page summarises the follow-up of the tutorial {doc}`gaseous_coupling`, which tested the
**decoupled** gaseous transmittance of [RadCalNet-OC](https://github.com/Tristanovsk/radcalnet_oc) on
five absorption windows of 684-990 nm, with one water vapour column and two solar angles. The study was
extended with SOS-ABS to the whole spectral range of the CKD coefficients (364-2500 nm), to the water
vapour column, the solar angle and the aerosol load, and a photon path-length model of the coupling was
fitted. The simulations and the analysis are in RadCalNet-OC
(`scripts/sos_abs_coupling`, notebook `notebook/research/radcalnet_oc_gaseous_coupling_350_2500nm.ipynb`);
the figures below are taken from that notebook.

## Simulation sets

All sets are made with {func}`sosabs.build_lut` (script `make_luts.py` of RadCalNet-OC): TOA field with
and without absorption (CKD 5 cm$^{-1}$), over a rough sea (Cox-Munk, 5 m s$^{-1}$) plus a Lambertian
reflector of albedo $\rho$ standing for the water-leaving signal, and the direct-beam transmittance
versus air mass.

| set | spectral range | grid | status |
|---|---|---|---|
| v1 | 5 windows of 684-990 nm | H$_2$O 2 g cm$^{-2}$, SZA 30° and 60°, AOT(550) 0.05 and 0.2 | tutorial {doc}`gaseous_coupling` |
| v2 | 684-990 nm | H$_2$O 0.5-4 g cm$^{-2}$, SZA 20-70°, AOT(550) 0.05-0.4 | done |
| v3 | 364-2500 nm outside 684-990 nm, absorbing CKD intervals ($0.02 < T_g < 0.99$ for $m = 2$) | as v2 | done |
| v4 | wavelengths of v2 + v3 | OPAC aerosols (MOPSMAP phase matrices) and one condition changed at a time: aerosol model and scale height, gas profile, pressure, polarisation, wind, direct glint | nominal set done; O$_2$-A variants done (755-774 nm, see below), other variants to run |
| v5 | saturated cores of the H$_2$O 1380 and 1880 nm bands, skipped by v3 ($T_g < 0.02$): 88 CKD intervals of 1344-1471 and 1801-1964 nm, one out of two | as v3 | done |
| O$_2$-A line-resolved | 259 wavelengths of 755-774 nm, monochromatic (one wavenumber per 1 cm$^{-1}$ interval, 4 sample sets) | v4 nominal settings, SZA 20/45/70°, AOT(550) 0.05/0.2 | done |

Atmosphere of v1-v3: WMO maritime aerosols (scale height 2 km), US62 profiles, 1013 hPa, scalar radiative
transfer. Together, v2 and v3 give 678 absorbing channels in 19 windows.

### Notes on running SOS-ABS for these sets

- The CKD coefficients (`fic/COEFF_CKD/ckd_5cmm1.nc`) start at 364 nm.
- The simulated wavelengths are the centres of the 5 cm$^{-1}$ CKD intervals and avoid the edges of the
  250 cm$^{-1}$ CKD files, where SOS-ABS stops (`ERROR_3500`, e.g. 1.6 µm = 6250 cm$^{-1}$).
- The direct-transmittance runs need `-SURF.Alb 0` even without a surface (`ERROR_2401` otherwise).
- With external aerosol data (`-AER.Model 4`, see {doc}`opac_aerosol_luts`), `-AER.Waref` must equal
  `-SOS_Main.Wa`: the runs are made wavelength by wavelength, with the AOT at the wavelength computed from
  the OPAC extinction.
- The Mie and surface-matrix cache is shared by all the workers; the surface matrices are cached per solar
  zenith angle (LUTs made with older `sosabs` versions, which reused them across angles, must be rebuilt).
- The v4 variants can be restricted to one absorption band with the options `--wl-range=LO,HI` and
  `--variant-subsample=1` of `make_luts.py` (e.g. the O$_2$-A variants:
  `--variants=ha05,ha1,ha4,aer_ARCT_rh70,polar --wl-range=755,774 --variant-subsample=1`).
- **Line-resolved runs.** SOS-ABS has no line-by-line mode, but a monochromatic run can be made through its CKD
  files: in a *shadow root* of SOS-ABS (symbolic links to the installation, with `fic/COEFF_CKD/1cmm1`
  replaced, passed as `root` / `$SOS_ABS_ROOT`), the file of each 1 cm$^{-1}$ interval has one term
  ($a = 1$) whose $k(P, T)$ is the line cross section at one wavenumber of the interval, and the other gases
  are set to no absorption. A run at the wavelength of the sample is then monochromatic, with the exact
  correlation of $k$ between the levels. A second shadow root with the original coefficients of the absorber
  alone gives the CKD result on the same intervals (script `o2a_lbl_reference.py` of RadCalNet-OC, HITRAN
  2012 O$_2$ Voigt cross sections, wings cut at 50 half-widths).
- The vertical distribution of the water vapour for a given column is set with `-AP.AbsProfile.Type` (1-6,
  see {doc}`../parameters`) and the column with `-AP.H2O`: the profile shape is kept and rescaled.

## Gaseous absorption over 364-2500 nm

```{figure} figures/coupling_full_absorption_350_2500nm.png
:width: 100%

Direct-beam transmittance of each gas for an air mass of 2 (RadCalNet-OC gaseous table, 2 g cm$^{-2}$ of
water vapour), with the windows of the study (grey: the 684-990 nm windows of the tutorial) and the
simulated wavelengths.
```

## Effective path lengths

As in the tutorial, the effective transmittance of each term (path reflectance $R_{atm}$, water-leaving term,
downwelling irradiance $E_d$) is converted into an effective air mass $m^*$, and $\eta = m^*/m$ measures the
coupling ($\eta = 1$: decoupled model exact).

```{figure} figures/coupling_full_eta_350_2500nm.png
:width: 100%

$\eta$ of the three terms per channel (median and spread over the conditions), coloured by the class of
the absorber vertical distribution.
```

- The result of 684-990 nm holds over the whole range. The **path reflectance** sees a fraction of the
  geometric air mass: $\eta_{atm}$ = 0.41 (940 nm) to 0.87 (2150 nm) in median in the H$_2$O bands, 0.48
  (O$_2$-A R branch) to 0.89 (CH$_4$ 2300 nm) for the well-mixed gases, with an IQR of 0.2-0.3.
  $\eta_{atm}$ increases with wavelength beyond 1000 nm (less scattering below the absorbers).
- Two exceptions: O$_3$ (stratospheric, above the scatterers, $\eta_{atm}$ = 1.00) and the weak CO$_2$
  1600 nm band ($\eta_{atm}$ = 1.04), for which the decoupled model is already close to exact.
- The **water-leaving term and the irradiance** see 1-5 % more than the direct beam
  ($\eta$ = 1.04-1.05 below 1000 nm, 1.01-1.03 beyond 1100 nm).

## Error of the decoupled model

- **Channel level** (5 cm$^{-1}$), path reflectance: 5-16 % of the signal in median (95th percentile
  22-38 %) in the strong H$_2$O bands (720, 820, 900, 940, 1130, 1380, 1880, 2450 nm), 1.5-4.4 % in the
  O$_2$ and CO$_2$ 2010 nm bands, below 1 % for O$_3$, CO$_2$ 1600, CH$_4$ 1660 and the 1000 nm H$_2$O wing.
  Water-leaving term and irradiance: 0.1-0.6 % (95th percentile < 1.7 %).
- **Band level** (error of the absorption depth of the band): 45-48 % for OLCI Oa19 / Oa20 and MSI B9,
  29-34 % for OCI 1038 and the cirrus bands (MSI B10, OLI B9, OCI 1378), 21-29 % for Oa13, Oa15 and Oa21,
  6-13 % in the SWIR (1240-2260 nm), 3-6 % for MSI B3 and B4 (O$_3$). Weighted by the absorption depth, the
  band path reflectance is underestimated by 31-34 % (Oa20, B9, cirrus bands), 15 % (Oa13, Oa19), 4.7 %
  (Oa15) and below 2 % elsewhere; the irradiance by 0.2-3 % of the absorption, i.e. < 0.5 % of the signal.

## Photon path-length model

The coupling of each term is described by a Gamma distribution of the absorber paths of the photons, of
mean $\eta m$ and relative variance $s^2$ (`ppld` model of RadCalNet-OC, 8 coefficients per window and term,
57 models fitted in 5 min).

```{figure} figures/coupling_full_ppld_coefficients.png
:width: 100%

Fitted $\eta$ (for $m$ = 2, AOT(550) 0.1, 2 g cm$^{-2}$ of water vapour) and $s^2$ of each window and term.
```

- The model reduces the channel error of the path reflectance to 0.4-3.2 % in median (95th percentile
  1-9 %), and that of the water-leaving term and of the irradiance to < 0.07 % (95th percentile < 0.25 %).
- Band level, decoupled → `ppld`, median [95th percentile], % of the absorption: Oa13 20.9 → 2.2 [6.2],
  Oa15 21.7 → 4.8 [13.8], Oa19 47.8 → 7.9 [19.6], Oa20 44.8 → 6.2 [18.0], MSI B9 44.7 → 6.1 [17.9], cirrus
  bands 29-33 → 5.4-6.1 [19], OCI 1038 34.3 → 9.0, MSI B12 9.0 → 5.3, OCI 2130 10.2 → 6.8, MSI B3 / B4
  3.1 / 6.4 → 1.6 / 3.2; irradiance ≤ 3 → ≤ 0.5 %.
- The residual band TOA error of the path reflectance is 4.6-6.1 % in the 940 nm and cirrus bands,
  1.0-2.6 % in Oa13 / Oa15 / Oa19, < 1 % elsewhere. The gain is small where the absorption is weak and spread
  over a window (Oa21, VIIRS M8, the 1600 nm bands, all with an absorption depth < 5 %).

```{figure} figures/coupling_full_band_error_10nm.png
:width: 100%

Absorption-depth error (median and 95th percentile over the conditions) of Gaussian bands of 10 nm FWHM
across the range, decoupled and photon path-length models.
```

**Robustness.** Refitted without the water vapour column 4 g cm$^{-2}$ (resp. the solar zenith angle 70°)
and evaluated on it, the channel error of the path reflectance increases by at most 0.1 point (resp. 0.5
point, H$_2$O 2450 nm): the model extrapolates in water vapour and geometry. A single model per absorber
class is **not** sufficient (it doubles the error in the SWIR H$_2$O bands): one model per window is needed.

**O$_3$ Chappuis band.** The fitted $\eta_{atm}$ (1.15) and $s^2$ (3.4) are at the limit of the model; the
10 nm bands of 470-520 nm are worse than with the decoupled model. The O$_3$ window should keep the decoupled
model for the path reflectance.

## Absorption tables: SOS-ABS CKD against REPTRAN

The coupling corrections are relative and transfer to another code only as far as the absorption tables
agree.

```{figure} figures/coupling_full_absorption_tables.png
:width: 100%

Absorption depth $1 - T_g$ for $m = 2$ and 2 g cm$^{-2}$ of water vapour: RadCalNet-OC (REPTRAN) against the
CKD of SOS-ABS on the sampled 5 cm$^{-1}$ intervals.
```

The two agree within 10 % in the O$_3$, O$_2$-A, H$_2$O 820 / 940 / 1000, O$_2$ 1270, CO$_2$, CH$_4$ 2300 and
H$_2$O 2450 nm windows. REPTRAN is 25-40 % larger in the H$_2$O 720, 900, 1880, 2150 nm and CH$_4$ 1660 nm
windows, 70 % larger in O$_2$-B (a line-by-line O$_2$ agreed within 2 % in the 684-990 nm study), and
**one third smaller in the H$_2$O 1380 nm window** (cirrus bands). These differences exceed the coupling
residual in several windows.

## O$_2$-A: line-resolved reference and sensitivity

The O$_2$-A coupling was checked because an EnMAP closure over dark water (hyperspectral GRS) found the
763.7 nm band shallower than predicted by the line-by-line O$_2$ with the path-length coupling. The coupling is
measured by $f_{path} = T_{atm} / T_{dir}$, the path transmittance of the diffuse path reflectance over the
two-way direct transmittance, in Gaussian bands of 763.7 nm / 8.8 nm (EnMAP) and 764.9 nm / 10 nm (PRISMA).

**CKD against line-resolved SOS-ABS.** The `ppld` table, fitted on the CKD runs, under-predicts the
line-resolved $f_{path}$ by 0.038 (median, EnMAP band) and the CKD $f_{path}$ by 0.030. The CKD of SOS-ABS
therefore holds for the scattered light in the O$_2$ lines; the real coupling is slightly stronger than the table,
which is the opposite sign to the EnMAP gap.

**v4 variants** against the nominal set (EnMAP band, AOT(550) 0.05 / 0.2), $f_{path}$ = 1.21 / 1.14 in the
nominal set:

| variant | change | $\Delta f_{path}$ |
|---|---|---|
| ha05 | aerosol scale height 0.5 km | -0.009 / -0.019 |
| ha1 | aerosol scale height 1 km | -0.005 / -0.012 |
| ha4 | aerosol scale height 4 km | +0.010 / +0.025 |
| aer_ARCT_rh70 | OPAC arctic aerosols instead of continental average | +0.002 / +0.003 |
| polar | vector radiative transfer | -0.004 / -0.007 |

The aerosol height, the aerosol model and the polarisation change $f_{path}$ by at most 0.025, far from the drop
of 0.1-0.2 the EnMAP closure would need. The absorption in the radiative transfer is not the cause of that gap
(a band deficit of the sensor of about 9 % was found over bright land, where the coupling hardly matters:
$f$ = 1.004-1.010 for an albedo of 0.2-0.3 against 1.13-1.21 over dark water). Scripts `o2a_lbl_reference.py`
and `o2a_variants_fpath.py` of RadCalNet-OC.

## Checks

**OPAC aerosols, SOS-ABS against OSOAA** (v4 atmosphere). SOS-ABS with a converted MOPSMAP file
(continental average, RH 70 %, 0.8 µm, SZA 40°) against the OSOAA run of the same TOA LUT: aerosol term
$R(\tau = 0.1) - R(0)$ within -0.6 to +3.9 % (vector) and -1.7 to +2.5 % (scalar), total TOA reflectance
within -0.55 to +1.04 %, Rayleigh -0.35 %; same result with the angles in either order.

**End to end on Sentinel-2.** The candidate full-range table (photon path-length model in the H$_2$O 1000,
1130, 1380, 1880, 2150, 2450 nm, O$_2$ 1270 and CO$_2$ 2010 nm windows) was applied to the AERONET-OC
matchups of 30 cloud-free Sentinel-2 scenes at Venise (AAOT). In the cirrus band B10 the clear-sky L1C
reflectance is 0.50 × 10$^{-3}$ (0.55 × 10$^{-3}$ for single-scattering Rayleigh above the water vapour); the
decoupled model gives 0 and the candidate table 0.20 × 10$^{-3}$ (correlation 0.73): the 1380 nm model,
fitted on the band wings, recovers 40 % of the signal in the saturated core. The other bands are unchanged
(2190 nm: +0.015 × 10$^{-3}$). The set v5 simulates these saturated cores (88 CKD intervals of 1344-1471 and
1801-1964 nm, 16 in MSI B10).

**Saturated H$_2$O cores (v5).** The H$_2$O 1380 and 1880 nm windows were refitted on v3 + v5 (154 + 88
channels; script `fullrange_v5.py`). The bias of $T_{atm}$ in the cores goes from -0.034 to -0.011 (1380 nm) and
from -0.025 to -0.005 (1880 nm), with the wings unchanged. The fit uses the effective air mass, which is
undefined where $T_{dir} = 0$, so the fully saturated samples do not enter it.

The MSI B10 path reflectance of dark water (median over the geometries) shows that the photon path-length model
cannot represent the saturated core: overall it gives 0.19 of SOS-ABS.

| AOT(550) | H$_2$O (g cm$^{-2}$) | B10, SOS-ABS (× 10$^{-3}$) | B10, refitted model |
|---|---|---|---|
| 0.05 | 0.5 | 1.43 | 0.92 |
| 0.05 | 2.0 | 1.00 | 0.12 |
| 0.05 | 4.0 | 0.87 | 0.07 |
| 0.15 | 0.5 | 2.33 | 2.02 |
| 0.15 | 2.0 | 1.47 | 0.28 |
| 0.15 | 4.0 | 1.16 | 0.14 |

```{note}
A first version of this table (before 28 November 2026) gave SOS-ABS values 5-10 times too low beyond
0.5 g cm$^{-2}$. In the analysis, the direct sunglint removed from the absorbing path,
$G\,T_{dir}(m)$, is interpolated in log space. Where $T_{dir} = 0$ (60 % of the v5 samples) this gave NaN,
and the band integral replaced it by 0. The SOS-ABS runs and the fitted table are not affected.
```

End to end on the same Sentinel-2 matchups, the refitted table gives 0.26 × 10$^{-3}$ in B10 (0.20 with the v3
fit; correlation 0.74), the other bands being unchanged. SOS-ABS itself gives 0.7-0.9 × 10$^{-3}$ at the AOT and
water vapour of the matchups (median 2.4 g cm$^{-2}$, AOT about 0.1). This is at or above the observed floor of
0.50 × 10$^{-3}$, which is real signal (5th percentile 0.47-0.50 × 10$^{-3}$ above 2.5 g cm$^{-2}$ over 325 L1C
scenes, independent of the processing baseline).

**Water vapour profile.** In the saturated core, the signal comes from the scattering above the water vapour, so
for the same column it depends on the vertical distribution of the water vapour. This was tested with SOS-ABS
runs for the six standard gas profiles (`-AP.AbsProfile.Type` 1-6, the column rescaled to 1-3 g cm$^{-2}$),
AOT(550) 0.05 and 0.15, 1320-1430 nm, sza 40°, vza < 12°, MSI B10 response of the L1C (script `b10_profiles.py`):

| Profile | 1 g cm$^{-2}$ | 2 g cm$^{-2}$ | 3 g cm$^{-2}$ |
|---|---|---|---|
| tropical | 0.85 / 1.23 | 0.75 / 1.02 | 0.69 / 0.91 |
| mid-latitude summer | 0.82 / 1.18 | 0.69 / 0.94 | 0.64 / 0.83 |
| mid-latitude winter | 0.75 / 1.05 | 0.64 / 0.84 | 0.59 / 0.74 |
| subarctic summer | 0.77 / 1.06 | 0.67 / 0.87 | 0.62 / 0.78 |
| subarctic winter | 0.71 / 0.97 | 0.61 / 0.77 | 0.55 / 0.68 |
| US standard 1962 | 0.76 / 1.06 | 0.65 / 0.85 | 0.60 / 0.74 |

(B10 × 10$^{-3}$, AOT(550) 0.05 / 0.15.) The profiles stay within about ±10 % of mid-latitude summer, so the
profile does not explain the gap between the table and the observation. On the common wavelengths, the
mid-latitude summer runs give the same values as the set v5.

**Two path distributions for the saturated cores.** The fits above describe each CKD interval by an exponential
sum recovered from its direct transmittance, and select the samples by that transmittance. In the cores
SOS-ABS writes $T_{dir} = 0$ (62 % of the v5 samples at 2 g cm$^{-2}$; at 1375 nm the three H$_2$O terms have
vertical optical depths 6.0, 14.7 and 124), so the cores never entered the fit. The fit was redone with the exact
CKD terms:
- $\tau_i$ of each H$_2$O term from the CKD tables (`sosabs.ckd`) and the mid-latitude summer profile of
  `-AP.Log`, within 0.3 % of the per-term optical thickness of the log;
- the other gases (CO$_2$, CH$_4$) as one exponential per interval;
- with both, the recomputed $T_{dir}$ matches SOS-ABS wherever it is above 10$^{-3}$ (median ratio 1.000, 5-95 %
  0.98-1.01).

A second, heavy-tailed path distribution stands for the light scattered above most of the water vapour:
$T = \sum_i a_i [(1-f)\,G(\eta x_i, s^2) + f\,G(\eta_h x_i, s_h^2)]$, with $x_i = \tau_i m$ and
$G(y, s^2) = (1 + s^2 y)^{-1/s^2}$. For a Rayleigh source above an exponential absorber, $T \propto x^{-H_w/H_R}$ at
large $x$. Here $\eta$, $s^2$ and logit($f$) are linear in $m$, AOT and $\ln U$, and $\eta_h$, $s_h^2$ in AOT
(radcalnet_oc form `ppld2`, script `core_term.py`).

| AOT(550) | H$_2$O (g cm$^{-2}$) | SOS-ABS | one distribution, refitted | two distributions |
|---|---|---|---|---|
| 0.05 | 0.5 / 2 / 4 | 1.43 / 1.00 / 0.87 | 1.17 / 0.71 / 0.55 | 1.38 / 0.99 / 0.84 |
| 0.15 | 0.5 / 2 / 4 | 2.33 / 1.47 / 1.16 | 2.49 / 1.41 / 1.06 | 2.19 / 1.41 / 1.16 |
| 0.40 | 0.5 / 2 / 4 | 4.10 / 2.14 / 1.59 | 3.31 / 1.39 / 0.91 | 3.83 / 2.02 / 1.53 |

(MSI B10 of dark water, × 10$^{-3}$, median over the geometries; the earlier table gave 0.12 at 2 g cm$^{-2}$,
AOT 0.05.) The two distributions are within 4 % of SOS-ABS at AOT 0.05-0.15 and 7 % at AOT 0.4. The channel rms
of $T_{atm}$ is 0.037 (1380 nm) and 0.043 (1880 nm) in the wings, against 0.045 for the earlier table, and
0.034 / 0.029 in the cores, with a bias of 0.003 or less.

End to end, on the same Sentinel-2 matchups (radcalnet_oc, table v6), B10 is 0.38 × 10$^{-3}$ for the
28 scenes without cirrus, against 0.50 observed (v5: 0.26; v3: 0.20; package table: 0), and 0.42 against 0.70
for all 57 scenes. The correlation with the L1C is 0.60 (v5: 0.74), and the other bands are unchanged
(2190 nm: +0.02 × 10$^{-3}$). The model is within 4 % of SOS-ABS on the sets, while SOS-ABS gives
0.7-0.9 × 10$^{-3}$ at the conditions of the matchups. The remaining gap therefore comes from the other inputs of
the simulation (REPTRAN instead of CKD absorption, aerosol model and AOT, water vapour of the matchups), not from
the coupling model.

## Recommendations and limits

- One photon path-length model per window beyond 990 nm (H$_2$O 1000, 1130, 1380, 1880, 2150, 2450 nm;
  O$_2$ 1270; CO$_2$ 2010 nm), where the gain is large and robust.
- The decoupled model for O$_3$ (at least for the path reflectance) and the CO$_2$ 1600 nm window
  ($\eta \approx 1$, error < 1 %).
- In the CH$_4$ windows the fit is made on the total transmittance: the code applying it must couple CH$_4$
  too, or drop these windows.
- Limits: maritime aerosols, US62 profiles, 1013 hPa, scalar radiative transfer, Cox-Munk 5 m s$^{-1}$,
  H$_2$O 0.5-4 g cm$^{-2}$, solar angles 20-70°, AOT(550) 0.05-0.4. The 95th percentile of the band residual
  remains 18-20 % of the absorption in the saturated H$_2$O bands (940, 1380 nm). In the O$_2$-A band, the
  aerosol height and model and the polarisation change the coupling by at most 0.025 in $f_{path}$; the other
  variants of v4 (profiles, pressure, wind, glint) and the other bands remain to be tested.
- For the path reflectance in the 1380 and 1880 nm windows, use the two-distribution model fitted on v3 + v5
  with the exact CKD terms. A single distribution gives only about 0.2 of SOS-ABS in the saturated cores, which
  limited B10 (0.26 against 0.50 × 10$^{-3}$ observed; 0.38 with the two distributions). The remaining
  difference between SOS-ABS and L1C (about 1.5×) points to the aerosol vertical profile (scale height 2 km in the
  sets).
- Where SOS-ABS writes $T_{dir} = 0$, take the CKD terms from the coefficient tables, not from the direct
  transmittance.
