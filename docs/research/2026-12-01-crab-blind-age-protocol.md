# The Crab's ages and distance from our data alone: a blind, pre-registered protocol

Written and committed on 1 December 2026, **before any measurement in this protocol was run**. The analysis code is
committed separately once it is frozen. That commit hash is recorded under "Frozen state" before unblinding. The
results section is filled in once, at unblinding, and the numbers stay as they came out.

## What is measured

1. **The expansion convergence date `t_conv`.** This is the date at which the [S II] filaments, run back at their
   present speeds, all sat at one point. It is measured from Hubble image to Hubble image, with no model of ours in
   the chain.
2. **The pulsar trace-back age `t_birth`.** This is the date at which the Crab pulsar, moving at the proper motion we
   measure ourselves, passed closest to the expansion centre from (1).
3. **The acceleration.** The filaments' present speed compared with their mean speed since `t_birth`, derived from
   (1) and (2).
4. **The expansion-parallax distance `D`.** It compares the line-of-sight velocities in our SITELLE 2022 fit with the
   angular expansion rate from (1), assuming the nebula's depth distribution is statistically like its sky
   distribution. That assumption is tested.

## Priors known before this protocol, stated so they cannot steer it

- The historical supernova of 1054 CE.
- Martin et al. 2025: `t_conv` 1105.5 ± 0.5. Nugent 1998: about 1130.
- The adopted distance of about 2.0 kpc.
- Our own model-based re-imaging (`tools/paper/crab_epoch_reimaging.py`, commit 4ad6277): `t_conv` = 1127 ± 2
  statistical from the 2000 epoch, and 1092 ± 12 from a 1.2-year forward test.

That earlier run used the same HST files. None of its numbers is used here to choose cuts, patch sizes, weights or
centres. Every choice below is fixed by reasoning about the data, written down here, and committed first. Gaia's
proper motion for the pulsar is not read until step E. No Gaia source within 3″ of the pulsar's nominal position
(RA 83.633083°, Dec +22.014500°, J2000) enters any registration.

## Data (SHA-256, first 16 hex digits)

- **HST program 8222** (PI Hester), WFPC2 WF, F673N: HLA drizzled mosaics `hst_08222_0N_wfpc2_f673n_wf_drz.fits`,
  N = 1–8, at 0.1″/px, epochs 1999.778–2002.024.
  - Hashes, N = 1–8: 12bf8f2726c0d12e, 20bdba6f9e60e62b, fe10aa1019d37162, 3e54f985ffd14ec6, be68b563b6dfe820,
    354c3b507e424ec6, f6483817abab683b, df1bbf24b9afec00.
  - Single exposures of pointing 04, for the noise nulls: `_wf_01_drz` c424189884623e6b, `_wf_02_drz`
    52b89b90eeeff82a.
- **HST program 17500**, WFC3/UVIS, F673N: `if850N040_drc.fits`, N = 1–6, at 0.0265″/px, epochs 2024.143–2024.179.
  - Hashes, N = 1–6: c1d991137c1e04fc, 25d8f00d59df8f50, a8bae735d3e6a30d, 1c26365fe4992300, 7aeb8707f82eb9ec,
    81c96829c65efad6.
- **Gaia DR3 field stars:** `gaia.csv`, 952497faefbe9054. Used only as the astrometric reference frame for
  registration, with positions propagated to each image's epoch.
- **Our SITELLE 2022 fit:** `crab2022_points.npz`, 410e708f6d86b52c. Line-of-sight velocities, line fluxes and sky
  positions at T22 = 2022.9847.
- **SVO filter curves:** HST_WFPC2-WF.F673N 5c67b102e83cf23f; HST_WFC3_UVIS1.F673N 252fed9b97e73d1f.

## Blinding

- **The sealed draws.** `tools/paper/crab_blind_age_seal.py` draws four numbers with a system-random seed and writes
  them to a sealed JSON file outside the repository. The file is never printed or opened by hand before step D. The
  numbers are:
  - `f1`, uniform in [0.85, 1.15];
  - `f2`, uniform in [0.85, 1.15];
  - `f3`, uniform in [0.85, 1.15];
  - `o2`, uniform in [−60, +60] yr.
- **How each draw enters:**
  - Every filament displacement is multiplied by `f1` as it is measured, before it is saved. This is equivalent to
    stretching the time baseline, so every rate, date and distance downstream is blinded.
  - The pulsar's measured displacement is multiplied by `f2` as it is measured.
  - The trace-back date has `o2` added.
  - The distance is multiplied by `f3`, because the product `D × e` would otherwise unblind `e` through the known
    2 kpc.
- **What is not blinded:** the expansion centre's position, the pulsar's 2024 position, the direction of its motion,
  and the closest-approach distance. None of these carries a date.
- **Unblinding (step D):** the frozen code is run once more with `CRAB_UNBLIND=1`, which sets the factors to 1 and the
  offset to 0. As a check, the unblinded numbers must equal the blinded ones transformed with the sealed values.

## Analysis choices (all fixed here)

### Common sky frame

- A gnomonic tangent plane at (83.6331°, +22.0145°). Coordinates xi (east) and eta (north), in arcseconds, on a
  0.1″ grid spanning ±250″.

### Registration (each image on its own)

- **Reference stars:** Gaia DR3 sources propagated to the image's mid-exposure epoch, with RUWE < 1.4, G < 20, no other
  Gaia source within 3″, and more than 3″ from the pulsar.
- **Measurement:** stars are matched by offset voting and centroided by a 2-D Gaussian on a background-subtracted
  image. This is the existing `register_hst` method, extended only by the pulsar exclusion.
- **Primary transform:** a similarity (shift, rotation, scale) from the image's own WCS standard coordinates to Gaia's,
  with 3σ clipping.
- **Variants for the systematics:** a 6-parameter affine fit for every image; a 2nd-order polynomial where 25 or more
  stars survive.
- **Usability:** an image is unusable for (1) if fewer than 8 stars survive or the rms exceeds 0.05″.

### Images on the frame

- WFPC2 pointings are resampled bilinearly at native resolution.
- WFC3 images are first smoothed by a Gaussian to WFPC2's measured stellar σ, using the two images' median registration
  star σ, then resampled.
- The 2024 images are combined into one mosaic, averaging where they overlap, with a per-pixel epoch map.
- Pixels with drizzle weight 0, or within 1″ of a coverage edge, are invalid.

### Masks and filtering

- **Field stars:** Gaia sources are masked at both epochs' propagated positions, radius 0.6″ + 0.25″ × (19 − G),
  clipped to [0.6″, 4″].
- **Pulsar:** masked within 3″ for the expansion measurement.
- **High-pass filter:** subtract a Gaussian of σ = 2.0″, using masked normalised convolution. This removes the smooth
  synchrotron light and slow gradients.

### Patches (expansion)

- **Layout:** square templates of 20″ (primary), cut from each WFPC2 pointing on a grid aligned to the frame.
- **Acceptance:** 90% or more of the template's pixels valid in that pointing.
- **Search:** each template is searched for in the 2024 mosaic over ±9″, with 90% or more of the search window valid.
- **Matching:** integer masked normalised cross-correlation; then a least-squares refinement of a sub-pixel shift (cubic
  spline), a gain and an offset.
- **Rejection:** a patch is dropped if its peak correlation is below 0.3, the peak lies on the search boundary, or the
  refined shift moves more than 1 px from the integer peak.
- **Displacement and position:**
  - `d` is the 2024 position minus the 2000 position, in arcseconds.
  - Each patch's position `X1` is the gradient-power-weighted centroid of its 2000 template, not the patch centre,
    which avoids the patch-centre assignment bias found earlier.
  - Each patch uses its own `t1` (its WFPC2 pointing's epoch) and its own `t2` (the mean of the 2024 epoch map over
    the patch).

### Expansion fit

- **Model:** free homologous expansion, `d = (t2 − t1) / (t1 − t_conv) · (X1 − c) + (t2 − t1) · ρ · J (X1 − c)`.
  - J is a 90° rotation.
  - Parameters: `t_conv`, `c = (cx, cy)` and ρ (a rotation term, primary: included).
- **Weights:** inverse variance, from each patch's refinement covariance plus one common extra scatter per axis. The
  extra scatter is set so χ²/dof = 1.
- **Clipping:** iterative 4σ clipping on the radial residual.
- **Primary subset:** patches whose `X1` lies 40″ or more from the pulsar. This excludes the inner torus and the wisps,
  whose synchrotron fine structure moves on its own.
- **Statistical errors:** a bootstrap over patches (1,000 resamples).
- `c` is the convergence point in the Gaia frame: where the centre was at `t_conv`.

### Pulsar

- **Images:** every image where the pulsar's ±1″ box has no zero-weight pixel.
  - In 2000 this is WFPC2 pointing 04, epoch 2000.923.
  - In 2024 it is whichever WFC3 visits pass.
- **Location:** the brightest point source within 2″ of the nominal position.
- **Centroid:** a 2-D elliptical Gaussian plus a planar background, fitted within r = 0.35″ (primary) on the native
  image (no smoothing). The inner knot, 0.65″ away, falls outside that radius.
- **Saturation test:** the pulsar counts as saturated if its fitted σ exceeds the median σ of that image's
  registration stars by more than 25%. A saturated pulsar is refitted on its wings only, with pixels above 50% of
  the maximum excluded.
- **Position:** pixel → image WCS → that image's registration transform → common frame. The 2024 position is the
  inverse-variance mean over passing visits, at their mean epoch.
- **Errors:** the centroid covariance in quadrature with the registration error. The registration error is found by
  bootstrapping each image's registration stars (300 resamples) and taking the scatter of the transformed pulsar
  position.
- **Proper motion:** `μ = (P2 − P1) / (t2 − t1)`.
- **Trace-back age:**
  - `τ = ((P2 − c) · μ̂) / |μ|`, the time before `t2` of the pulsar's closest approach to `c`, so
    `t_birth = t2 − τ`.
  - The closest-approach distance is `b = |(P2 − c) × μ̂|`.
  - Using `c`, the centre at `t_conv`, rather than the centre now means an unknown common motion `V` of the nebula
    enters only as `V (t_conv − t_birth) / |μ|`. That is bounded below as a systematic.

### Distance

- **Velocities:** for each SITELLE component, `v` minus `v_c`.
  - `v_c` is the midpoint of the light-weighted 10th and 90th percentiles of `v`, assuming near and far sides are
    symmetric.
  - The light weight is the sum of the Hα, [N II] 6585 and [S II] 6718 + 6733 fluxes.
- **Depth:** `Z = (v − v_c) · (T22 − t_conv)`, converted to pc, at the cube's epoch.
- **Sky coordinate:** each component's sky position relative to `c` is projected onto 36 directions φ over 0–175°,
  giving `u_φ`.
- **Width:** `W` = the light-weighted 10–90% range.
- **Primary distance:** `D_iso = 206265 · W(Z) / mean_φ W(u_φ)`, with `u` in arcseconds and `Z` in pc. This assumes the
  depth axis is like a randomly chosen sky axis.
- **Reported beside it (not combined):** `D` matched to the minor axis, `min_φ W(u_φ)`, and to the major axis,
  `max_φ W(u_φ)`.
- **Shape test (the assumption):**
  - Standardise each distribution as (x − median) / W.
  - Compute the light-weighted Kolmogorov–Smirnov distance between `Z` and each `u_φ`, and between every pair of sky
    directions.
  - **Pass** if `min_φ KS(Z, u_φ)` ≤ `max_{φ,φ'} KS(u_φ, u_φ')`: the depth distribution looks like some sky projection,
    within the variety the sky itself shows.
  - Also report how the near and far sides compare, (q50 − q10) against (q90 − q50) of `Z`, and the light fraction at
    |v − v_c| > 1,500 km/s, where the SN3 band could truncate the far side.

### Acceleration

- `κ = (t̄1 − t_birth) / (t̄1 − t_conv)`, with t̄1 the mean patch epoch. This is the filaments' present speed over their
  mean speed since `t_birth`.
- For constant acceleration since birth, the fractional velocity gain is `x = (v_now − v0) / v0 = 2(κ − 1) / (2 − κ)`.
- Errors come from Monte Carlo over the bootstrap distributions of `t_conv`, `c` and the pulsar measurement.

## Error budget

Statistical errors are as above. Each systematic is the absolute difference between the primary result and the named
variant (for a set of variants, half the range), and they are combined in quadrature. Statistical and systematic
errors are reported separately and then combined.

**Expansion (`t_conv`):**
1. Registration model: affine, and the 2nd-order polynomial where available.
2. WFPC2 drizzle scale and distortion: covered by (1), since each image's scale is fitted.
3. Filter mismatch between WFPC2 and WFC3 F673N:
   - For each patch, compute from our SITELLE components the fraction of [S II] light at velocities where the two
     filters' transmissions differ by more than 20% (relative).
   - Fit the patches below and above the median of that fraction separately.
   - Half their difference is the systematic.
4. Synchrotron contamination: pulsar-distance cuts of 0″ and 80″ against the primary 40″.
5. Patch-centre assignment: geometric centre against the weighted centroid.
6. Patch size: 10″ and 40″ against the primary 20″.
7. Weighting: equal weights against inverse variance.
8. The rotation term left out.

**Pulsar (`t_birth`):**
- Fit radius: 0.25″ and 0.5″ against the primary 0.35″.
- PSF model: an empirical stellar PSF (the median of the image's registration-star cutouts) against the Gaussian.
- Registration model: as (1) above.
- The common-motion term `V (t_conv − t_birth) / |μ|`, with |V| ≤ 3 mas/yr (a generous bound on a progenitor's
  peculiar motion at about 2 kpc).
- The expansion centre's error, propagated.

**Distance:**
- Quantile range: 25–75% against 10–90%.
- Weighting: component counts against light.
- `v_c` choice: the light-weighted median against the midpoint.
- The error of `e`, statistical and systematic, propagated.
- The minor/major-axis bracket is reported beside the result, not combined into it.

## Noise nulls (run blinded; they carry no date)

- **WFPC2 exposure split:** the patch measurement between exposures 01 and 02 of pointing 04, the same epoch. The
  mean displacement must be consistent with zero, and the scatter is the photon-noise floor.
- **Pulsar exposure split:** the pulsar centroid in 01 against 02 of pointing 04. The difference sets the per-exposure
  centroid noise.

## What counts as a failed measurement

- **Expansion:**
  - fewer than 40 patches survive in the primary subset;
  - or the exposure-split null shows a mean displacement more than 3σ from zero;
  - or the fitted extra scatter exceeds 0.5″ per axis.
  - Separately, "systematics-limited" is flagged if the systematic exceeds the statistical error.
- **Pulsar:**
  - it cannot be measured at both epochs;
  - or it is saturated and the wings fit fails;
  - or the exposure-split centroid difference exceeds 0.03″;
  - or the closest approach `b` exceeds 3σ_b, meaning the track does not pass through the centre within its errors.
- **Distance:** the shape test fails. `D` is then reported as unreliable.

A failed measurement is reported as failed, with its numbers.

## Primary results

- `t_conv`: 20″ patches, the ≥ 40″ subset, similarity registration, inverse-variance weights with extra scatter, the
  rotation term, weighted-centroid positions.
- `t_birth`: closest approach, primary fit radius, Gaussian PSF, similarity registration.
- `x` (and `κ`) from those two.
- `D_iso`.

## Amendment 1 (1 December 2026, before the freeze and before any unblinding)

This was added while the first blinded run was registering images: no displacement, date, age or distance, blinded
or not, had been computed or looked at. It folds in literature findings sent by the coordinator.

1. **What had been seen before this analysis.**
   - The HST 2000 mosaics and the 2024 WFC3 data were already downloaded and used in `crab_epoch_reimaging.py`
     (model-based `t_conv` 1127 ± 2 statistical; centre ±0.3″/0.4″).
   - Blair et al. 2026 (ApJ 997, 81; arXiv:2512.11103) published two 2024-against-2000 feature shifts, 3.7″ ± 0.1″
     and 2.8″ ± 0.1″.
   - Martin et al. 2025 obtained 1105.5 ± 0.5 from their fit, but 1140.5 ± 1.4 by closest approach on the same data,
     so estimator choices alone move `t_conv` by about 35 years.
   - None of these numbers is used to choose anything here.
2. **Estimator systematic for `t_conv` (added to the budget).** Besides the homologous fit (primary), a
   minimum-scatter estimator is computed: the date at which the patches, each moved back at its own measured rate,
   are least spread about their common mean. Half the difference from the primary enters the systematic budget as
   "estimator". Bietenholz & Nugent 2015 show such minimum-scatter estimators are biased toward the present. That
   bias is expected and is why the fit stays primary.
3. **Under exact homology, the convergence fit is a 2-D magnification fit.** It measures the sky-plane expansion rate
   and centre. Only the expansion-parallax distance (4) tests the depth axis: whether the line-of-sight velocities
   divided by the same rate give a depth distribution like the sky's.
4. **The pulsar's proper-motion systematics and the expected precision, stated in advance.**
   - Published motions disagree mainly in declination:
     - Kaplan et al. 2008 (HST): 12.5 ± 0.4 ± 2.0 mas/yr at PA 290° ± 2° ± 9°;
     - Gaia DR3: (−11.51 ± 0.10, +2.30 ± 0.06) mas/yr;
     - VLBI, Lin et al. 2023: (−11.34 ± 0.06, +2.65 ± 0.14) mas/yr.
     A 1.8 mas/yr difference moves the 1054 position by about 1.7″. These are compared only after unblinding. Our own
     2000 → 2024 motion is the only input.
   - **Expected precision:**
     - With |μ| ≈ 11–12 mas/yr, each 0.1″ of centre error is about ±9 years, so a centre good to 0.3–0.4″ gives about
       ±30 years.
     - A per-epoch pulsar position good to 0.01–0.02″ over 23 years gives σ_μ ≈ 0.6–1.2 mas/yr, or 5–10% of τ (about
       ±50–100 years at τ ≈ 950 years).
     - The expected total is ±60–110 years.
   - **Pre-registered informativeness:**
     - (2) is called informative about the acceleration only if the total error of `t_birth` (statistical plus
       systematic) is at most 60 years.
     - Otherwise it is reported as a replication of Kaplan et al. 2008's trace-back (1067 ± 138, 1114 ± 78 and 947 ±
       138 CE for three published centres), at whatever precision it reaches, with the acceleration quoted as
       unconstrained if `κ` is within 2σ of 1.
5. **Post-unblinding comparisons, added:**
   - for the distance: the VLBI parallax distance (Lin et al. 2023: 1.90 +0.22/−0.18 kpc) and Gaia EDR3 (Antoniadis
     2021: 2.08 +0.78/−0.45 kpc), beside the adopted 2.0 kpc;
   - for the pulsar motion: the Kaplan, Gaia and VLBI values above.
6. **The SITELLE data.** Our 2022 cube is probably CFHT program 22BD14 (SN3 filter, observed 27 December 2022), the
   data also used by Ding et al. 2026 (ApJ 1007, 130; arXiv:2606.26231). This is to be confirmed from the cube's
   header before publication. It is cited in the figure.

## Deviations made while blinded (before the freeze)

These were found from blinded diagnostics only: patch counts, extra scatter, noise nulls, fit failures. No date, age
or distance was unblinded. Each fixes a defect; none changes a pre-registered choice of data, cut or primary result.

1. **Clipping.** The specified clip used the radial residual against formal error plus extra scatter. False matches
   inflated the extra scatter (0.48″, with several variants pinned at the 1.0″ cap), so they escaped the clip. Now:
   iterative 4σ clipping on the full residual vector, normalised by each axis's MAD over the kept patches, with the
   extra-scatter search allowed up to 5″. Primary extra scatter afterwards: 0.078″.
2. **Noise null.** The single WFPC2 exposures are not cosmic-ray rejected, and the correlation locked onto cosmic
   rays. Those two images now get a 3 × 3 median cosmic-ray clean (6σ). The null's robust (MAD) scatter is reported
   beside the pre-registered mean-bias test.
3. **Pulsar.**
   - Out-of-image positions wrapped round through negative array indices, so two images that do not contain the
     pulsar (WFPC2 08, WFC3 05) were "measured". They are now bounds-checked.
   - A fit whose width is outside 0.5–3 × the stars' σ, or whose centre leaves the fit radius, is now dropped as a
     failed fit instead of being flagged as saturated.
   - Each epoch's mean epoch is now weighted like its position.
   - What remains: 2000 is WFPC2 04 only (2000.923); 2024 is WFC3 04 only (2024.157). WFC3 06 has zero-weight pixels
     in the ±1″ box. Neither image is saturated by the pre-registered test.
4. **Minimum-scatter estimator (amendment 1).** It was first run on all patches, including the clipped false matches,
   whose back-projection over about 1,000 years dominated the spread. It now uses the fit's clipped set.

**Seen while blinded:** the direction of the pulsar's motion and its closest-approach distance to the centre are not
blinded by design, so both were seen. The direction is about 288°; the closest approach is 1.23″ ± 0.33″, which fails
the pre-registered 3σ test. That criterion was not changed.

## Frozen state

Analysis code frozen at commit **db8094a** (tools/paper/crab_blind_age.py, crab_blind_age_seal.py,
crab_blind_age_figure.py). The unblinding is the same code run with `CRAB_UNBLIND=1`.

## Results (unblinded once, 1 December 2026, frozen code db8094a with CRAB_UNBLIND=1)

**Sealed values, opened at unblinding:** f1 = 0.85226, f2 = 0.88811, f3 = 1.00246, o2 = −48.197 yr.

**Consistency check:** the unblinded numbers equal the blinded ones transformed with these values.
- `t_conv`: 1099.58 from blinded, 1099.57 unblinded.
- `τ`: 895.26 from blinded, 895.42 unblinded.
- `D`: 1813.6 pc both ways.

No code was changed at or after unblinding. Only the figure script's presentation changed (layout, labels, and the
comparison values, which are allowed only here).

Files: `docs/research/figures/crab_blind_age_results_{blinded,unblinded}.json` and `crab_blind_age.{png,json}`.

### (1) Expansion convergence date: passes

**`t_conv` = 1099.6 ± 2.3 (stat) ± 7.9 (sys) CE**, ±8.3 combined.
- **Fit:** 146 of 168 patches of 20″ (at least 40″ from the pulsar) across 8 WFPC2 pointings, mean 2000.198, against
  WFC3 2024.16. The extra scatter is 0.092″ per axis.
- **Centre:** (10.27″ E, −2.15″ N) ± (0.31″, 0.25″) of the frame point.
- **Rotation:** ρ = (−0.5 ± 2.8) × 10⁻⁶ /yr, nil.
- **Systematics (years):**

  | Source | Years |
  |---|---|
  | patch size | 5.8 |
  | patch centre | 5.0 |
  | registration | 1.7 |
  | filter mismatch | 1.3 |
  | estimator (minimum-scatter 1101.0 ± 2.1) | 0.7 |
  | synchrotron cut | 0.0 |
  | weighting | 0.0 |
  | rotation | 0.0 |

  The measurement is systematics-limited.
- **Variants:**

  | Variant | t_conv (CE) |
  |---|---|
  | 10″ patches | 1103.2 ± 0.9 |
  | 40″ patches | 1091.7 ± 8.5 |
  | no pulsar cut | 1099.6 |
  | ≥ 80″ from the pulsar | 1099.6 |
  | equal weights | 1099.6 |
  | affine registration | 1099.5 |
  | 2nd-order registration | 1097.9 |
  | low / high filter-mismatch halves | 1100.7 / 1098.1 |

- **Noise null:** exposure split, 19 patches. The robust scatter is 0.0047″ per axis, and the mean bias is 0.84σ
  (pass). Two of the 19 are false matches, at 5.5″ and 8.9″.

### (2) Pulsar trace-back age: failed

`t_birth` = 1128.7 ± 30.4 (stat) ± 23.3 (sys) CE, about ±38 combined.
- **Our proper motion:** (−11.30, +3.71) mas/yr, 11.90 mas/yr at PA 288.2°, from WFPC2 04 (2000.923) and WFC3 04
  (2024.157). It is not saturated, and the exposure split differs by 0.0005″.
- **Systematics (years):**

  | Source | Years |
  |---|---|
  | registration (affine) | 21.2 |
  | common motion | 7.4 |
  | PSF | 5.1 |
  | fit radius | 3.5 |

- **The test:** the track passes **1.22″ ± 0.33″** from the expansion centre: **3.8σ, so it fails the pre-registered
  closest-approach test.** It met the informativeness threshold (≤ 60 years), but a failed measurement is not used.

### (3) Acceleration: rests on (2), so not established

- κ = 0.968 ± 0.043 and x = −6.3% ± 8.2% (68%: −14.1% to +2.2%). κ is within 1σ of 1.
- By the pre-registered rule, the acceleration is **unconstrained here**, and it rests on the failed measurement (2).

### (4) Expansion-parallax distance: passes its shape test

**`D` = 1.81 ± 0.24 kpc**, depth taken as like a random sky axis.
- If the depth is like the minor axis instead, 2.18 kpc; like the major axis, 1.55 kpc.
- **Shape test:** KS 0.028 against the sky's own spread of 0.121 (pass). The best match is at PA 65°.
- **Near and far sides:** 0.85 and 0.80 pc (10–50% and 50–90% widths), so symmetric.
- **Light at |v − v_c| > 1,500 km/s:** 0.4%.
- **Systematics (pc):**

  | Source | pc |
  |---|---|
  | weighting | 204 |
  | quantiles | 128 |
  | e error | 16 |
  | v_c | 0 |

### Comparisons (step E, made only after unblinding)

- **`t_conv`:**
  - Martin et al. 2025, 1105.5 ± 0.5: −0.7σ, consistent.
  - Nugent 1998, about 1130: −30 years, inconsistent.
  - Our model-based re-imaging (4ad6277), 1127 ± 2: −27 years, about 3.3σ.
  - The model-based value is superseded. It compared a 2022 SITELLE model with HST across instruments and
    resolutions, and this image-to-image measurement removes that step. The tension with Martin reported from
    4ad6277 does not survive here.
- **History, 1054:** `t_conv` is 46 ± 8 years after 1054. If the explosion was in 1054, the filaments' present speed
  exceeds their mean speed by κ = 1.051, a velocity gain of about 5% under constant acceleration. Our own trace-back
  failed, so it can neither confirm nor exclude that.
- **The pulsar's motion:**
  - Gaia DR3 (−11.51 ± 0.10, +2.30 ± 0.06) and VLBI (Lin et al. 2023: −11.34 ± 0.06, +2.65 ± 0.14) agree with ours in
    right ascension, but our declination rate is 1.4 and 1.1 mas/yr higher.
  - Kaplan et al. 2008's HST value before correction was +4.1; ours is +3.71. That is consistent with an HST
    registration systematic, here from a single WFPC2 pointing with 29 stars, which the affine variant
    underestimates.
- **Trace-back with published motions,** using our centre and our 2024 position:

  | Motion | Track passes centre by | t_birth (CE) |
  |---|---|---|
  | Gaia DR3 | 0.06″ | 1111 ± 26 |
  | VLBI | 0.29″ | 1104 ± 26 (centre error only) |
  | Kaplan et al. 2008 | 1.56″ | 1176 |

  With Gaia's or the VLBI motion, the pulsar passes through our centre. That supports our centre, and it points to
  our 2000-epoch pulsar astrometry as the failure. Those trace-back dates sit about 2σ after 1054.
- **Distance:**
  - VLBI parallax, 1.90 +0.22/−0.18 kpc: consistent, about 0.3σ.
  - Gaia EDR3, 2.08 +0.78/−0.45 kpc: consistent.
  - The adopted 2.0 kpc: −0.8σ.
  - The depth axis is therefore consistent with the sky's at the 13% level.

### Caveats

- The convergence date measures the sky-plane magnification since the filaments were last coasting. It is not the
  explosion date.
- The patches overlap between WFPC2 pointings and share the 2024 data, so the bootstrap errors treat correlated
  patches as independent. The systematic budget dominates the error anyway.
- The pulsar failure leaves the explosion date, and hence the acceleration, to the historical record or to external
  astrometry.
- The distance assumes the 3-D shape is statistically isotropic. The 1.55–2.18 kpc axis bracket is the honest range if
  the Crab's long axis lies close to the sky plane or along the line of sight.
- The SITELLE program ID (22BD14) is still to be confirmed from the cube's header.

## Follow-up A: the pulsar's proper motion from every usable HST image (designed AFTER unblinding)

Written on 1 December 2026, after the results above were unblinded and recorded, at Craig's request to fix
measurement (2) and run it again. **It does not replace (2): the failed result above stays exactly as recorded.**
This follow-up is pre-registered and blinded in its own right.

**What is known when this is written:**
- Measurement (2) missed the frozen expansion centre by 1.22″ ± 0.33″ (3.8σ) and failed.
- Our declination rate (+3.71 mas/yr) is 1.1–1.4 mas/yr higher than Gaia DR3 (+2.30) and VLBI (Lin et al. 2023:
  +2.65), which pass 0.06″ and 0.29″ from our centre.
- The diagnosed cause is the 2000-epoch astrometry: one WFPC2 pointing registered on 29 stars, with the 2-epoch
  motion resting entirely on it.
- The published motions are known (Gaia DR3, VLBI, Kaplan et al. 2008). None is an input.

**Fixed before any query, download or measurement:**

1. **Data selection, by rule.** Every HST imaging dataset in MAST is used, with no choice by result, if it:
   - is from WFPC2, ACS (WFC or HRC) or WFC3/UVIS;
   - has a calibrated, drizzled product combining one visit/association in one filter (`drz`/`drc`);
   - has a footprint containing the pulsar with no zero-weight pixel in its ±1″ box;
   - has a total exposure of at least 30 s;
   - leaves the pulsar unsaturated by the pre-registered test (fitted σ ≤ 1.25 × the median σ of that image's
     registration stars; otherwise the wings fit, and the image is dropped if that fails);
   - registers on at least 8 Gaia stars with rms ≤ 0.05″.

   Any filter is allowed. Images from the same visit in different filters count separately in the fit but share one
   epoch in the jackknife. The search covers all public data up to the query date. The list of datasets found and
   kept is recorded.
2. **Method, unchanged from (2) per image:**
   - Registration: the Gaia-star similarity registration (the pulsar excluded), with the affine variant as a
     systematic.
   - The pulsar: the same Gaussian centroid (r = 0.35″) and the same error model (centroid ⊕ registration bootstrap).
   - The same pre-registered tests: the failed-fit test (σ outside 0.5–3 × the stars' σ, or the centre leaving the fit
     radius, drops the image) and the saturation test.
3. **Proper motion:** a weighted linear fit of position against epoch per axis, with an extra scatter per axis set so
   χ²/dof = 1.
   - Statistical error: the fit covariance.
   - Systematic: the jackknife over epochs (one visit date at a time; years pooled where a visit spans days) and over
     instruments (one at a time), the jackknife standard deviation × √((n−1)²/n), in quadrature with |affine −
     similarity|.
4. **Trace-back and test, unchanged:**
   - The centre is the one **already measured** in the frozen convergence analysis (db8094a, unblinded):
     (10.273″, −2.147″) ± (0.310″, 0.253″) in the same Gaia-registered frame. It is **not refitted**.
   - The age definition: `t_birth` is the epoch of the track's closest approach to that centre.
   - The test: the closest approach must be under 3σ (centre, motion and position errors combined, by Monte Carlo).
     Otherwise the follow-up **fails**.
   - The common-motion systematic: 3 mas/yr × |t_conv − t_birth| / |μ|, as before.
5. **If it passes:**
   - The age `t_birth`.
   - The acceleration: κ = (t̄1 − t_birth) / (t̄1 − t_conv), with the frozen `t_conv` 1099.6 ± 8.3 and t̄1 = 2000.198,
     and x = 2(κ − 1)/(2 − κ).
   - The pre-registered rule for (3) is kept: unconstrained if κ is within 2σ of 1.
6. **Failure:**
   - fewer than 4 distinct epochs, or a baseline under 15 years, after the selection rule;
   - or the closest-approach test fails.

**Blinding:**
- A new sealed file (`crab_blind_age_seal.py`, a separate path) holds `δμ` = (δμx, δμy), each uniform in
  [−1.5, +1.5] mas/yr.
- Every measured pulsar position has `δμ · (t − 2016.0)` added before it is saved, so the fitted motion, its
  direction, the closest approach and the age are all blinded.
- Development uses blinded values only. The code is frozen and committed, then run once with `CRAB_UNBLIND=1`.
- Comparisons (Gaia DR3, VLBI, Kaplan et al. 2008 and the original failed value) are made only after that.

### Follow-up A: data and deviations (recorded before its unblinding)

**Data:**
- MAST holds 421 HST image observations within 5″ of the pulsar. 185 pass the archive rule, and 150 have a
  single-visit drizzled product: 27.8 GB, 1994–2024. The manifest is in the code's work directory.
- 97 images pass every per-image rule: WFPC2 13, ACS 77, WFC3 7.
  - They give 53 distinct epochs over a 30.0-year baseline (1994.15 → 2024.16).
  - 53 of them are saturated, measured by the pre-registered wings fit.
- Dropped: 7 for registration below the rule; 46 because the pulsar was not measurable (44 with zero-weight pixels in
  the ±1″ box, from chip gaps or edges; 2 failed fits).

**Deviations, all made while blinded:**
1. **Products.** The rule names one drizzled product per visit and filter.
   - WFPC2 has no standard-pipeline drizzled product in MAST, so the HAP single-visit, single-filter product is used
     where no standard association product exists for that visit and filter.
   - Duplicates are matched by the ipppss root and filter. HAP sky cells and "total" products are excluded.
   - The first manifest had wrongly excluded every HAP product, and with them all of WFPC2.
2. **Pixel scale (a defect also present in the frozen original code).**
   - `register` took the scale as |CD1_1|, right only for an image with north up. Rotated ACS images therefore failed
     to register (70 of them).
   - The same defect affected the original frozen run's WFC3 images (about 48° rotated: 0.0265″ in place of
     0.040″/px). There it over-smoothed WFC3 in the resampling, used a 0.53″ pulsar fit radius instead of 0.35″, and
     understated the WFC3 centroid errors by a factor of 0.66. Positions go through the WCS and are not affected.
   - **The original results above are left exactly as recorded.** The fix is opt-in (`SCALE_FROM_DET`), off for the
     frozen run and on for Follow-up A.
3. **Saturated pulsars kept.** The first fit wrongly dropped pulsars that were saturated but measured by the wings fit.
   The rule keeps them.
4. **Jackknife formula.** The written formula, "sd × √((n−1)²/n)", was a slip. The standard jackknife,
   √((n−1)/n · Σ(θᵢ − θ̄)²), is used.
5. **Saturation systematic (added).** Positions from wings fits sit about 11 mas from unsaturated ones on average,
   several σ in both axes, and neither jackknife sees it. |unsaturated only (44 images, 38 epochs) − all| per axis
   now enters the systematic budget. It is conservative: the primary result is unchanged and only the error grows.
   - Blinded effect: σ_μ(sys) goes from (0.59, 0.31) to (0.68, 0.58) mas/yr; σ_b to 0.63″; σ(t_birth) to about
     63 years.

**Seen while blinded:** every blinded number, including a closest approach of −2.22″ ± 0.63″. Under blinding that
number is meaningless: the hidden offset turns the track by up to about 8°, roughly ±1.4″ at the centre. Nothing was
tuned on it.

**Frozen state:** **bdd2fa3** (`tools/paper/crab_blind_age_pulsar.py`, with `crab_blind_age.py`'s opt-in
`SCALE_FROM_DET`). Unblinding is the same code, run once with `CRAB_UNBLIND=1`.

### Follow-up A: results (unblinded once, 1 December 2026, frozen code bdd2fa3)

**Sealed offset:** δμ = (+0.986, +1.315) mas/yr. Check: the blinded motion minus δμ, (−11.268, +3.189), equals the
unblinded motion exactly. No code changed at or after unblinding.

**Data used:**
- 97 images from 20 HST programs: 5206, 5354, 6129, 8222, 8552, 10526, 11234, 12381, 12434, 12748, 12912, 13043, 13109,
  13196, 13348, 13510, 13751, 13772, 14329 and 17500.
- By instrument: WFPC2 13, ACS 77, WFC3 7. They cover 53 epochs from 1994.15 to 2024.16 (30.0 years), with t₀ =
  2008.315.
- Per-image list: `docs/research/figures/crab_blind_age_followup_a_images.json`.

**Proper motion: μ = (−11.27 ± 0.22 stat ± 0.68 sys, +3.19 ± 0.15 stat ± 0.58 sys) mas/yr**, i.e. 11.71 mas/yr at
PA 285.8°.
- Extra scatter: 0.014″ and 0.009″ per axis.
- Systematic components (mas/yr, x / y):

  | Component | x | y |
  |---|---|---|
  | jackknife by instrument | 0.52 | 0.25 |
  | jackknife by epoch | 0.25 | 0.19 |
  | affine − similarity | 0.09 | 0.02 |
  | unsaturated-only − all | 0.34 | 0.50 |

- The unsaturated-only motion is (−10.92 ± 0.12, +2.69 ± 0.11) mas/yr.

**The test: closest approach to the frozen centre = −0.78″ ± 0.60″ (1.3σ). PASSES.**

**Age: `t_birth` = 1111 ± 60 CE.** The common-motion term contributes 3.0 years.

**Acceleration:** with the frozen `t_conv` 1099.6 ± 8.3, κ = 0.987 ± 0.067, and the velocity gain x = −2.5% ± 13.4%
(68%: −14.8% to +11.5%). κ is within 2σ of 1, so by the pre-registered rule the acceleration is **unconstrained**.

**Comparisons (only after unblinding):**
- **Gaia DR3** (−11.51 ± 0.10, +2.30 ± 0.06): Δ = (+0.24, +0.89) mas/yr, i.e. 0.3σ and 1.5σ on our combined errors.
- **VLBI, Lin et al. 2023** (−11.34 ± 0.06, +2.65 ± 0.14): Δ = (+0.07, +0.54) mas/yr, 0.1σ and 0.9σ.
- **Kaplan et al. 2008** (12.5 ± 0.4 ± 2.0 mas/yr at PA 290° ± 2° ± 9°): consistent in both size and direction.
- **The original failed (2)** (−11.30, +3.71): same RA rate; declination rate 0.52 mas/yr lower, now within errors of
  Gaia and VLBI.
- **The history date, 1054:** 57 years before our 1111, so −0.95σ, consistent. The precision (±60 years) cannot
  separate 1054 from the convergence date (1099.6), so it does not decide whether the filaments accelerated.
- **Reading:** the method is sound once the proper motion rests on many epochs and instruments. The original failure
  came from a single-epoch 2000 position. Our own declination rate stays about 0.5–0.9 mas/yr above the Gaia and VLBI
  values. The saturated (wings-fit) images pull it that way; unsaturated alone gives +2.69, close to VLBI.
