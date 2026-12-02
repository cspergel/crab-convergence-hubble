# The Crab: extended analysis (not blind), 1 December 2026

**This analysis is not blind.** It was designed after the blind analysis was unblinded
(`docs/research/2026-12-01-crab-blind-age-protocol.md`; results in `docs/research/figures/crab_blind_age.*`), and it
uses what that analysis taught. Every number here is labelled EXTENDED. The blind results stand as recorded and are
not changed. Where an extended choice was made after seeing an extended result, this document says so ("post hoc").

- Code: `tools/paper/crab_extended.py`, plus `tools/paper/crab_vs_literature.py` for the comparison.
- Results: `docs/research/figures/crab_extended_{global,pulsar,accel,distance,plates}.json`.
- Plate: `docs/research/figures/crab_vs_literature.{png,json}`.

## Summary

| Quantity | Blind (recorded) | Extended | What changed |
|---|---|---|---|
| Convergence date | 1099.6 ± 2.3 ± 7.9 CE | **1108.3 ± 0.8 ± 5.1 CE** | Patch systematics removed; the line-to-line spread now dominates |
| Expansion centre (″ E, N of the frame origin) | (10.27, −2.15) ± (0.31, 0.25) | (9.33, −2.35) ± (0.09, 0.12) stat ± (0.73, 0.73) sys | The centre depends on method and region at the ~0.5–1″ level |
| Acceleration m (R ∝ t^m), SN 1054 taken as known | not constrained (blind used no 1054) | **1.060 ± 0.006**: a 6.0 ± 0.6 % speed-up | New: uses the historical date |
| Pulsar trace-back age | 1111 ± 60 (Follow-up A) | 1179 ± 66 (VLBI motion), 1186 ± 66 (Gaia) | Not improved: centre-limited |
| Distance | 1.81 ± 0.24 kpc | 1.82 ± 0.30 (isotropic); 2.10 (prolate) / 1.63 (oblate) | Not improved: brightness-limited |
| 1951 plate convergence date | none | 1061.5 ± 7.7: **fails a consistency check** | Not used in any combination |

## 1. Convergence date: an image-to-image warp fit

**Method.** The blind analysis measured patches and assigned each displacement to a point. Its two largest
systematics came from that step: patch size (5.8 yr) and the patch's assigned position (5.0 yr). The extended fit
removes patches altogether.

- **The model.** Every valid pixel X of an early image is fitted as g_k · late(warp(X)) + b_k, where
  warp(X) = c + (1 + k)(X − c) + ρ Δt J(X − c), k = Δt / (t₁ − T_conv), and J is a 90° rotation.
- **What is fitted.** T_conv, the centre c and the rotation rate ρ are fitted jointly over all images. Each image
  has its own gain g_k and offset b_k.
- **Data.** Hubble [S II] F673N, [O III] F502N and [O I] F631N:
  - 1994.15–1995.0: programs 5206 and 5354, a WFPC2 field around the pulsar.
  - 1999.78–2002.02: program 8222, eight pointings over the whole nebula.
  - 2024.14–2024.18: program 17500, WFC3, the whole nebula.
  - 24 early images in all (10 [S II], 8 [O III], 6 [O I]), 28.8 million pixels in 854 sky blocks of 20″.
- **Registration and processing.**
  - Every image is registered on Gaia DR3 field stars only (0.003–0.02″ rms); the pulsar and filaments are excluded.
  - The pixel scale is taken from det(CD), the bug found in Follow-up A, now fixed throughout.
  - The 2024 images are smoothed to the early PSF; both epochs are high-passed at 2″.
  - Gaia stars and the pulsar are masked, and pixels within 40″ of the pulsar are excluded (synchrotron).
- **Solver.** Gauss–Newton with analytic derivatives (the late image's gradient), Huber-weighted (c = 3), with damped
  steps.
- **Error.** The statistical error is cluster-robust over the sky blocks.
- **Convergence check.** It converges to the same solution from (1100, 10.3″, −2.2″) and from (1050, 13″, 0″).
- **Two solver bugs, found and fixed before any result was kept.**
  - The first runs had the Gauss–Newton step's sign wrong and undamped steps. They gave 1072 and 920, with centres
    tens of arcseconds off.
  - A profile of the objective on one pointing found its peak at ~1100 and the expected centre. That showed the
    solver was at fault, not the data.

**Result:** T_conv = **1108.26 ± 0.75 (stat) ± 5.09 (sys) CE**.

The rotation is −3.7 ± 1.1 × 10⁻⁶ yr⁻¹ (3σ, but negligible: dropping it moves the date by 0.01 yr).

| Systematic | yr | How measured |
|---|---|---|
| Line spread ([S II] 1108.2 ± 0.8; [O III] 1110.5 ± 0.6; [O I] 1102.1 ± 0.8) | 4.28 | Spread beyond statistics |
| Registration (inherited from the blind affine/poly2 variants) | 1.65 | Blind protocol |
| Huber threshold, c = 2 / 5 (1107.4 / 1109.6), *post hoc* | 1.30 | Bracket |
| Same-sky epochs (see below) | 1.30 | Half the difference |
| Synchrotron cut, rmin = 0 / 80″ (1109.1 / 1106.9) | 1.10 | Half the difference |
| High-pass, 1″ / 4″ (1109.3 / 1108.4) | 0.47 | Half the difference |
| Rotation term | 0.01 | Fit without it |

- **The L2 loss, reported but not counted (post hoc).** Least squares without the Huber weights gives 1115.3. It is
  pulled by outliers: brightness changes over 24–30 years and residual stars. The Huber bracket replaces it as the
  loss systematic.
- **Epochs, and why acceleration cannot be seen.**
  - The first run's all-sky split (1994/95 → 2024: 1117.6; 2000 → 2024: 1106.1) mixed epoch with region: the 1994/95
    field covers only the inner nebula.
  - On the same sky (the 1994/95 footprint), the two baselines give 1115.9 ± 1.3 and 1118.5 ± 1.2. The difference is
    2.6 ± 1.8 yr.
  - Acceleration predicts (1 − 1/m) × 2.8 yr ≈ 0.14 yr. So the baselines agree, and curvature cannot be measured
    over 30 years: the signal is ~10× below the precision.
- **The region matters for the comparison with other studies.**
  - The inner field gives ~1116–1119; the whole nebula gives 1108.
  - This matches the blind analysis (inner patches later) and Martin et al.'s finding that the expansion is not
    uniform with position angle.
  - So a convergence date depends on which filaments a study weights. That is a definitional difference between
    studies, not counted in our error.
- **Why it moved from the blind 1099.6.**
  - The blind estimate is 1.1σ of its own error away.
  - Its two leading systematics (patch size and patch position) are absent here.
  - The blind run's 2024 smoothing used the |CD1_1| pixel scale, which is wrong for rotated images.
- **The extended error is 5.1 yr, against 8.2.** It is now set by the line-to-line spread. The lines trace the same
  filaments in different ionisation zones: [O I] comes from neutral cores, [O III] from ionised skins.

## 2. Pulsar trace-back age

**Method.** The pulsar's position at 2008.3 comes from Follow-up A, traced back with an external proper motion to the
extended expansion centre.

- **The centre's error** includes its statistical error and the same systematic terms as the date, per axis: 0.73″
  and 0.73″ in total.
- **The largest centre term (post hoc): the method.** Half the difference between the blind patch-fit centre and this
  warp-fit centre, 0.47″ in RA. The synchrotron cut adds 0.52″ / 0.36″, and the line spread 0.63″ in Dec.
- **A systemic motion of the whole remnant**, up to 3 mas/yr, adds 18–20 yr, as in the blind protocol.

| Pulsar motion | Age (CE) | vs 1054 | Closest approach |
|---|---|---|---|
| VLBI (Lin et al. 2023: −11.34 ± 0.06, +2.65 ± 0.14 mas/yr) | 1179 ± 66 | 1.9σ | 0.12″ ± 0.46″ |
| Gaia DR3 (−11.51 ± 0.10, +2.30 ± 0.06) | 1186 ± 66 | 2.0σ | 0.43″ ± 0.52″ |
| Ours (Follow-up A) | 1184 ± 83 | 1.6σ | 0.33″ ± 0.58″ |

**Reading.** This did not improve on Follow-up A's 1111 ± 60, and it did not improve on Kaplan et al. (2008).

- **What limits it.** The proper motion is good to 0.5%. The expansion centre is not: 0.73″ is ~63 yr along the
  track.
- **How much the centre method matters.** With the blind patch centre, the same VLBI motion gives 1104 ± 27; with the
  warp-fit centre, 1179. The ~1″ shift between them is the whole difference.
- **Why the centre is uncertain.** A pure homologous fit to an expansion that varies with position angle (Martin+2025)
  puts the centre where the regions it weights pull it. The rmin = 0 and 80″ fits differ by 1.0″.
- **Consequence.** A trace-back age good to ±10 yr needs the explosion centre to ~0.1″. That requires a model of the
  non-uniform expansion, not more pulsar data.
- **The pulsar clock against the convergence date.** With VLBI motion, κ = (t_mid − t_birth)/(t_mid − T_conv) =
  0.92 ± 0.07. That is in 2σ tension with m = 1.06 from 1054, which again points at the centre.

## 3. Acceleration, with SN 1054 taken as known

- **The model.** For R ∝ (t − 1054.5)^m, a convergence date measured at mean epoch t is t − (t − 1054.5)/m. So
  m = (t − 1054.5)/(t − T_conv), and m is also the filaments' present speed over their mean speed since 1054 (v/v_h).
- **Inputs.** t = 2011.73 (the weighted mid-epoch of the warp fit) and T_conv = 1108.26 ± 5.14.
- **Result: m = 1.0595 ± 0.0060**, a 6.0 ± 0.6 % speed-up.
- **Against the literature.**
  - Martin+2025, v/v_h = 1.06: agrees.
  - Bietenholz & Nugent 2015, 1.040 ± 0.039 for the filaments: agrees, 0.5σ.
  - The radio synchrotron nebula, 1.264 ± 0.049, and the constant-power theory for the wind's swept-up shell, 1.2,
    describe faster-accelerated material, as expected.
- **What it rests on.** The error is 6× smaller than Bietenholz & Nugent's. It rests on our convergence date, on
  1054.5 as the explosion date, and on a single power law.

## 4. Historical plates

**Archives and licences.**
- **STScI Digitized Sky Survey (POSS-I, POSS-II).** Research use with STScI's requested acknowledgements; each
  plate's copyright is in its FITS header. The POSS-I E plate used reads "STScI/AURA". Only derived measurements are
  published here, not the scan.
- **Harvard DASCH (DR7).** Plate images are public. The Plate Stacks policy allows free use of reproductions of
  public-domain works with a credit line, and DASCH asks that its NSF grants be acknowledged. Not used: Harvard's
  plates are mostly blue-sensitive, so they record the synchrotron nebula (radio convergence ~1255) mixed with the
  filaments.

**The measurement.**
- **Plate:** POSS-I E 070U, 103aE emulsion with a red plexiglass filter (Hα + [N II] + [S II]), 1951.851, scanned at
  1.7″/px, stellar σ 1.63″.
- **Registration:** a cubic polynomial on 246 Gaia stars at the plate epoch, 0.12″ rms, stars beyond 200″ of the
  nebula. A quadratic polynomial gives the same date to 0.3 yr.
- **Comparison image:** Hubble 2024 [S II] + [O I], smoothed to the plate's PSF.
- **Fit:** the same warp model on a 0.5″ grid, high-passed at 6″, with the centre held at the extended centre.
  Freeing the centre changes the date by 0.3 yr.
- **Result:** T_conv = 1061.5 ± 7.1 (stat) ± 3.2 (sys), over 1951.85 → 2024.16 (mean epoch 1988).

**It fails a consistency check, so it is not used.**
- Given the Hubble result and m, the expected value at 1988 is 1106.9. The plate is 45 ± 8 yr earlier: 5.8σ.
- The match is poor: the normalised cross-correlation is only 0.31, and its profile over the date is shallow.
- The cause is not identified. Candidates: photographic non-linearity, the different line mix (Hα-dominated against
  [S II]), resolution, and plate-scale effects over the nebula that stars beyond 200″ do not pin.
- It is shown on the comparison plate as failed and enters no combined number.

**Can plates measure the acceleration directly? No, at the precision possible here.**
- The convergence date measured between epochs centred on t_mid changes with t_mid as (1 − 1/m) ≈ 0.056 yr per year.
- A 1900 → 2024 plate pair (mid 1962) against Hubble's 2000 → 2024 (mid 2012) differs by about 2.8 yr. The 1951
  plate against Hubble differs by about 1.3 yr.
- One plate gives ±8 yr even before its unexplained systematic. Detecting a 3-yr shift at 3σ needs ≲1 yr per
  measurement.
- The acceleration is measured instead from the convergence date and the 1054 record (section 3).

## 5. Distance: an elongated shape instead of isotropy

**Method.**
- Light-weighted, trimmed (inner 95% by Mahalanobis radius) covariance of each SITELLE component's sky position
  (about the extended centre) and depth z = (v − v_c)(T₂₂ − T_conv).
- Closed-form distances for a spheroid of revolution (derivation in the `spheroid_D` docstring):
  - prolate: D = √((Z − C_maj²/ΔS)/s_min)/r;
  - oblate: D = √((Z + C_min²/ΔS)/s_maj)/r;
  - isotropic: D = √(Z/s_mean)/r.
- The depth–sky covariance tells them apart: it lies along the sky major axis for a prolate body and along the minor
  axis for an oblate one.

**Result.**
- The sky has σ_major = 75.6″ at PA 142° and σ_minor = 58.5″, an axis ratio of 1.29.
- The depth–sky correlations are 0.019 ± 0.037 along the major axis and 0.031 ± 0.037 along the minor: both zero.
- So the symmetry axis lies in the plane of the sky (prolate inclination 2° ± 5°). The data cannot tell the prolate
  and oblate cases apart, because the depth is a third, unseen axis.

| Model | D (kpc) |
|---|---|
| Isotropic | 1.82 ± 0.30 (stat 0.09, weighting 0.29) |
| Prolate (depth = minor sky axis) | 2.10 ± 0.30 |
| Oblate (depth = major sky axis) | 1.63 ± 0.30 |

**What limits it: the components' brightness.**
- Count-weighted, the distance runs from 1.23 kpc in the faintest quartile of components to 1.93 kpc in the brightest.
- Cutting on S/N (Hα flux over its error) at > 0, 5, 10, 20 and 40, the light-weighted isotropic distance is 1.82,
  1.83, 1.89, 2.02 and 2.11 kpc.
- Likely cause: at low S/N, unresolved front and back components fit as one at an intermediate velocity, which narrows
  the depth spread. That is a fitting bias in the cube, not a property of the remnant.
- So the elongated model formalises the shape ambiguity (1.63–2.10 kpc) but does not reduce the error. Fixing the
  low-S/N blending in the cube fit is the route to a better distance.

**With the VLBI distance taken as known (1.90 kpc):**
- The depth extent is σ_z = 0.60 pc, between the sky axes (0.70 pc major, 0.54 pc minor): depth/minor = 1.11,
  major/minor = 1.29.
- The Crab looks triaxial, with its line-of-sight axis intermediate.

## 6. Comparison with every published estimate

Plate: `docs/research/figures/crab_vs_literature.png`. Table and sources: `crab_vs_literature.json`.

| Quantity | Literature | Ours |
|---|---|---|
| Convergence date | Duncan 1939: 1172. Trimble 1968: 1140 ± 15. Wyckoff & Murray 1977: 1120 ± 7. Nugent 1998: 1130 ± 16. Bietenholz & Nugent 2015: 1091 ± 34 (filaments), 1255 ± 27 (radio nebula). Rudie+2008: 1055 ± 24 (northern jet). Martin+2025: 1105.5 ± 0.5 (fit), 1140.5 ± 1.4 (closest approach). | Blind 1099.6 ± 8.2; extended 1108.3 ± 5.1; model re-imaging 1127 (superseded); 1951 plate 1061.5 (failed). |
| Pulsar trace-back | Kaplan+2008: 1067 ± 138, 1114 ± 78, 947 ± 138 (three centres) | Blind 1129 ± 38 (failed its test); Follow-up A 1111 ± 60; extended 1179 ± 66 (VLBI), 1186 ± 66 (Gaia) |
| Distance (kpc) | Trimble 1968: 2.02. Trimble 1973: 2.0 ± 0.5. Gaia DR2: 3.37 (+4.04/−0.97). Gaia EDR3: 2.08 (+0.78/−0.45). VLBI: 1.90 (+0.22/−0.18). NE2001 1.7 and YMW16 1.3 (models). | Blind 1.81 ± 0.24; extended 1.82 (isotropic), 2.10 (prolate), 1.63 (oblate), ± 0.30 |
| Acceleration m | Bietenholz & Nugent: 1.040 ± 0.039 (filaments), 1.264 ± 0.049 (radio). Martin+2025: 1.06. Theory: 1.2. | Extended 1.060 ± 0.006; pulsar clock 0.99 ± 0.07 (Follow-up A), 0.92 ± 0.07 (VLBI) |

**Where we fall.**
- **Convergence date.** With the most recent, largest study (Martin+2025, 1105.5) and the Bayesian re-analysis
  (1091). Earlier than the plate-era 1120–1140.
- **Distance.** In agreement with the VLBI and Gaia parallaxes.
- **Acceleration.** In agreement with Martin+2025 and Bietenholz & Nugent, with a smaller error.
- **Pulsar age.** Not competitive (centre-limited).

**Epoch correction (requested addition; done after our results were final, and not fed back into them).**
- **The model.** Acceleration makes a convergence date depend on when it was measured:
  T_conv(t) = t − (t − 1054.5)/m, so dT_conv/dt = 1 − 1/m = 0.056.
- **Effective epochs** (each study's baseline mean):

| Study | Effective epoch | Baseline |
|---|---|---|
| Duncan | 1923.5 | 1909–1938 |
| Trimble | 1951.5 | 1939–1953 and 1950–1964, as described by Martin+2025 |
| Wyckoff & Murray | 1951.5 | Trimble's data (assumed) |
| Nugent; Bietenholz & Nugent | 1966.75 | plates 1939, 1960, 1976, 1992 |
| Martin+2025 | 2014 | 2007, 2016, 2019 |
| Rudie+2008 | 1996.5 | 1988–2005 |
| Ours | 2011.7 | the warp fit's mid-epoch |

- **The correction.** Every date is moved to 2011.7 with our m = 1.0595 ± 0.006; m's error and a few years' epoch
  uncertainty are propagated.
- **This is model-dependent.** It assumes a power law, 1054 as the explosion date, and one m for every study and
  every filament.
- **What it does.** Older studies move later, by 2.5–5 yr. Their dates were already the latest, so the literature
  becomes less consistent, not more:

| Set | χ², published | χ², corrected |
|---|---|---|
| Trimble, Nugent, Martin (fit); Martin's quoted ±0.5 | 7.6 (dof 2, p = 0.022) | 9.3 (p = 0.010) |
| All five literature filament dates with errors | 12.0 (dof 4, p = 0.017) | 15.9 (p = 0.003) |
| Same five, Martin's error floored at 17.5 yr (half the spread of its two estimators) | 3.5 (p = 0.48) | 3.9 (p = 0.42) |
| Same five plus ours, floored | 9.4 (dof 6, p = 0.15) | 11.8 (p = 0.07) |

- **Reading.** Acceleration cannot explain why plate-era dates are later than modern ones. The spread comes from
  method (estimator), the data (which filaments, which lines, which region) and the error estimates.
- **Possible per-line check, cheap later.** The [O III] / [O I] / [S II] split in section 1 already gives one, from
  1102 to 1110. Hα is not available at the 2024 Hubble epoch (program 17500 used F487N, F502N, F631N and F673N).

## What did not work

- The undamped, sign-flipped first runs of the warp fit (found and fixed; see section 1).
- The 1951 POSS-I plate: it fails a 5.8σ consistency check, cause unidentified (section 4).
- Measuring the acceleration from plates directly: infeasible by a factor of several (section 4).
- Improving the pulsar age: it is centre-limited, and the centre depends on method and region (section 2).
- Improving the distance with an elongated model: it is brightness- and blending-limited (section 5).

## References checked for the comparison

Each literature value on the plate carries where it was read, in `crab_vs_literature.json`:
- **abstract:** the paper's own abstract or arXiv listing.
- **secondary:** a later paper's table or text, which is named.
- **notes:** our prior-art notes (`docs/research/2026-12-01-crab-prior-art.md`), not re-read for this document.

Convergence dates:
- Duncan 1939: 1172, no error. Via Martin+2025 Table 5.
- Trimble 1968, AJ 73, 535: about 1140 (abstract); ±15 via Martin+2025.
- Wyckoff & Murray 1977, MNRAS 180, 717: 1120 ± 7. Via Martin+2025 Table 5.
- Nugent 1998, PASP 110, 831: 1130 ± 16. Via Bietenholz & Nugent 2015 and Martin+2025.
- Bietenholz & Nugent 2015, MNRAS 454, 2416 (arXiv:1509.04687): filaments 1091 ± 34 (Bayesian); radio synchrotron
  nebula 1255 ± 27 (abstract).
- Rudie, Fesen & Yamada 2008, MNRAS 384, 1200 (arXiv:0801.0893): the northern jet, undecelerated, 1055 ± 24 (abstract).
- Martin et al. 2025, MNRAS 544 (arXiv:2502.19632): 1105.5 ± 0.5 (abstract); 1140.5 ± 1.4 by closest approach (notes).

Pulsar trace-back:
- Kaplan et al. 2008, ApJ 677, 1201 (arXiv:0801.1142): 1067 ± 138, 1114 ± 78 and 947 ± 138 CE for three published
  centres (notes; their Table 3 was not re-read).
- Pulsar proper motion (their abstract): (−11.7 ± 0.4 ± 0.5, +4.2 ± 0.4 ± 0.5) mas/yr.

Distances:
- Trimble 1968: 2.02 kpc "most probable" (abstract).
- Trimble 1973, PASP 85, 579: 2.0 ± 0.5 (notes).
- Gaia DR2, 0.27 ± 0.12 mas: 3.37 (+4.04/−0.97) kpc. Fraser & Boubert 2019, ApJ, doi:10.3847/1538-4357/aaf6b8
  (arXiv:1811.12272).
- Gaia EDR3, 0.51 ± 0.08 mas: 2.08 (+0.78/−0.45) kpc. Antoniadis 2021, RNAAS (arXiv:2012.06335), as quoted by Lin+2023.
- VLBI, 0.53 ± 0.06 mas: 1.90 (+0.22/−0.18) kpc. Lin et al. 2023, ApJ 952, 161 (arXiv:2306.01617), abstract. The same
  paper gives the dispersion-measure model distances: NE2001 ~1.7 kpc, YMW16 ~1.3 kpc.

Acceleration:
- Bietenholz & Nugent 2015: m = 1.040 ± 0.039 (filaments), 1.264 ± 0.049 (radio nebula) (notes).
- Martin et al. 2025: mean v/v_h = 1.06 (notes).
- Theory: R ∝ t^(6/5) for the wind's swept-up shell at constant wind power (Chevalier 1977; Yang & Chevalier 2015,
  arXiv:1505.03211).

Data: HST programs 5206, 5354, 8222 and 17500 from MAST at STScI (operated by AURA under NASA contract NAS 5-26555);
Gaia DR3 (ESA/Gaia/DPAC), used for registration only; the POSS-I E plate via the STScI Digitized Sky Survey (produced
at STScI under U.S. Government grant NAG W-2166; POSS-I made by the California Institute of Technology with grants
from the National Geographic Society); our SITELLE 2022 fit.
