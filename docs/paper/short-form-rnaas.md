# The Crab Nebula's Filament Convergence Date from Two Decades of Hubble Imaging (short form)

Dec 2, 2026 · @Craig Spergel

*Short form of a longer paper in preparation, formatted for Research Notes of the AAS. RNAAS counts the title, headings, abstract, caption, references and acknowledgements toward 1,500 words, with 150 reserved for the abstract, and asks single authors to write "I". This version: about 1,290 words in all, abstract 130, one multipanel figure (journal copy as PDF: docs/research/figures/crab\_note\_figure.pdf). The AI-use statement must be confirmed by the author before submission. Revised on 2 December after three outside reviews; every number is in the repository files cited. This note and the figure's file line are not part of the submission.*

## Abstract

I measured the Crab Nebula's filament convergence date from Gaia-registered Hubble \[S II\] images separated by 24 years. After an exploratory analysis of the same images, I committed the protocol and masked the expansion and distance scales. A homologous fit to 146 patches gives 1099.6 ± 2.3 (statistical) ± 7.9 (systematic) CE. Combining this result with SITELLE velocities gives 1.81 ± 0.24 kpc if the line-of-sight width equals the mean projected width; the projected major or minor width gives 1.55 or 2.18 kpc. The original pulsar trace-back missed the fitted centre by 1.22″ ± 0.33″, a result visible before unblinding. A separately specified 97-image analysis gives a signed offset of −0.78″ ± 0.60″. The convergence date measures the filaments' extrapolated expansion and falls about 46 years after the historical supernova.

## 1. Introduction

The Crab Nebula expands nearly homologously, so a filament's radial velocity gives its depth (Martin et al. 2021; Ding et al. 2026). My 3D model of the nebula places 1,137,361 velocity components, from my fit of the public 2022 CFHT SITELLE cube (Grandmont et al. 2012), at depth (v − v_c)/e, with the expansion rate e from Martin et al.'s (2025) convergence date, 1105.5 CE. Every depth rests on e, and the depth's scale against the sky axes rests on the distance.

Convergence dates span roughly 1091–1172 CE (Trimble 1968; Nugent 1998; Bietenholz & Nugent 2015); Martin et al. obtain 1105.5 by fitting but 1140.5 by closest approach on the same data. Kaplan et al. (2008) traced the pulsar back to the expansion centre. Here I re-measure e from Hubble images alone and compare the implied depth scale with the VLBI parallax distance, 1.90 (+0.22/−0.18) kpc (Lin et al. 2023).

## 2. Data and method

**Images.** Hubble \[S II\] F673N mosaics from WFPC2 program 8222 (1999.78–2002.02) and WFC3/UVIS program 17500 (2024.14–2024.18; Blair et al. 2026), from MAST, each registered to Gaia DR3 field stars (Gaia Collaboration 2023) at its epoch.

**Expansion.** After masking stars and removing smooth synchrotron light (2.0″ high-pass), I located 20″ templates from 2000 in the 2024 mosaic by normalised cross-correlation and fitted homologous expansion plus rotation for the convergence date t_conv and centre c, using patches at least 40″ from the pulsar, with 4σ clipping. Statistical errors come from 1,000 bootstrap resamples of the accepted patches; systematics from registration, patch size, patch centre, weighting and filter-mismatch variants.

**Distance.** Each SITELLE component's depth is Z = (v − v_c)(2022.98 − t_conv). The distance compares the light-weighted 10–90% width of Z with the mean projected width over 36 position angles, assuming they are equal. A Kolmogorov–Smirnov test compares the profiles after centring each and dividing it by its own width, so it checks shape only: stretching every depth changes the distance but not the statistic.

**Pulsar.** The pulsar's 2000 and 2024 positions give its proper motion; the test failed if its track's miss distance from c exceeded three times its uncertainty.

**Blinding.** After an exploratory re-imaging of the same files (Section 4), I committed the protocol to the project's git repository, froze the code and unblinded once, all on 1 December 2026; the repository is timestamped but is not a public registry. Sealed positive factors scaled the displacements, the pulsar's speed and the distance. Scaling keeps directions, so the pulsar's miss distance was visible before unblinding; its criterion was not changed.

## 3. Results

Two of the three pre-registered measurements passed (Figure 1d–f).

**Convergence date: 1099.6 ± 2.3 (stat) ± 7.9 (sys) CE**, from 146 of 168 eligible patches, consistent with Martin et al. (2025) at −0.7σ. It is systematics-limited: 10″ patches give 1103.2 CE and 40″ patches 1091.7 CE, and geometric rather than light-weighted patch centres move it by 5.0 years. Resampling whole WFPC2 pointings, or sky cells 40–90″ across, gives 1.7–3.0 years of statistical scatter (a check made after unblinding). The date marks when the filaments, run back at today's speeds, meet: 46 ± 8 years after 1054, as expected if the pulsar wind has accelerated the filaments since the explosion (Trimble 1968; Bietenholz & Nugent 2015).

**Distance: 1.81 ± 0.24 kpc** if the line-of-sight width (1.65 pc) equals the mean projected width (187.7″); the major or minor width gives 1.55 or 2.18 kpc. It is consistent with VLBI. The ±0.24 kpc comes mainly from weighting and quantile choices; the 1.55–2.18 kpc range shows the leverage of the geometric assumption. The shape test passed (KS 0.028, the smallest over 36 directions, against 0.121, the largest sky-to-sky value), but the line-of-sight elongation remains unconstrained.

**Pulsar: failed.** The track missed c by 1.22″ ± 0.33″, 3.8 times its quoted uncertainty (closest approach 1129 ± 30 ± 23 CE). My motion is 1.1–1.4 mas/yr high in declination against Gaia and VLBI, traced to the single 2000-epoch position. A follow-up designed after unblinding, then separately specified and blinded, used 97 images from 20 programs over 1994–2024: motion (−11.27 ± 0.71, +3.19 ± 0.60) mas/yr, signed offset −0.78″ ± 0.60″ (passes), closest approach 1111 ± 60 CE. The same signed calculation gives −1.22″ ± 0.33″ for the original: a smaller offset and a nearly doubled uncertainty both carried the retest under the threshold.

## 4. Discussion

**Not blind.** The exploratory re-imaging measured 1127 ± 2 CE (statistical only) from the same files. Run back to 2000, my model matches Hubble's fine structure (correlation 0.945; 0.181 unmoved; Figure 1a–c). Under exact homology, projecting a scaled 3D model equals scaling its image, so this tests sky-plane motion. The distance comparison tests the ensemble depth scale under the assumed geometry; individual filament depths remain unverified.

**Distance systematics.** Elongated shapes give 1.63 (oblate) to 2.10 (prolate) kpc; signal-to-noise cuts raise the distance to 2.11 kpc, a likely blending bias in my cube fit.

**For the model.** The shipped depths use 1105.5 CE; 1099.6 changes e by under 1%. The sky axes assume 1.99 kpc while depth from v/e needs no distance, so at 1.81–1.90 kpc the sky axes are 5–10% too large relative to depth. Neither test places any single filament's depth.

Protocol, code and results: github.com/cspergel/arcminute, docs/research/2026-12-01-crab-blind-age-protocol.md and tools/paper/.

## Figure 1

&#91;image: Figure 1\]

File: docs/research/figures/crab\_note\_figure.png, made by tools/paper/crab\_note\_figure.py (data: crab\_note\_figure.json, crab\_epoch\_reimaging.json, crab\_blind\_age\_results\_unblinded.json and crab\_blind\_age\_followup\_a\_unblinded.json).

*Figure 1. My model against Hubble, then the blind result. (a) Hubble \[S II\] F673N, mean epoch 2000.4. (b) The 2022 SITELLE line emission through F673N, propagated to that epoch. (c) Both high-passed and overlaid: Hubble magenta, model green, white where they agree. (d) Displacements 2000–2024 (× 5): green, the 146 patches fitted; grey, 22 clipped and 5 inside 40″. (e) Convergence date, variants, pulsar trace-backs and published values. (f) The pulsar's track run back to the expansion centre from two images (failed) and 97 (passes).*

## References

- Bietenholz, M. F., & Nugent, R. L. 2015, MNRAS, 454, 2416
- Blair, W. P., et al. 2026, ApJ, 997, 81
- Ding, Z., et al. 2026, ApJ, 1007, 130
- Gaia Collaboration, Vallenari, A., et al. 2023, A&A, 674, A1
- Grandmont, F., et al. 2012, Proc. SPIE, 8446
- Kaplan, D. L., et al. 2008, ApJ, 677, 1201
- Lin, R., et al. 2023, ApJ, 952, 161
- Martin, T., Milisavljevic, D., & Drissen, L. 2021, MNRAS, 502, 1864
- Martin, T., et al. 2025, MNRAS, 544, 1, doi:10.1093/mnras/staf1597
- Nugent, R. L. 1998, PASP, 110, 831
- Trimble, V. 1968, AJ, 73, 535

**Acknowledgements.** Based on NASA/ESA Hubble Space Telescope observations from MAST at STScI, operated by AURA under NASA contract NAS 5-26555 (programs 5206, 5354, 8222 and 17500, and 16 programs for the follow-up, listed in the protocol); Gaia data (ESA, DPAC), used for registration only; and CFHT SITELLE observations via the Canadian Astronomy Data Centre.

**AI use.** The analysis and figure code, the figures and the text were prepared with extensive assistance from Anthropic's Claude (through Claude Code), which wrote and ran the scripts and drafted the manuscript under my direction; OpenAI's ChatGPT reviewed the manuscript and code. I am responsible for the content.
