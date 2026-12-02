# The Crab Nebula's Filament Convergence Date from Two Decades of Hubble Imaging (short form)

Dec 2, 2026 · @Craig Spergel

*Short form of the long paper, formatted for Research Notes of the AAS (1,500 words including title, headings, abstract, caption, references and acknowledgements; abstract within 150; first person singular). This version: about 1,400 words, abstract 120, one multipanel figure. Restructured on 2 December after three outside reviews and an adversarial red-team pass: the blinded result is reported with the bias found after unblinding and its correction. Revised again after the final outside review (paired-shift wording, 1.7-year statistical error, systematic attributed to the whole-image analysis, sector centre sensitivity, distance variants, caption). Before submitting: add the Zenodo DOI beside the repository link once minted, and an ORCID if you have one. This note and the figure's file line are not part of the submission.*

## Abstract

I measured the Crab Nebula's filament convergence date from Gaia-registered Hubble \[S II\] images taken 24 years apart. A homologous fit to 146 cross-correlated patches, run with the expansion and distance scales masked, gave 1099.6 ± 2.3 (statistical) ± 7.9 (systematic) CE. After unblinding, I repeated the match allowing for the 2.7% expansion within each patch, which the blinded matching ignored. On the 143 patches accepted by both methods, the convergence date moved later by 7.7 ± 1.9 years. The full magnification-matched fit gives 1108.3 ± 1.7 (statistical) CE, in agreement with a whole-image fit to overlapping images and with Martin et al. (2025). With SITELLE velocities and an assumed shape, the nebula's depth extent implies a distance consistent with the VLBI parallax.

## 1. Introduction

The Crab Nebula expands nearly homologously, so a filament's radial velocity gives its depth (Martin et al. 2021; Ding et al. 2026), and the expansion rate sets the depth scale. Main-nebula convergence dates span 1091–1172 CE (Duncan 1939; Trimble 1968; Wyckoff & Murray 1977; Nugent 1998; Bietenholz & Nugent 2015); the northern jet gives 1055 ± 24 CE (Rudie et al. 2008). Martin et al. (2025) obtain 1105.5 ± 0.5 CE from 19,974 ground-based proper motions, with dates that vary by position angle. Here I measure the date from Hubble images alone, across a 24-year baseline.

## 2. Data and method

Hubble \[S II\] F673N mosaics from WFPC2 program 8222 (1999.78–2002.02) and WFC3/UVIS program 17500 (2024.14–2024.18; Blair et al. 2026) were each registered to Gaia DR3 field stars (Gaia Collaboration 2016, 2023) at their epochs. After masking stars and removing smooth synchrotron light (2.0″ high-pass), I located 20″ templates from 2000 in the 2024 mosaic by normalised cross-correlation and fitted homologous expansion plus rotation for the convergence date and centre, using patches at least 40″ from the pulsar with 4σ clipping. Errors come from bootstrap resampling of patches; systematics from registration, patch size, patch centre, weighting and filter variants.

I wrote the protocol before this run, after an exploratory analysis of the same images by a different method, and hid the expansion and distance scales behind sealed random factors until the code was frozen; the analysis is blinded but not pre-registered. Section 3.1 and the 1.81 kpc distance and its variants in Section 3.4 are the blinded results; everything else was done after unblinding.

## 3. Results

### 3.1 The blinded fit

The blinded fit gave 1099.6 ± 2.3 (stat) ± 7.9 (sys) CE from 146 of 168 eligible patches. Its patch-size and patch-centre variants trended the same way: 10″, 20″ and 40″ patches gave 1103.2, 1099.6 and 1091.7 CE, and geometric rather than light-weighted centres 1094.6 CE.

### 3.2 Allowing for expansion within each patch

That trend has a cause. Each patch's template was matched by translation only, although the nebula grew 2.7% between epochs, and the measured shift was assigned to a point slightly off the patch's effective centre. Both effects shrink the fitted expansion and push the date early, more so for larger patches. Remeasuring with the 2024 mosaic first shrunk by the current model, then iterating, gives 1105.2 ± 0.9, 1108.3 ± 1.7 and 1106.7 ± 2.6 CE for 10″, 20″ and 40″ patches; patch centres no longer matter (under 0.3 years), and the residual scatter falls from 0.092″ to 0.069″. On the 143 20″ patches both fits accept, the date moves later by 7.7 ± 1.9 years (± 1.3 years if whole Hubble pointings rather than patches are resampled). That is a difference between methods: the sky offers no known date against which to measure an absolute bias. In a simulation warped to a known date of 1100 CE, the magnification-matched method recovers 1099.8–1100.0 CE, while the blinded method comes out 3.1 years early at 20″, about 40% of the real shift; because the simulation builds both epochs from the 2024 filaments, it cannot show how much of the rest comes from real changes in the filaments. A whole-image warp fit, which assigns no patch positions and adds two more filters and 1994–95 imaging, gives 1108.3 ± 0.8 (stat) ± 5.1 (sys) CE (1108.2 CE in F673N alone); its systematic term is dominated by a 4.3-year spread between filters. I adopt **1108.3 ± 1.7 (stat) CE, with about ±5 years of systematic uncertainty taken from the whole-image analysis**. It lies 54 years after 1054, consistent with filaments accelerated by the pulsar wind nebula (Nugent 1998; Hester 2008; Bietenholz & Nugent 2015).

### 3.3 Dates by direction

In eight 45° sectors about the fitted centre, the eastern and western sectors give relatively early corrected dates (1099.7 and 1099.9 CE), as Martin et al. (2025) find in their much larger sample. Across all eight sectors, the correlation with their digitised wedge dates is 0.87 about my fitted centre but 0.10 about their published centre (Figure 1c), and the north-east sector rests on only eight patches, so the full pattern is not robust.

### 3.4 Distance and pulsar

Each SITELLE component's depth is (v − v_c) times the time since convergence. If the nebula is as deep as it is wide, its light-weighted 10–90% depth extent against its mean projected width implies 1.81 kpc at the blinded date, or 1.55–2.18 kpc against its projected major or minor width. Weighting components by count rather than light gives 1.61 kpc for the mean width and 1.39–1.98 kpc for the major and minor widths. This is consistent with the VLBI parallax distance, 1.90 (+0.22/−0.18) kpc (Lin et al. 2023), but does not test it.

With the VLBI proper motion, the pulsar's track passes 0.29″ from the blinded expansion centre, but its closest-approach date depends on which centre is used (1104 CE for the blinded centre, 1179 CE for the whole-image fit's), so it cannot test 1054.

## 4. Discussion

A blinded analysis protected the measurement from tuning, but not from a method bias that only checks made afterwards could reveal; I report both the blinded value and the correction. For patch-based measurements of an expanding nebula, matching templates by translation alone over a baseline with 2–3% expansion pulls the convergence date early (by 3.1 years in my simulation; the two methods differ by 7.7 years on the real data); removing the expansion within each template avoids it.

Protocol, code and results: https://github.com/cspergel/crab-convergence-hubble.

## Figure 1

&#91;image: Figure 1\]

File: docs/research/figures/crab\_note\_figure.pdf (vector text) and .png, made by tools/paper/crab\_note\_figure.py (data: crab\_note\_figure.json, crab\_robustness.json, crab\_blind\_age\_results\_unblinded.json, crab\_extended\_global.json, crab\_final\_checks.json).

*Figure 1. (a) Filament displacements 2000–2024 (× 5): green, the 146 patches the blinded fit used; grey, 22 clipped and 5 inside 40″; the cross marks the expansion centre. (b) Convergence dates: the blinded patch fit, the magnification-matched patches and the whole-image fit (after unblinding), against published values. (c) Corrected dates by position-angle sector about my fitted centre, against Martin et al.'s wedges (digitised from their figure); about their centre the correlation falls from 0.87 to 0.10. (d) Date against patch size for the blinded and magnification-matched fits, with the whole-image fit as a band. The plotting code was prepared with assistance from Claude Code.*

## References

- Bietenholz, M. F., & Nugent, R. L. 2015, MNRAS, 454, 2416, doi:10.1093/mnras/stv2112
- Blair, W. P., Sankrit, R., Milisavljevic, D., et al. 2026, ApJ, 997, 81, doi:10.3847/1538-4357/ae2adc
- Ding, Z., Milisavljevic, D., Martin, T., et al. 2026, ApJ, 1007, 130, doi:10.3847/1538-4357/ae84c0
- Duncan, J. C. 1939, ApJ, 89, 482, doi:10.1086/144069
- Gaia Collaboration, Prusti, T., de Bruijne, J. H. J., et al. 2016, A&A, 595, A1, doi:10.1051/0004-6361/201629272
- Gaia Collaboration, Vallenari, A., Brown, A. G. A., et al. 2023, A&A, 674, A1, doi:10.1051/0004-6361/202243940
- Hester, J. J. 2008, ARA&A, 46, 127, doi:10.1146/annurev.astro.45.051806.110608
- Lin, R., van Kerkwijk, M. H., Kirsten, F., Pen, U.-L., & Deller, A. T. 2023, ApJ, 952, 161, doi:10.3847/1538-4357/acdc98
- Martin, T., Milisavljevic, D., & Drissen, L. 2021, MNRAS, 502, 1864, doi:10.1093/mnras/staa4046
- Martin, T., Milisavljevic, D., Temim, T., et al. 2025, MNRAS, 544, 1, doi:10.1093/mnras/staf1597
- Nugent, R. L. 1998, PASP, 110, 831, doi:10.1086/316199
- Rudie, G. C., Fesen, R. A., & Yamada, T. 2008, MNRAS, 384, 1200, doi:10.1111/j.1365-2966.2007.12799.x
- Trimble, V. 1968, AJ, 73, 535, doi:10.1086/110658
- Wyckoff, S., & Murray, C. A. 1977, MNRAS, 180, 717, doi:10.1093/mnras/180.4.717

**Acknowledgements.** Based on NASA/ESA Hubble Space Telescope observations (programs 8222 and 17500) obtained from MAST at STScI, operated by AURA under NASA contract NAS 5-26555. This work uses Gaia data (ESA, processed by DPAC) for astrometric registration, and CFHT SITELLE observations (program 22BD14) obtained from the Canadian Astronomy Data Centre.

**AI use.** The analysis and figure code, the figures and the text were prepared with extensive assistance from Anthropic's Claude (through Claude Code), which wrote and ran the scripts and drafted the manuscript under my direction; OpenAI's ChatGPT (Astra 6.2) reviewed and audited the manuscript and code. I am responsible for the content.
