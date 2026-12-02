# The Crab Nebula's Filament Convergence Date from Two Decades of Hubble Imaging (short form)

Dec 2, 2026 · @Craig Spergel

*Short form of the long paper, formatted for Research Notes of the AAS (1,500 words including title, headings, abstract, caption, references and acknowledgements; abstract within 150; first person singular). This version: about 1,480 words, abstract 140, one multipanel figure. Restructured on 2 December after three outside reviews and an adversarial red-team pass: the blinded result is reported with the bias found after unblinding and its correction. Revised again after the final outside review (paired-shift wording, 1.7-year statistical error, systematic attributed to the whole-image analysis, sector centre sensitivity, distance variants, caption). Before submitting: add the Zenodo DOI beside the repository link once minted, and an ORCID if you have one. This note and the figure's file line are not part of the submission.*

## Abstract

I measured the Crab Nebula's filament convergence date, the year its present motions point back to at constant speed, from Hubble \[S II\] images taken 24 years apart. A homologous fit to 146 cross-correlated patches, run with the expansion and distance scales masked, gave 1099.6 ± 2.3 (statistical) ± 7.9 (systematic) CE. After unblinding, I repeated the match allowing for the 2.7% expansion within each patch, which the blinded matching ignored; on the 143 patches accepted by both methods, the date moved later by 7.7 ± 1.9 years. The full magnification-matched fit gives 1108.3 ± 1.7 (statistical) CE with an approximate ±5-year systematic allowance from a robust whole-image fit to overlapping images; this is consistent, within that allowance, with Martin et al. (2025). The date depends on method and filament selection. It is a constant-velocity extrapolation, not the date of the 1054 supernova.

## 1. Introduction

The Crab Nebula expands nearly homologously, so under that assumption a filament's radial velocity gives its depth (Martin et al. 2021; Ding et al. 2026), and the expansion rate sets the depth scale. Main-nebula convergence dates span 1091–1172 CE (Duncan 1939; Trimble 1968; Wyckoff & Murray 1977; Nugent 1998; Bietenholz & Nugent 2015). Martin et al. (2025) obtain 1105.5 ± 0.5 CE from 19,974 ground-based proper motions, with dates that vary by position angle.

## 2. Data and method

Hubble \[S II\] F673N mosaics from WFPC2 program 8222 (1999.78–2002.02) and WFC3/UVIS program 17500 (2024.14–2024.18; Blair et al. 2026) were each registered to Gaia DR3 field stars (Gaia Collaboration 2016, 2023) at their epochs. After masking stars and removing smooth synchrotron light (2.0″ high-pass), I located 20″ templates from 2000 in the 2024 mosaic by normalised cross-correlation and fitted homologous expansion plus rotation for the convergence date and centre, using patches at least 40″ from the pulsar with 4σ clipping. Errors come from bootstrap resampling of patches; systematics from registration, patch size, patch centre, weighting and filter variants.

I fixed the protocol for this run after an exploratory analysis of the same images by a different method had given 1127 ± 2 CE (statistical only), and hid the expansion and distance scales behind sealed random factors until the code was frozen. Masking the scales limited the opportunity to tune the frozen run, but I knew the exploratory and published dates; the protocol was committed to a private repository, not publicly pre-registered. Section 3.1 and the distance in Section 3.4 are the blinded results; everything else was done after unblinding.

## 3. Results

### 3.1 The blinded fit

The blinded fit gave 1099.6 ± 2.3 (stat) ± 7.9 (sys) CE from 146 of 168 eligible patches. Its patch-size and patch-centre variants trended the same way: 10″, 20″ and 40″ patches gave 1103.2, 1099.6 and 1091.7 CE, and geometric rather than light-weighted centres 1094.6 CE. Taking the WFC3 pixel scale from the WCS determinant, rather than the frozen convention, moves it to 1101.5 CE.

### 3.2 Allowing for expansion within each patch

The trend is consistent with a bias from translation-only matching. Each template was matched by translation only, although the nebula grew 2.7% between epochs, and each measured shift was assigned to a point slightly off the patch's effective centre; for these images the combination can underestimate the fitted expansion and shift the date earlier, more so for larger patches. Remeasuring with the 2024 mosaic first shrunk by the current model, then iterating, gives 1105.2 ± 0.9 and 1108.3 ± 1.7 CE for 10″ and 20″ patches; the 40″ fit (about 20 patches) does not converge. Restarted from dates between 1054 and 1150 CE and from centres offset by up to 0.7″, the 20″ fit stays within 1107.2–1108.6 CE (mean 1107.9) from its second iteration on, varying by about 0.3 years as a few clipped patches change, and by 0.03 years with the determinant pixel scale. On the 143 20″ patches both fits accept, the date moves 7.7 ± 1.9 years later. This is a difference between methods, not a measured absolute bias. In a simulation warped to a known 1100 CE, the magnification-matched method recovers 1099.8–1100.0 CE and translation-only matching comes out 3.1 years early at 20″, about 40% of the real shift; because it builds both epochs from the 2024 filaments, the simulation cannot test real changes in them.

A robust whole-image warp fit, which assigns no patch positions and adds two filters and 1994–95 imaging, gives 1108.3 ± 0.8 (stat) ± 5.1 (sys) CE; its largest systematic term is a 4.3-year spread between filters, and ordinary least squares, excluded for its sensitivity to outliers, gives 1115.3 CE. I adopt **1108.3 ± 1.7 (stat) CE, with an approximate, method-specific ±5-year systematic allowance from that analysis**. The allowance does not cover all effects of filament selection: tracking individual knots in these images gives 1101–1112 CE across brightness quartiles. The date lies 54 years after 1054, consistent with filaments accelerated by the pulsar wind nebula (Hester 2008).

### 3.3 Dates by direction

In eight 45° sectors, the eastern and western ones give relatively early dates, as Martin et al. (2025) find, but the correlation with their digitised wedge dates falls from 0.87 about my centre to 0.10 about theirs (Figure 1c), so I do not claim the full pattern.

### 3.4 Distance

Under homologous expansion, each SITELLE component's inferred depth is (v − v_c) times the time since convergence. If the nebula is as deep as it is wide, its light-weighted 10–90% depth extent against its mean projected width implies 1.81 ± 0.24 kpc at the blinded date, where the uncertainty spans analysis variants, not elongation; its projected major or minor width gives 1.55–2.18 kpc. This is consistent with the VLBI parallax distance, 1.90 (+0.22/−0.18) kpc (Lin et al. 2023), but does not test it.

## 4. Discussion

Blinding did not protect against a method bias that only later checks revealed, so I report both the blinded value and the post-unblinding remeasurement. In these Crab images, accounting for expansion within each patch moved the fitted date 7.7 years later on matched patches; in the imposed-expansion simulation, it removed the early bias of the translation-only fit.

Protocol, code and results: https://github.com/cspergel/crab-convergence-hubble.

## Figure 1

&#91;image: Figure 1\]

File: docs/research/figures/crab\_note\_figure.pdf (vector text) and .png, made by tools/paper/crab\_note\_figure.py (data: crab\_note\_figure.json, crab\_robustness.json, crab\_blind\_age\_results\_unblinded.json, crab\_extended\_global.json, crab\_final\_checks.json).

*Figure 1. (a) Filament displacements 2000–2024 (× 5): green, the 146 patches the blinded fit used; grey, 22 clipped and 5 inside 40″; the cross marks the expansion centre. (b) Convergence dates: the blinded patch fit, the magnification-matched patches and the whole-image fit (after unblinding), against published values. (c) Corrected dates by position-angle sector about my fitted centre, against Martin et al.'s wedges (digitised from their Fig. 8; values in the repository); about their centre the correlation falls from 0.87 to 0.10. (d) Date against patch size for the blinded and magnification-matched fits, with the whole-image fit as a band. The plotting code was prepared with assistance from Claude Code.*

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
- Trimble, V. 1968, AJ, 73, 535, doi:10.1086/110658
- Wyckoff, S., & Murray, C. A. 1977, MNRAS, 180, 717, doi:10.1093/mnras/180.4.717

**Acknowledgements.** Based on observations made with the NASA/ESA Hubble Space Telescope (programs 8222, 17500, 5206 and 5354), obtained from MAST at STScI, operated by AURA under NASA contract NAS 5-26555. This work has made use of data from the ESA mission Gaia, processed by the Gaia Data Processing and Analysis Consortium (DPAC); funding for the DPAC has been provided by national institutions, in particular those participating in the Gaia Multilateral Agreement. Based on observations with SITELLE at the Canada-France-Hawaii Telescope (program 22BD14, cube 2826976z), obtained through the Canadian Astronomy Data Centre, operated by the National Research Council of Canada with the support of the Canadian Space Agency.

**AI use.** Anthropic's Claude, through Claude Code, was used extensively under my direction to develop and run the analysis and plotting scripts and to draft and revise the manuscript. OpenAI's ChatGPT was used for additional methodological, numerical, code and manuscript checks. These AI checks are not peer review. I am responsible for the accuracy, attribution and conclusions of the work.
