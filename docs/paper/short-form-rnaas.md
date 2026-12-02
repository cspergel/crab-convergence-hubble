# The Crab Nebula's Filament Convergence Date from Two Decades of Hubble Imaging

Craig Spergel, Spergel Health AI, LLC (craig@spergelhealth.ai)

## Abstract

I measured the Crab Nebula's filament convergence date, the year its present motions point back to at constant speed, from Hubble \[S II\] images taken 24 years apart. A homologous fit to 146 cross-correlated patches, run with the expansion and distance scales masked, gave 1099.6 ± 2.3 (statistical) ± 7.9 (systematic) CE. After unblinding, I repeated the match allowing for the 2.7% expansion within each patch, which the blinded matching ignored; on the 143 patches accepted by both methods, the date moved later by 7.7 ± 1.9 years. The magnification-matched fit gives 1108.3 ± 1.7 (statistical) CE with an approximate ±5-year systematic allowance from a robust whole-image fit to overlapping images; this is consistent, within that allowance, with Martin et al. (2025). The date depends on method and filament selection. It is a constant-velocity extrapolation, not the date of the 1054 supernova.

## 1. Introduction

The Crab Nebula expands nearly homologously, so a filament's radial velocity gives its depth (Martin et al. 2021; Ding et al. 2026), and the expansion rate sets the depth scale. Main-nebula convergence dates span 1091–1172 CE (Duncan 1939; Trimble 1968; Wyckoff & Murray 1977; Nugent 1998; Bietenholz & Nugent 2015). Martin et al. (2025) obtain 1105.5 ± 0.5 CE from 19,974 ground-based proper motions, with dates that vary by position angle.

## 2. Data and method

Hubble \[S II\] F673N mosaics from WFPC2 program 8222 (1999.78–2002.02) and WFC3/UVIS program 17500 (2024.14–2024.18; Blair et al. 2026) were each registered to Gaia DR3 field stars (Gaia Collaboration 2016, 2023) at their epochs. After masking stars and suppressing smooth background with a 2.0″ high-pass filter, I located 20″ templates from 2000 in the 2024 mosaic by normalised cross-correlation and fitted homologous expansion plus rotation for the convergence date and centre, using patches at least 40″ from the pulsar with 4σ clipping. Statistical errors come from bootstrap resampling of the measured patches at the stated iteration; systematics from registration, patch size, patch centre, weighting and filter variants.

I fixed the protocol for this run after an exploratory analysis of the same images by a different method had given 1127 ± 2 CE (statistical only), and hid the expansion and distance scales behind sealed random factors until the code was frozen. Masking limited the opportunity to tune the frozen run, but I knew the exploratory and published dates; the protocol was committed to a private repository, not publicly pre-registered. Section 3.1 reports the blinded fit and a labelled post-unblinding check, and the distance in Section 3.3 is from the blinded analysis; everything else followed unblinding.

## 3. Results

### 3.1 The blinded fit

The blinded fit gave 1099.6 ± 2.3 (stat) ± 7.9 (sys) CE from 146 of 168 eligible patches. Its patch-size and patch-centre variants trended the same way: 10″, 20″ and 40″ patches gave 1103.2, 1099.6 and 1091.7 CE, and geometric rather than light-weighted centres 1094.6 CE. A post-unblinding rerun using the WFC3 pixel scale from the WCS determinant gives 1101.5 CE.

### 3.2 Allowing for expansion within each patch

The trend is consistent with a bias from translation-only matching: the nebula grew 2.7% between epochs, and each measured shift was assigned to a point slightly off the patch's effective centre; for these images the combination can underestimate the fitted expansion, more so for larger patches. Remeasuring with the 2024 mosaic first shrunk by the current model, then iterating, gives 1105.2 ± 0.9 and 1108.3 ± 1.7 CE for 10″ and 20″ patches at the original stopping rule; the 40″ fit (about 20 patches) remains unstable. Across 14 starts spanning 1054–1150 CE and centre offsets up to 0.7″, the 20″ fit varies within 1107.2–1108.6 CE after its first two iterations (mean 1107.9, scatter 0.3 yr). Fixing the 143 common patches gives 1107.3 CE (scatter 0.2 yr), so changing membership is not the sole cause. The determinant pixel scale changes the original stopped estimate by −0.03 yr and the later-iteration mean by −0.15 yr. On the 143 20″ patches both fits accept, the date moves 7.7 ± 1.9 years later, a difference between methods rather than a measured absolute bias. In a simulation warped to a known 1100 CE, magnification matching recovers 1099.8–1100.0 CE while translation-only matching comes out 3.1 years early at 20″, about 40% of the real shift; built from the 2024 filaments, the simulation cannot test real changes in them.

A robust whole-image warp fit, which assigns no patch positions and adds two filters and 1994–95 imaging, gives 1108.3 ± 0.8 (stat) ± 5.1 (sys) CE; its largest systematic term is a 4.3-year filter spread, and ordinary least squares, excluded for its outlier sensitivity, gives 1115.3 CE. I retain the reproducible original stopped estimate, **1108.3 ± 1.7 (stat) CE, with an approximate, method-specific ±5-year systematic allowance**. This allowance excludes filament selection. Individual-knot fits span 1101–1112 CE across signal-to-noise quartiles. The date lies 54 years after 1054, consistent with filaments accelerated by the pulsar wind nebula (Hester 2008).

### 3.3 Distance

Under homologous expansion, each SITELLE component's inferred depth is (v − v_c) times the time since convergence. If the nebula is as deep as it is wide, its light-weighted 10–90% depth extent against its mean projected width implies 1.81 ± 0.24 kpc at the blinded date (the uncertainty spans analysis variants, not elongation); its major or minor width gives 1.55–2.18 kpc. This is consistent with, but does not test, the VLBI parallax distance of 1.90 (+0.22/−0.18) kpc (Lin et al. 2023).

## 4. Discussion

On matched patches, allowing for expansion shifted the inferred date 7.7 years later. In the simulation with a known date, it reduced the early bias from 3.1 years to under 0.25 years.

Protocol, code and results: https://github.com/cspergel/crab-convergence-hubble, archived as Spergel (2026).

## Figure 1

[FIGURE]

*Figure 1. (a) Filament displacements 2000–2024 (× 5): green, the 146 patches the blinded fit used; grey, 22 clipped and 5 inside 40″; the cross marks the expansion centre. (b) Convergence dates against published values. (c) Corrected dates by position-angle sector against Martin et al.'s wedges (digitised from their Fig. 8): the correlation is 0.87 about my centre but 0.10 about theirs, so I do not claim the pattern. (d) Date against patch size; the band is the whole-image fit. Open symbols mark the unstable 40″ matched fit.*

## References

- Bietenholz, M. F., & Nugent, R. L. 2015, MNRAS, 454, 2416, doi:10.1093/mnras/stv2112
- Blair, W. P., Sankrit, R., Milisavljevic, D., et al. 2026, ApJ, 997, 81, doi:10.3847/1538-4357/ae2adc
- Ding, Z., Milisavljevic, D., Martin, T., et al. 2026, ApJ, 1007, 130, doi:10.3847/1538-4357/ae84c0
- Duncan, J. C. 1939, ApJ, 89, 482, doi:10.1086/144069
- Gaia Collaboration, Prusti, T., de Bruijne, J. H. J., et al. 2016, A&A, 595, A1, doi:10.1051/0004-6361/201629272
- Gaia Collaboration, Vallenari, A., Brown, A. G. A., et al. 2023, A&A, 674, A1, doi:10.1051/0004-6361/202243940
- Grandmont, F., Drissen, L., Mandar, J., et al. 2012, Proc. SPIE, 8446, 84460U, doi:10.1117/12.926782
- Hester, J. J. 2008, ARA&A, 46, 127, doi:10.1146/annurev.astro.45.051806.110608
- Lin, R., van Kerkwijk, M. H., Kirsten, F., Pen, U.-L., & Deller, A. T. 2023, ApJ, 952, 161, doi:10.3847/1538-4357/acdc98
- Martin, T., Milisavljevic, D., & Drissen, L. 2021, MNRAS, 502, 1864, doi:10.1093/mnras/staa4046
- Martin, T., Milisavljevic, D., Temim, T., et al. 2025, MNRAS, 544, 1, doi:10.1093/mnras/staf1597
- Nugent, R. L. 1998, PASP, 110, 831, doi:10.1086/316199
- Rodrigo, C., & Solano, E. 2020, XIV.0 Scientific Meeting of the Spanish Astronomical Society, 182 (2020sea..confE.182R)
- Rodrigo, C., Solano, E., & Bayo, A. 2012, SVO Filter Profile Service Version 1.0, IVOA Working Draft, doi:10.5479/ADS/bib/2012ivoa.rept.1015R
- Rodrigo, C., Cruz, P., Aguilar, J. F., et al. 2024, A&A, 689, A93, doi:10.1051/0004-6361/202449998
- Spergel, C. 2026, Code and results for: The Crab Nebula's Filament Convergence Date from Two Decades of Hubble Imaging, v1.0.0, Zenodo, doi:10.5281/zenodo.24760977
- Trimble, V. 1968, AJ, 73, 535, doi:10.1086/110658
- Wyckoff, S., & Murray, C. A. 1977, MNRAS, 180, 717, doi:10.1093/mnras/180.4.717

**Acknowledgements.** Based on observations made with the NASA/ESA Hubble Space Telescope (programs 8222, 17500, 5206, 5354), obtained from MAST at STScI ([doi:10.17909/sbt3-3d59](https://doi.org/10.17909/sbt3-3d59)), operated by AURA under NASA contract NAS 5-26555, and from the Hubble Legacy Archive (STScI/NASA, ST-ECF/ESA, CADC/NRC/CSA). This work has made use of data from the ESA mission Gaia, processed by the Gaia Data Processing and Analysis Consortium (DPAC), funded by national institutions, in particular those participating in the Gaia Multilateral Agreement. [CFHT/SITELLE](https://www.cfht.hawaii.edu/en/science/Publications/index.php#ACK) cube 2826976z (program 22BD14; Grandmont et al. 2012) was obtained through the Canadian Astronomy Data Centre, operated by NRC Canada with Canadian Space Agency support. I used the SVO Filter Profile Service "Carlos Rodrigo" (MCIN/AEI grant PID2023-146210NB-I00; Rodrigo et al. 2012, 2024; Rodrigo & Solano 2020).

**AI use.** Anthropic's Claude, through Claude Code, was used extensively under my direction to develop and run the analysis and plotting scripts and to draft and revise the manuscript. OpenAI's ChatGPT was used for additional methodological, numerical, code and manuscript checks. These AI checks are not peer review. I am responsible for the accuracy, attribution and conclusions of the work.
