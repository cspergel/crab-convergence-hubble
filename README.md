# The Crab Nebula's filament convergence date from two decades of Hubble imaging

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24760977.svg)](https://doi.org/10.5281/zenodo.24760977)

Code, archived results and protocol for the Research Note of the AAS
**"The Crab Nebula's Filament Convergence Date from Two Decades of Hubble Imaging"** (C. Spergel, 2026). Submitted to RNAAS on 2 December 2026; the submitted source is `docs/paper/rnaas/crab_note.tex` with `crab_note_figure.pdf`.

The note measures the date at which the Crab Nebula's [S II] filaments, run back at their present speeds, converge,
from Gaia-registered Hubble images 24 years apart (WFPC2 1999.8–2002.0 and WFC3/UVIS 2024.1–2024.2). The protocol-based
translation-only patch measurement was blinded (protocol written after an exploratory look at the same images; expansion and distance scales
masked until the code was frozen). After unblinding, simulated expanding images showed an early bias in translation-only
matching, and remeasuring the real images with the expansion inside each patch removed gave a later date; the note
reports both. Headline numbers (all in `results/`):

| Measurement | Result | File |
|---|---|---|
| Blinded patch fit, 146 patches | 1099.6 ± 2.3 (stat) ± 7.9 (sys) CE | `results/crab_blind_age_results_unblinded.json` |
| Shift between methods (post-unblinding): the blinded matching was translation-only and ignored the 2.7% growth inside each patch | the date moves 7.7 ± 1.9 yr later on the 143 20″ patches both methods accept (± 1.3 yr resampling whole pointings); a difference between methods, not an absolute bias | `results/crab_robustness.json`, `results/crab_final_checks.json` |
| **Adopted: magnification-matched patches (post-unblinding)** | **1108.3 ± 1.7 (stat) CE, with an approximate, method-specific ±5 yr systematic allowance from the whole-image analysis.** This is the reproducible original stopped estimate. Restarted from 1054–1150 CE, later iterations stay within 1107.2–1108.6 (mean 1107.9, scatter 0.3 yr); the fixed 143-patch run gives a later-iteration mean of 1107.3 (scatter 0.2 yr); the 40″ fit does not converge. The date depends on filament selection: knot tracking gives 1101–1112 across brightness quartiles | `results/crab_robustness.json`, `results/crab_convergence_checks.json` |
| Whole-image warp fit (post-unblinding; three filters plus 1994–95 imaging) | 1108.3 ± 0.8 (stat) ± 5.1 (sys) CE; largest systematic term the 4.3 yr spread between filters; 1108.2 CE in F673N alone; ordinary least squares gives 1115.3 and is excluded for its sensitivity to outliers | `results/crab_extended_global.json` |
| Dates by position angle vs Martin et al. 2025 (digitised) | east and west sectors early, as Martin et al. find; eight-sector r = 0.87 about our centre but 0.10 about Martin et al.'s, so the full pattern is not robust | `results/crab_robustness.json`, `results/crab_final_checks.json` |
| Expansion-parallax distance (with SITELLE 2022 velocities) | 1.81 ± 0.24 kpc (from analysis variants) at the blinded date, conditional on equal mean widths (light-weighted); 1.55–2.18 with the major or minor width; count weighting 1.61 (1.39–1.98); consistent with, not a test of, VLBI | `results/crab_blind_age_results_unblinded.json` |
| Blinded fit with the WFC3 pixel scale from the WCS determinant (post-unblinding) | 1101.5 CE (+1.9 yr); the matched 20″ estimate changes by −0.03 yr at the original stopping criterion and −0.15 yr in the later-iteration mean | `results/crab_convergence_checks.json` |
| Pulsar trace-back | depends on the adopted centre (1104 vs 1179 CE with the VLBI motion), so it cannot test 1054 | `results/crab_blind_age.json`, `results/crab_extended_*.json` |
| Exploratory re-imaging (not blind) | fine-structure correlation 0.945 (0.181 unmoved) | `results/crab_epoch_reimaging.json` |
| Rewind curve (not blind; the social figure) | correlation against years rewound: 0.181 unmoved, 0.945 at Hubble's epoch; any convergence date 1071–1146 CE gives 0.938–0.947, so the curve does not pin the rate | `results/rewind_curve.json`, `results/rewind_curve.png` |

The protocol, its amendment, the frozen code and the unblinded results were committed to a private git repository in
that order on 1 December 2026. [`PROVENANCE.md`](PROVENANCE.md) lists those commits, their timestamps and what each
contained, and explains what the record can and cannot show.

## Notes on two archived labels

Archived results are kept exactly as produced, so two labels inside them are corrected here instead:

- `results/crab_vs_literature.json`, top-level note: "blind = pre-registered" means the protocol was committed in advance to
  the author's private repository with the numerical scales masked; it was not registered in a public, independent registry.
- `results/crab_robustness.json`, `magnification_matched.method`: "Iterated to convergence": the original stopping criterion was met
  for the 10″ and 20″ fits, but continued iteration does not reliably converge for the 20″ fit (it keeps varying by about
  0.3 yr), and the 40″ run stopped at the iteration cap without converging (`results/crab_convergence_checks.json`).

## What is here

```
tools/
  crab_sitelle2022.py          our fit of the public 2022 CFHT SITELLE SN3 cube (velocity components -> crab2022_points.npz)
  paper/
    crab_epoch_reimaging.py    exploratory: the 2022 model re-imaged at Hubble's 2000 epoch (not blind; commit 4ad6277)
    crab_blind_age_seal.py     draws the sealed blinding values (once)
    crab_blind_age.py          the blind analysis (frozen at db8094a; SCALE_FROM_DET opt-in added at bdd2fa3)
    crab_blind_age_pulsar.py   Follow-up A: the pulsar's proper motion from every usable HST image (frozen at bdd2fa3)
    crab_blind_age_figure.py   the blind-result plate
    crab_blind_age_blocks.py   post-unblinding: block resampling of whole pointings and sky cells (not blind)
    crab_resampling_control.py post-unblinding: the unmoved model's correlation through both resampling paths
    crab_robustness.py         post-unblinding referee checks (NOT blind): PA sectors vs Martin+2025, clipping/loss,
                               patch-position bias (analytic, ODR/SIMEX, injection-recovery) and a magnification-matched
                               remeasurement (-> results/crab_robustness.{json,png,pdf})
    crab_final_checks.py       post-unblinding checks added after the final outside review (NOT blind): the sector
                               dates' sensitivity to the centre, and a whole-pointing bootstrap of the paired shift
    crab_convergence_checks.py post-unblinding convergence tests (NOT blind): the 20″ correction from many starting dates
                               and centres, a fixed sample, the determinant WFC3 pixel scale, and 40″ with more iterations
    crab_note_figure.py        Figure 1 of the note (PNG + vector PDF)
    fig_rewind_curve.py        the rewind curve: fine-structure correlation against years rewound (not blind)
    crab_extended.py           extended analysis (designed after unblinding, NOT blind)
    crab_vs_literature.py      comparison with published convergence dates (NOT blind)
    crab_round2_*.py           Round 2: knot tracking, errors-in-variables fit, exposure-split null, plate (NOT blind)
results/                       archived JSON outputs and figures, exactly as produced (see "Changes" below)
docs/research/                 the protocol (with its amendments, deviations, results and Follow-up A),
                               the extended analysis, Round 2, and the prior-art notes
docs/paper/                    the note text (short-form-rnaas.md) and the AASTeX packet (rnaas/)
```

**Path note.** The documents were written in the original repository, where the archived outputs lived in
`docs/research/figures/`. Here those same files are in `results/`; every `docs/research/figures/<name>` in the
documents is `results/<name>`. The scripts have been updated to read and write `results/`.

**Blind vs not blind.** Only `crab_blind_age.py` (measurements 1–4 of the protocol) and `crab_blind_age_pulsar.py`
(Follow-up A) were run blind. Everything labelled extended, Round 2, block resampling or resampling control was
designed after unblinding and is reported as such in its document.

## Environment

The archived results were produced on Windows 11 with:

- Python 3.13.4
- numpy 2.5.5, scipy 1.18.1, astropy 8.0.3, astroquery 0.4.12, matplotlib 3.11.2, pillow 13.0.0, emcee 3.1.6,
  h5py 3.16.0 (pinned in `requirements.txt`)

```
python -m venv .venv
.venv/Scripts/activate        # Windows; on Linux/macOS: source .venv/bin/activate
pip install -r requirements.txt
```

The scripts were run as `python -I <script>` (isolated mode); each one adds its own folder to the import path.

## Getting the data

No raw data are redistributed here. Everything is public from the archives below. The protocol
(`docs/research/2026-12-01-crab-blind-age-protocol.md`, "Data") gives the first 16 hex digits of the SHA-256 of every
input file used for the blind run, so a reader can check that they have the same files.

**Hubble (MAST, https://mast.stsci.edu).**
The Hubble observations used are collected under the MAST dataset DOI [10.17909/sbt3-3d59](https://doi.org/10.17909/sbt3-3d59) (168 observations: programs 8222, 17500, 5206 and 5354 in F502N, F631N and F673N, including the Hubble Legacy Archive mosaics).

- Program **8222** (PI J. Hester), WFPC2, F673N: the Hubble Legacy Archive drizzled WF mosaics
  `hst_08222_0N_wfpc2_f673n_wf_drz.fits`, N = 1–8, plus the single exposures of pointing 04
  (`hst_08222_04_wfpc2_f673n_wf_01_drz.fits`, `..._wf_02_drz.fits`) for the noise nulls.
- Program **17500**, WFC3/UVIS, F673N: `if850N040_drc.fits`, N = 1–6.
- Extended analysis only: F502N and F631N from programs 8222 (WFPC2 PC) and 17500 (`if850?030_drc.fits`,
  `if850?050_drc.fits`), and programs **5206** and **5354** (WFPC2, 1994–1995: F673N, F502N, F631N).
- Follow-up A: 97 images from 20 programs (5206, 5354, 6129, 8222, 8552, 10526, 11234, 12381, 12434, 12748, 12912,
  13043, 13109, 13196, 13348, 13510, 13751, 13772, 14329, 17500). `crab_blind_age_pulsar.py manifest` rebuilds the
  manifest from MAST by the protocol's rule and `download` fetches it (about 28 GB); the list actually used is in
  `results/crab_blind_age_followup_a_images.json`. A manifest built today can differ if MAST has changed.

**CFHT SITELLE (Canadian Astronomy Data Centre, https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca).**
The SN3 (647.7–685 nm) cube of the Crab observed 2022-12-26, file `2826976z.hdf5` (29.5 GB; raw frames under program
22BD14, the cube filed under queue run 22BQ15, reduced by the ORBS pipeline).

**Gaia DR3 (https://gea.esac.esa.int/archive/ or any TAP mirror).** Field stars around the Crab, saved as `gaia.csv`
with the columns the scripts read. The original query was not archived word for word; this reconstruction returns the
same columns and region (about 1,070 sources):

```sql
SELECT source_id, ra, dec, ra_error, dec_error, pmra, pmdec, pmra_error, pmdec_error, parallax,
       phot_g_mean_mag, ruwe
FROM gaiadr3.gaia_source
WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', 83.6331, 22.0145, 0.12))
  AND phot_g_mean_mag < 20
```

A re-queried file may not reproduce the protocol's checksum (row order and formatting differ between services).
`results/gaia_source_ids.txt` lists the exact source IDs used (1,071 stars) and the original file's SHA-256, so a re-query can
be checked star by star.
Gaia data are used only as the astrometric reference frame and are not redistributed (see `DATA-LICENSES.md`).

**Filter curves (SVO Filter Profile Service, http://svo2.cab.inta-csic.es/theory/fps/).** VOTables for
`HST/WFPC2-WF.F673N` and `HST/WFC3_UVIS1.F673N`, saved as `HST_WFPC2-WF.F673N.xml` and `HST_WFC3_UVIS1.F673N.xml`
in one folder (`--svo`).

**Extended analysis only:** the POSS-I E plate 070U (1951.85) from the STScI Digitized Sky Survey (`--plate`).

## Reproducing the results

Paths in capitals are folders you choose. Steps 3 and 4 depend on random sealed values; rerunning them with a new
draw gives different *blinded* numbers but, with `CRAB_UNBLIND=1`, the same unblinded ones.

**1. The SITELLE model** (needed by the re-imaging, the distance and Round 2):

```
python -I tools/crab_sitelle2022.py fit    CUBE/2826976z.hdf5 MODEL --workers 6
python -I tools/crab_sitelle2022.py centre MODEL
python -I tools/crab_sitelle2022.py bin    MODEL MODEL/crab_filaments.bin
```

`fit` writes `MODEL/tiles/` and `MODEL/wcs.npz`; `bin` writes `MODEL/crab2022_points.npz` (every coherent component:
RA, Dec, velocity, line fluxes, cube pixel). `bin` also places the points on a Hubble colour photograph of M1 for a
display file: set `CRAB_PHOTO` to a north-up JPEG of the ESA/Hubble M1 mosaic (heic0515) covering a 6.41′ field
centred at RA 5h34m32.53s, Dec +22°00′54.87″. The photograph only sets the display columns (`east_*`, `north_*`,
`toward_ly`, colours); the columns the note's scripts read (`ra`, `dec`, `v_kms`, line fluxes, `cube_x`, `cube_y`)
come from the cube's own WCS and fit.

**2. Exploratory re-imaging (not blind; Figure 1a–c of the first version of the note's figure):**

```
python -I tools/paper/crab_epoch_reimaging.py run --model MODEL --gaia GAIA/gaia.csv --hst2000 HST8222 \
    --hst2000exp HST8222_EXP --hst2024 HST17500 --svo SVO --work REIMAGE
python -I tools/paper/crab_epoch_reimaging.py figure --work REIMAGE      # -> results/crab_epoch_reimaging.{png,json}
```

**3. The blind analysis (protocol measurements 1–4):**

```
python -I tools/paper/crab_blind_age_seal.py SEALED/blind.json            # once; never opened before unblinding
python -I tools/paper/crab_blind_age.py run --hst2000 HST8222 --hst2000exp HST8222_EXP --hst2024 HST17500 \
    --gaia GAIA/gaia.csv --sitelle MODEL/crab2022_points.npz --svo SVO --sealed SEALED/blind.json --work BLIND
CRAB_UNBLIND=1 python -I tools/paper/crab_blind_age.py run ...same arguments...
```

This writes `BLIND/results_blinded.json` and `BLIND/results_unblinded.json` (archived as
`results/crab_blind_age_results_{blinded,unblinded}.json`).

**4. Follow-up A (the pulsar from every usable HST image; blinded separately):**

```
python -I tools/paper/crab_blind_age_seal.py SEALED/followup_a.json --followup-a
python -I tools/paper/crab_blind_age_pulsar.py manifest --out FUA/manifest.json
python -I tools/paper/crab_blind_age_pulsar.py download --manifest FUA/manifest.json --dir FUA_DATA
python -I tools/paper/crab_blind_age_pulsar.py measure --manifest FUA/manifest.json --dir FUA_DATA \
    --gaia GAIA/gaia.csv --sealed SEALED/followup_a.json --work FUA [--jobs 6]
python -I tools/paper/crab_blind_age_pulsar.py fit --work FUA --sealed SEALED/followup_a.json \
    --centre-json BLIND/results_unblinded.json
```

Run `measure` and `fit` again with `CRAB_UNBLIND=1` for the unblinded result (`FUA/followup_a_unblinded.json`,
archived as `results/crab_blind_age_followup_a_unblinded.json`; the per-image list as
`results/crab_blind_age_followup_a_images.json`).

**5. Plates and post-unblinding checks:**

```
python -I tools/paper/crab_blind_age_blocks.py --work BLIND                      # -> results/crab_blind_age_blocks.json
python -I tools/paper/crab_blind_age_figure.py --work BLIND --hst2024 HST17500 --hst2000 HST8222 \
    --followup_a results/crab_blind_age_followup_a_unblinded.json               # -> results/crab_blind_age.{png,json}
python -I tools/paper/crab_resampling_control.py --run REIMAGE --model MODEL --svo SVO
                                                                                 # -> results/crab_resampling_control.json
python -I tools/paper/crab_robustness.py --work BLIND --gaia GAIA/gaia.csv      # NOT blind; -> results/crab_robustness.{json,png,pdf}
                                                                                 # (needs the HST images named in BLIND/registrations.json; ~10 min)
python -I tools/paper/crab_final_checks.py --work BLIND --cache ROBUST          # NOT blind; -> results/crab_final_checks.json
                                                                                 # (ROBUST: crab_robustness.py's cache, default BLIND/../robustness; ~10 s)
python -I tools/paper/crab_convergence_checks.py --work BLIND --gaia GAIA/gaia.csv --robustness-cache ROBUST \
    --cache CONVERGENCE                                                          # NOT blind; tens of minutes
                                                                                 # -> results/crab_convergence_checks.json
python -I tools/paper/crab_note_figure.py --blind BLIND                          # -> results/crab_note_figure.{png,pdf,json}
                                                                                 # (reads results/crab_robustness.json and crab_final_checks.json)
python -I tools/paper/fig_rewind_curve.py --run REIMAGE --model MODEL --svo SVO  # -> results/rewind_curve{.png,_wide.png,.json}
```

**6. Extended analysis (NOT blind; `docs/research/2026-12-01-crab-extended-analysis.md`).** It finds the Hubble images
under `$CRAB_SCRATCH` (default `./data`) in these folders: `dl_hst8222/` (8222 F673N WF mosaics), `dl_ext_8222/`
(8222 PC F502N/F631N), `dl_fuA/` (5206, 5354), `dl_hst17500/` and `dl_ext_17500/` (17500 F673N; F502N/F631N).

```
python -I tools/paper/crab_extended.py global   --work EXT --gaia GAIA/gaia.csv
python -I tools/paper/crab_extended.py pulsar   --work EXT
python -I tools/paper/crab_extended.py accel    --work EXT
python -I tools/paper/crab_extended.py distance --work EXT --sitelle MODEL/crab2022_points.npz
python -I tools/paper/crab_extended.py plates   --work EXT --gaia GAIA/gaia.csv --plate DSS/poss1e_070U.fits
python -I tools/paper/crab_vs_literature.py --work EXT                    # -> results/crab_vs_literature.{png,json}
```

`EXT/extended_<name>.json` are archived as `results/crab_extended_<name>.json`.

**7. Round 2 (NOT blind; `docs/research/2026-12-02-crab-round2.md`):**

```
python -I tools/paper/crab_round2_knots.py --work R2 --blindwork BLIND --gaia GAIA/gaia.csv --T 17
python -I tools/paper/crab_round2_fit.py   --work R2 --blindwork BLIND --sitelle MODEL/crab2022_points.npz \
    --out R2/round2_fit.json                                              # archived as results/crab_round2_fit.json
python -I tools/paper/crab_round2_null.py tools/paper SCRATCH             # needs SCRATCH/crab_blind/work/registrations.json
                                                                          # and SCRATCH/dl_gaia_crab/gaia.csv;
                                                                          # -> SCRATCH/r2/work/null_split.json
python -I tools/paper/crab_round2_figure.py --fit R2/round2_fit.json --knots R2/knots_T17.json \
    --out results/crab_round2.png                                         # -> results/crab_round2.{png,json}
```

(`crab_round2_knots.py`'s docstring lists a `--hst2024` argument that the script does not take; it reads the 2024
mosaic from the blind run's work folder.)

**Quick check without any raw data.** With the blind run's work folder, `crab_blind_age_blocks.py` reproduces
`results/crab_blind_age_blocks.json` exactly (checked for this release), and `crab_vs_literature.py` reproduces
`results/crab_vs_literature.json` byte for byte from the extended analysis's work folder.

## Changes from the code and documents as originally run

The analysis code is unchanged except:

- every output path `docs/research/figures/` (and, in `fig_rewind_curve.py`, `docs/paper/figures/social/`) became
  `results/` (path strings and docstrings only);
- `tools/paper/crab_extended.py`: the default download folder was a path on the author's machine; it is now
  `$CRAB_SCRATCH`, defaulting to `./data`;
- `tools/crab_sitelle2022.py`: the default output folder and the colour photograph pointed into the private
  repository; they are now `build/` and `$CRAB_PHOTO`, and two docstring sentences about how the display file is used
  elsewhere were shortened.

The archived results are unchanged except `results/crab_resampling_control.json` and `results/rewind_curve.json`,
whose two `inputs` paths each (local folders on the author's machine) now read `<local scratch>/...`. `docs/paper/short-form-rnaas.md` is the clean final text of the note (the AASTeX source is `docs/paper/rnaas/crab_note.tex`). The other documents are unchanged except
non-scientific edits: a local scratch path in
`docs/research/2026-12-02-crab-round2.md`, and a comment in `docs/paper/rnaas/crab_note.tex`. The original bytes of
every file are in the `provenance-history` branch if it is published (see `PROVENANCE.md`).

## AI use

As stated in the note: the analysis and figure code, the figures and the text were prepared with extensive assistance
from Anthropic's Claude (through Claude Code), which wrote and ran the scripts and drafted the manuscript under the
author's direction; OpenAI's ChatGPT and Google's Gemini were used for methodological, numerical, code and manuscript checks; these AI checks are not peer review. The author is responsible for the content.
This repository was assembled the same way.

## Licences and citation

- Code (`tools/`): MIT. Text, figures and results (`docs/`, `results/`, this README): CC BY 4.0. See `LICENSE`.
- Third-party data and their terms: `DATA-LICENSES.md`.
- Cite the note (DOI to be added on publication) and this repository (`CITATION.cff`).

## Acknowledgements

Based on observations made with the NASA/ESA Hubble Space Telescope, obtained from MAST at the Space Telescope Science
Institute, which is operated by the Association of Universities for Research in Astronomy, Inc., under NASA contract
NAS 5-26555. Based on observations obtained with SITELLE at the Canada-France-Hawaii Telescope, retrieved from the
Canadian Astronomy Data Centre. This work has made use of data from the European Space Agency (ESA) mission Gaia
(https://www.cosmos.esa.int/gaia), processed by the Gaia Data Processing and Analysis Consortium (DPAC,
https://www.cosmos.esa.int/web/gaia/dpac/consortium). This research has made use of the SVO Filter Profile Service
(Rodrigo et al. 2012; Rodrigo & Solano 2020). The Digitized Sky
Surveys were produced at the Space Telescope Science Institute under U.S. Government grant NAG W-2166.
