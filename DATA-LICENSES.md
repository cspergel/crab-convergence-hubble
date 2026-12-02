# Third-party data

No raw third-party data files are included in this repository. The scripts download or read them from the archives
below, and the results contain only measurements derived from them.

| Data | Source | Terms | How it is used here |
|---|---|---|---|
| Hubble Space Telescope images (programs 8222, 17500, 5206, 5354 and the 16 further programs of Follow-up A) | MAST, Space Telescope Science Institute | Public archival data (NASA). Acknowledgement requested: "Based on observations made with the NASA/ESA Hubble Space Telescope, obtained from MAST at the Space Telescope Science Institute, which is operated by AURA, Inc., under NASA contract NAS 5-26555." | Measured directly. Figures in `results/` show Hubble images (for example Figure 1 panel a) with that credit. |
| CFHT SITELLE SN3 cube of the Crab, 2022-12-26 (`2826976z.hdf5`; raw frames 22BD14, queue run 22BQ15) | Canadian Astronomy Data Centre (CADC) | Open Government Licence – Canada (https://open.canada.ca/en/open-government-licence-canada). Credit CFHT and CADC. | Fitted by `tools/crab_sitelle2022.py`; only derived quantities (velocities, distances, re-imaged emission in figures) appear here. This repository is non-commercial research; whether these terms also cover derived products in a commercial app is a separate question the author is confirming with CADC. |
| Gaia DR3 | ESA Gaia Archive (ESA/Gaia/DPAC) | CC BY-NC 3.0 IGO (https://creativecommons.org/licenses/by-nc/3.0/igo/), with the Gaia acknowledgement. | Used only as the astrometric reference frame (the star list itself is not redistributed; `results/gaia_source_ids.txt` gives only the source IDs and a checksum) (field-star positions and proper motions for registration) and, after unblinding, as a comparison value for the pulsar's proper motion. Not redistributed. The results quote one Gaia DR3 record, the Crab pulsar's position and proper motion (`results/crab_epoch_reimaging.json`, and comparison values in the protocol), with attribution. |
| SVO Filter Profile Service curves (HST/WFPC2-WF.F673N, HST/WFC3_UVIS1.F673N) | Spanish Virtual Observatory | Free use with acknowledgement (Rodrigo et al. 2012; Rodrigo & Solano 2020). | Read by the re-imaging scripts; not redistributed. |
| POSS-I E plate 070U (1951) | STScI Digitized Sky Survey | Research use with STScI's requested acknowledgements; plate copyright in the FITS header ("STScI/AURA"). | Extended analysis only, which found it failed a consistency check; only derived measurements (`results/crab_extended_plates.json`). |

The comparison in `crab_vs_literature` uses published values only, cited in
`docs/research/2026-12-01-crab-extended-analysis.md` and `docs/research/2026-12-01-crab-prior-art.md`.

The 3D map of Martin, Milisavljevic & Drissen (2021; GPL-3.0) is read only by the optional `register` and `compare`
validation steps of `tools/crab_sitelle2022.py`, is not needed for any result of the note, and is not redistributed.
