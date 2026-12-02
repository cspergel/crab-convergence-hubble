# Crab ages, distances and re-imaging: prior art (1 Dec 2026)

A literature search for the Crab re-imaging and blind-age work. Numbers marked "via" were read from another paper's
table, not from the original.

## Convergence dates, ages, distances

| Quantity | Result | Data / method | Reference |
|---|---|---|---|
| Convergence | 1172 (no error) | early plates | Duncan 1939 (via Martin+2025) |
| Convergence | ~1140; 1140 ± 15 | 132 filaments, closest approach | Trimble 1968, AJ 73, 535 |
| Convergence | 1120 ± 7 | re-fit of Trimble's data | Wyckoff & Murray 1977, MNRAS 180, 717 (via Martin+2025) |
| Convergence | 1130 ± 16; e = 1.160(15)e-3 /yr | 50 features, 1939-1992 plates | Nugent 1998, PASP 110, 831 |
| Convergence | 1091 ± 34 (optical); radio nebula ~1226-1255 ± 27 | Bayesian re-analysis; VLA 1982-2012 image scaling | Bietenholz & Nugent 2015, MNRAS 454, 2416 (arXiv:1509.04687) |
| Undecelerated date (N jet) | 1055 ± 24 | Subaru 2008 vs KPNO 1988 [O III] | Rudie, Fesen & Yamada 2008, MNRAS 384, 1200 |
| Convergence | 1105.5 ± 0.5 (fit); 1140.5 ± 1.4 (closest approach); centre ± 1.2" | CFHT 2007/2016/2019, 19,974 vectors, Gaia DR3 frame | Martin+2025, MNRAS, doi:10.1093/mnras/staf1597 (arXiv:2502.19632) |
| Pulsar trace-back | 1067 ± 138, 1114 ± 78, 947 ± 138 CE (three centres) | HST 1995-2005, pulsar 12.5 ± 0.4 ± 2.0 mas/yr | Kaplan+2008, ApJ 677, 1201 (arXiv:0801.1142) |
| Pulsar motion | (-11.51 ± 0.10, +2.30 ± 0.06) mas/yr | Gaia DR3 | Gaia Collaboration 2022 |
| Distance, pulsar motion | 1.90 +0.22/-0.18 kpc; (-11.34 ± 0.06, +2.65 ± 0.14) mas/yr | EVN VLBI parallax | Lin+2023, ApJ (arXiv:2306.01617) |
| Distance | 2.08 +0.78/-0.45 kpc | Gaia EDR3 | Antoniadis 2021, RNAAS (arXiv:2012.06335) |
| Distance | ~1.93 kpc mean of 12 methods ("2.0 ± 0.5") | review | Trimble 1973, PASP 85, 579 |
| Acceleration | m = 1.040 ± 0.039 (filaments), 1.264 ± 0.049 (synchrotron) | R ∝ t^m | Bietenholz & Nugent 2015 |
| Acceleration | v/v_h = 1.06; theory 6/5 | proper motions + 3D hydro | Martin+2025; Chevalier 1977; Yang & Chevalier 2015 |

The 2024 HST data: Blair+2026 (ApJ 997, 81; arXiv:2512.11103), GO 17500, measured only two feature shifts
(3.7" and 2.8" ± 0.1") against WFPC2 2000. The authors call it "the springboard for ongoing detailed studies"; their
co-authors include the SITELLE group. The risk of being scooped on a full HST 2000-2024 convergence date is high.

3D Crab models: Lawrence+1995; Čadež+2004; Martin, Milisavljevic & Drissen 2021 (MNRAS 502, 1864); Ding+2026
(ApJ 1007, 130; arXiv:2606.26231). Ding+2026 used what is probably the same 2022 SITELLE cube as ours (program 22BD14):
cite it, and check its archive status. Both 3D papers assume 2 kpc.

## What is new (search-based; absence of evidence, medium confidence)

- **Expansion-parallax distance from SITELLE velocities against HST angular rates, tested against VLBI 1.90 kpc.** No
  modern Crab expansion parallax was found, so this would be the first check of a 3D Crab model's depth axis.
  The most novel item.
- **HST 2000 to 2024 image-to-image convergence date.** Unpublished as a result; the method (image magnification) is
  established in radio (Bietenholz) and for planetary nebulae (Palen+2002).
- **Blind, pre-registered analysis.** No blinded SNR age, expansion or distance study was found.
- **Re-imaging a 3D model at an archival epoch.** Apparently unpublished for any SNR. But under exact homologous
  expansion it is equivalent to scaling the 2D image, so it tests sky-plane kinematics only, not the depth axis.
  Present it as a technique and a test of the time dimension, not as validation of the depths.
- **Pulsar trace-back age.** A replication of Kaplan+2008, unless the precision improves to about 10-20 yr. It needs
  the centre to about 0.1", plus a pulsar proper-motion systematic: published motions differ by ~1.8 mas/yr in Dec,
  which is ~1.7" over 970 yr.
- **Acceleration.** Established; a consistency check.

Method systematics: Martin+2025 get 1105.5 and 1140.5 from the same data by two estimators. Any convergence date
needs an estimator systematic, not just a statistical error.

## Venues

- **MNRAS Letters:** the combined result (convergence date, depth-validated parallax, blinding). Home of Martin+2025 and BN15.
- **RNAAS:** fast, and good for staking a claim on the HST date given the scoop risk.
- **ApJL:** suits a striking result, e.g. a parallax distance competitive with VLBI.
- **PASP:** the blinding methodology or the re-imaging technique.

Pre-register the protocol on OSF or Zenodo to get a DOI and a timestamp (a public posting: needs Craig's approval).

Not verified: the full texts of Trimble 1968/1973, Wyckoff & Murray 1977 and Nugent 1998; whether the 22BD14 cube is public.
