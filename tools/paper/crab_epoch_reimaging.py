"""The Crab re-imaged at an archival epoch: our 2022 model, moved back in time, against Hubble's own pictures.

WHAT IS TESTED. Our Crab model (tools/crab_sitelle2022.py: every coherent line component of a 2022-12-26 CFHT SITELLE
cube, epoch T = 2022.9847) puts each filament where SITELLE saw it in 2022 and gives its depth as v / e, with
e = 1 / (T - t_conv) from free (homologous) expansion since a convergence date t_conv (Martin et al. 2025, MNRAS,
doi 10.1093/mnras/staf1597: 1105.5 +- 0.5 CE). The same assumption predicts where every filament was on the SKY at any
other date t: about the expansion centre c, X(t) = c + s (X(T) - c) with s = 1 + (t - T) e. Hubble imaged the Crab in
[S II] (F673N) in 1999-2002 (WFPC2) and again in 2024 (WFC3/UVIS), so the prediction can be "imaged" as those cameras
saw it and compared. The test is sky-plane only: it checks e (hence the depth scale v / e of the whole model) and how
far the filaments depart from one homologous flow; it does not check any single filament's depth.

DATA (all public; nothing here is shipped in the app).
  - Our model: crab2022_points.npz (positions on the cube's pixel grid, velocities, line fluxes) and the fit's tiles
    (the per-pixel continuum, which shows the field stars), from tools/crab_sitelle2022.py. SITELLE data: CFHT, CADC,
    Open Government Licence - Canada.
  - HST program 8222 (PI J. Hester), WFPC2 F673N, 8 pointings, 1999.78-2002.02: the Hubble Legacy Archive's combined
    WF mosaics hst_08222_0N_wfpc2_f673n_wf_drz.fits (and the single exposures _wf_01/_wf_02 for the noise null).
  - HST program 17500, WFC3/UVIS F673N, 6 pointings, 2024.14-2024.18: if850N040_drc.fits.
    HST data: NASA/ESA Hubble Space Telescope, obtained from MAST at STScI (operated by AURA under NASA contract
    NAS 5-26555). Public.
  - Gaia DR3 (ESA/Gaia/DPAC; queried through the ARI Heidelberg TAP mirror): positions and proper motions of the field
    stars (registration) and of the Crab pulsar (its birthplace). Used here for measurement only (Gaia data are
    CC BY-NC per the repo's licensing note; nothing from Gaia is shipped).
  - Filter curves: SVO Filter Profile Service (HST/WFPC2-WF.F673N, HST/WFC3_UVIS1.F673N).

METHOD.
  1. Registration on STARS ONLY (the filaments never enter it, so the test is not circular). SITELLE: 2-D Gaussian
     centroids of ~250 isolated Gaia stars (RUWE < 1.4) in the fit's continuum map, at T, against a cubic polynomial
     from cube pixels to Gaia's standard coordinates (the cube's TAN WCS carries no SIP terms: ~0.3" of distortion and
     a 3e-4 anisotropic scale error, both removed; held-out stars 0.021" median). Each HST image: Gaia stars propagated
     to its own epoch, matched by offset voting, then a similarity (shift, rotation, scale) fitted (20-50 stars per
     image, 0.003-0.016" rms; the old WFPC2 drizzle scale is off by up to 5.5e-4, fitted out).
  2. The model "imaged" in F673N: each component's [S II] 6718 + 6733 (and Halpha / [N II], which the filter does not
     pass) times the filter's transmission at its own Doppler-shifted wavelength (barycentric velocity, vacuum rest
     wavelengths; the blue-shifted far side partly falls out of the band, as it does for Hubble).
  3. Each HST image resampled onto the SITELLE grid through the two star solutions, after smoothing to SITELLE's
     resolution (stars: Gaussian sigma 1.27 px = 0.40"). Field stars (Gaia, radius by magnitude) masked in both; both
     high-passed (sigma 6 px, masked normalised convolution) so the smooth synchrotron light and slow gradients drop out.
  4. Displacements: the sky cut into square patches (72 px = 22.8", and 40 px = 12.7" as a check); in each, the shift
     d that best maps the 2022 model onto the HST image (integer normalised cross-correlation, then least squares with
     a cubic-spline shift, a gain and an offset). Each patch's position is the gradient-power-weighted centroid of the
     model inside it (where the correlation's signal is), not the patch centre: for a homologous flow the displacement
     varies by e |t - T| across a patch, so the geometric centre biases e (it did by ~1.5% before this was fixed).
  5. Fit: d_i = (t_i - T) (e X_i - b + rho J X_i), linear in (e, b, rho); c = b / e is the expansion centre in the
     absolute (Gaia) frame, where all filaments were at t_conv. An extra per-patch scatter is set so chi^2 / dof = 1;
     iterative 4-sigma clipping; errors by bootstrap over patches. Registration adds < 1e-6 / yr to e (the per-image
     scale errors, ~5e-5, over 22 years and 8 images).
  6. Predictions compared: (a) Martin et al. 2025, t_conv 1105.5; (b) no motion (the model as it is, 2022);
     (c) the app's previous e = 1.160e-3 (Nugent 1998's rate at his epoch, i.e. t_conv 1160.9 seen from T);
     (c') Nugent 1998's convergence date 1130.
  7. Non-homology (the evidence cone's f_h, a fractional error of v / e per element): per patch, the radial
     displacement over the homologous prediction minus 1, its intrinsic scatter fitted by maximum likelihood with two
     noise floors: the 2024 fit's scatter (model-side systematics + WFC3 noise; the 1.2-year baseline makes real
     departures ~20x smaller there) and, conservatively, the 2000 tangential scatter (pure homology moves nothing
     tangentially). Photon noise from the exposure split (exposure 1 vs 2 of each 2000 visit) is ~0.02" per axis.
  8. Whole-image check: the model re-imaged at the mosaic's mean epoch for each prediction, correlated with the
     high-passed Hubble mosaic (light-weighted, unlike the patch fit), and a scan in e.

RESULT (1 Dec 2026 run; every number in crab_epoch_reimaging.json).
  - Re-imaged at 2000.35, the model's fine structure correlates 0.945 with Hubble's (0.181 left at 2022 positions):
    no motion is excluded at ~390 sigma. The expansion centre lands 0.3" W, 0.4" S of the Crab pulsar's 1054
    birthplace from its Gaia DR3 proper motion (centre +-0.3/0.4"): independent, and within 1 sigma.
  - The rate: t_conv 1127 +- 2 (23" patches), 1132 +- 1 (13"), 1126 (outer), 1137 (inner), 1126 (whole image,
    light-weighted): every 2000-based estimate lies in 1126-1144, later than Martin et al.'s 1105.5 (+9 sigma
    statistical) and consistent with Nugent's 1130. Our own 2024 forward test (1.2 yr, registration-limited, a rotation
    term of 8% of e hints at its systematics) gives 1092 +- 12. The app's previous e (1.160e-3) is excluded (-15 sigma).
    Not resolved here: [S II] (F673N) vs the lines Martin et al. measured, their 2007-2019 baseline, and how a mean of
    per-feature dates weights noisy features (E[1/x] > 1/E[x] pulls a mean date earlier); a second archival epoch
    would decide it.
  - After one homologous flow, patch residuals are 0.04-0.10" radial and 0.05-0.13" tangential (growing with
    radius), above WFPC2 photon noise (0.018") and the 2024 floor (0.043"). Patch-scale f_h: 0.026-0.030 with the 2024
    floor as noise, 0.007-0.008 with the tangential scatter as noise.

LIMITS (read before quoting a number).
  - Sky-plane only. It tests e and homology, which set the model's depth SCALE (z = v / e) and its spread; it cannot see
    an individual filament's depth.
  - The patch fit weights patches about equally; the whole-image correlation weights by light, and bright inner
    structure dominates it. Inner patches (R < 90") move least (< 2") while Hubble's F673N image there also holds the
    synchrotron nebula's own moving fine structure (wisps), which the line model lacks; there a 0.05" systematic is
    a 3% error in e. The inner / outer and weighting differences are reported, not averaged away.
  - Patch-scale f_h averages several filaments per patch; single filaments can depart more. Apparent shifts from 23
    years of brightness evolution are counted as departures, so f_h here is an upper bound at patch scale.
  - The expansion centre is degenerate with nothing (a common proper motion of the nebula moves the convergence point
    with it, so c is the absolute position at t_conv), but it assumes straight-line motion since t_conv.

Usage (python -I; numpy, scipy, astropy, matplotlib, pillow):
    python -I tools/paper/crab_epoch_reimaging.py run --model <crab2022 dir with crab2022_points.npz, wcs.npz, tiles/>
        --gaia <gaia.csv> --hst2000 <dir of hst_08222_0N_wfpc2_f673n_wf_drz.fits> --hst2000exp <dir of _wf_01/_02_drz>
        --hst2024 <dir of if850N040_drc.fits> --svo <dir of SVO filter xml> --work <scratch dir>
    python -I tools/paper/crab_epoch_reimaging.py figure --work <scratch dir>
Writes results/crab_epoch_reimaging.{png,json}.
"""
from __future__ import annotations

import argparse
import csv
import glob
import json
import math
import os
import sys
import warnings
from pathlib import Path

import numpy as np

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT_PNG = ROOT / "results" / "crab_epoch_reimaging.png"
OUT_JSON = ROOT / "results" / "crab_epoch_reimaging.json"
C_KMS = 299_792.458
T22 = 2022.9847                    # the SITELLE cube's epoch (crab_sitelle2022.py)
T_MARTIN, T_NUGENT, E_APP_OLD = 1105.5, 1130.0, 1.160e-3
NY, NX = 2064, 2048                # the cube's pixel grid [y, x]
HPS, SR = 6.0, 18                  # high-pass sigma, search radius (SITELLE px)
LINES = {6718.29: "flux_s2_6718", 6732.67: "flux_s2_6733", 6564.61: "flux_ha", 6585.27: "flux_n2_6585"}


# ---------------------------------------------------------------- geometry
def to_std(ra, de, a0, d0):
    """Gnomonic standard coordinates (deg) of (ra, de) about (a0, d0)."""
    a, d, a0, d0 = map(np.radians, (np.asarray(ra, float), np.asarray(de, float), a0, d0))
    cc = np.sin(d) * np.sin(d0) + np.cos(d) * np.cos(d0) * np.cos(a - a0)
    xi = np.cos(d) * np.sin(a - a0) / cc
    eta = (np.sin(d) * np.cos(d0) - np.cos(d) * np.sin(d0) * np.cos(a - a0)) / cc
    return np.degrees(xi), np.degrees(eta)


def std_to_radec(xi, eta, a0, d0):
    xi, eta, a0, d0 = map(np.radians, (np.asarray(xi, float), np.asarray(eta, float), a0, d0))
    den = np.cos(d0) - eta * np.sin(d0)
    return np.degrees(a0 + np.arctan2(xi, den)), np.degrees(np.arctan2(np.sin(d0) + eta * np.cos(d0), np.hypot(xi, den)))


def poly_design(x, y, order=3):
    u, v = (np.asarray(x, float) - 1024) / 1024, (np.asarray(y, float) - 1032) / 1024
    return np.stack([u ** i * v ** (k - i) for k in range(order + 1) for i in range(k, -1, -1)], 1)


def poly_fit(X, Y, GX, GY, order=3, clip=3.0):
    m = np.ones(len(X), bool)
    for _ in range(6):
        A = poly_design(X[m], Y[m], order)
        cx = np.linalg.lstsq(A, GX[m], rcond=None)[0]; cy = np.linalg.lstsq(A, GY[m], rcond=None)[0]
        B = poly_design(X, Y, order); rx = (B @ cx - GX) * 3600; ry = (B @ cy - GY) * 3600
        rr = np.hypot(rx, ry); m = rr < max(clip * 1.4826 * np.median(rr[m]), 0.03)
    return cx, cy, m, rx, ry


class Sitelle:
    """The cube's pixel grid tied to Gaia by its own field stars."""

    def __init__(self, model_dir: Path, gaia_csv: Path, work: Path):
        w = np.load(model_dir / "wcs.npz")
        self.crpix, self.crval, self.pc = w["crpix"], w["crval"], w["pc"]
        self.A0, self.D0 = float(self.crval[0]), float(self.crval[1])
        self.gaia_csv = gaia_csv
        cache = work / "sitelle_poly3.npz"
        if cache.exists():
            z = np.load(cache); self.cx, self.cy = z["cx"], z["cy"]; self.stats = json.loads(str(z["stats"]))
        else:
            self.cx, self.cy, self.stats = self._register(model_dir)
            np.savez(cache, cx=self.cx, cy=self.cy, stats=json.dumps(self.stats))

    def _register(self, model_dir: Path):
        cont = np.full((NY, NX), np.nan, np.float32)
        for f in sorted(glob.glob(str(model_dir / "tiles" / "strip_*.npz"))):
            z = np.load(f); cont[z["y"], z["x"]] = z["cont"]
        img = -np.nan_to_num(cont)                                   # the fit stores the continuum with this sign
        ra, de, g, ruwe = gaia(self.gaia_csv, T22)
        xi, eta = to_std(ra, de, self.A0, self.D0)
        m = np.linalg.inv(self.pc)
        px = m[0, 0] * xi + m[0, 1] * eta - 1 + self.crpix[0]; py = m[1, 0] * xi + m[1, 1] * eta - 1 + self.crpix[1]
        from scipy.spatial import cKDTree
        t = cKDTree(np.c_[xi, eta] * 3600)
        iso = np.array([len(t.query_ball_point(p, 4.0)) == 1 for p in np.c_[xi, eta] * 3600])
        ok = (px > 10) & (px < NX - 10) & (py > 10) & (py < NY - 10) & (g < 19.5) & (np.nan_to_num(ruwe, nan=9) < 1.4) & iso
        rows = []
        for i in np.flatnonzero(ok):
            c = centroid(img, px[i], py[i], 5)
            if c is not None and c[3] < 0.2 and c[4] < 0.2: rows.append((i, *c))   # well-measured stars only
        R = np.array(rows); idx = R[:, 0].astype(int)
        cx, cy, keep, rx, ry = poly_fit(R[:, 1], R[:, 2], xi[idx], eta[idx], 3)
        h = np.random.default_rng(0).random(len(idx)) < 0.5
        ax, ay, *_ = poly_fit(R[h, 1], R[h, 2], xi[idx][h], eta[idx][h], 3)
        B = poly_design(R[~h, 1], R[~h, 2]); held = np.hypot(B @ ax - xi[idx][~h], B @ ay - eta[idx][~h]) * 3600
        lin = poly_fit(R[:, 1], R[:, 2], xi[idx], eta[idx], 1)
        M1 = np.array([[lin[0][1], lin[0][2]], [lin[1][1], lin[1][2]]]) / 1024          # the cube WCS's own scale vs Gaia's
        stats = dict(n_stars=int(keep.sum()), n_cand=int(len(idx)), rms_x=float(rx[keep].std()), rms_y=float(ry[keep].std()),
                     held_out_median=float(np.median(held)), linear_only_rms=float(np.sqrt(np.mean(lin[3][lin[2]] ** 2 + lin[4][lin[2]] ** 2) / 2)),
                     wcs_scale_ratio_x=float(np.linalg.norm(M1[:, 0]) / np.linalg.norm(self.pc[:, 0])),
                     wcs_scale_ratio_y=float(np.linalg.norm(M1[:, 1]) / np.linalg.norm(self.pc[:, 1])),
                     star_sigma_px=float(np.median(R[:, 3])))
        return cx, cy, stats

    def std(self, x, y):
        B = poly_design(np.ravel(x), np.ravel(y))
        return (B @ self.cx).reshape(np.shape(x)), (B @ self.cy).reshape(np.shape(x))

    def pix(self, xi, eta):
        """Inverse of std (Newton steps from the linear WCS)."""
        m = np.linalg.inv(self.pc)
        x = m[0, 0] * xi + m[0, 1] * eta - 1 + self.crpix[0]; y = m[1, 0] * xi + m[1, 1] * eta - 1 + self.crpix[1]
        for _ in range(4):
            gx, gy = self.std(x, y)
            x = x + m[0, 0] * (xi - gx) + m[0, 1] * (eta - gy); y = y + m[1, 0] * (xi - gx) + m[1, 1] * (eta - gy)
        return x, y


def gaia(path: Path, epoch: float):
    r = list(csv.DictReader(open(path)))
    f = lambda k: np.array([float(x[k]) if x[k] else np.nan for x in r])
    ra, de = f("ra"), f("dec")
    pmra, pmde = np.nan_to_num(f("pmra")), np.nan_to_num(f("pmdec"))
    dt = epoch - 2016.0
    return ra + pmra * dt / 3.6e6 / np.cos(np.radians(de)), de + pmde * dt / 3.6e6, f("phot_g_mean_mag"), f("ruwe")


def centroid(im, x0, y0, r):
    from scipy.optimize import least_squares
    xi, yi = int(round(x0)), int(round(y0))
    if xi < r or yi < r or xi >= im.shape[1] - r or yi >= im.shape[0] - r: return None
    p = im[yi - r:yi + r + 1, xi - r:xi + r + 1].astype(float)
    if not np.all(np.isfinite(p)): return None
    pk = p.max() - np.median(p)
    if pk <= 0: return None
    p = (p - np.median(p)) / pk
    yy, xx = np.mgrid[-r:r + 1, -r:r + 1]

    def f(q):
        a, b, cx, cy, s = q
        return (a * np.exp(-((xx - cx) ** 2 + (yy - cy) ** 2) / (2 * s * s)) + b - p).ravel()
    try: s = least_squares(f, [1, 0, 0, 0, 1.5], x_scale=[1, 0.1, 0.3, 0.3, 0.5])
    except Exception: return None
    a, b, cx, cy, sg = s.x
    if not (a > 0.3 and 0.5 < sg < r / 1.5 and abs(cx) < r / 2 and abs(cy) < r / 2): return None
    cov = np.linalg.pinv(s.jac.T @ s.jac) * np.sum(s.fun ** 2) / max(1, len(s.fun) - 5)
    return xi + cx, yi + cy, sg, float(np.sqrt(abs(cov[2, 2]))), float(np.sqrt(abs(cov[3, 3])))


# ---------------------------------------------------------------- Hubble images
def open_hst(path):
    from astropy.io import fits
    h = fits.open(path); k = 1 if len(h) > 1 else 0
    sci = np.nan_to_num(h[k].data.astype(np.float32))
    wht = np.nan_to_num(h[2].data.astype(np.float32)) if len(h) > 2 else (sci != 0).astype(np.float32)
    return h, k, sci, wht


def register_hst(path, gaia_csv, search=4.0):
    from astropy.time import Time
    from astropy.wcs import WCS
    from scipy import ndimage as nd
    from scipy.spatial import cKDTree
    h, k, sci, _ = open_hst(path); hd = h[k].header; h0 = h[0].header
    w = WCS(hd, h)
    ep = Time(0.5 * (h0["EXPSTART"] + h0["EXPEND"]), format="mjd").decimalyear
    scale = abs(hd["CD1_1"]) * 3600
    ra, de, g, ruwe = gaia(gaia_csv, ep)
    px, py = w.all_world2pix(ra, de, 0)
    H, W = sci.shape
    t = cKDTree(np.c_[ra * np.cos(np.radians(22.0)), de] * 3600)
    iso = np.array([len(t.query_ball_point(p, 3.0)) == 1 for p in np.c_[ra * np.cos(np.radians(22.0)), de] * 3600])
    inside = (px > 20) & (px < W - 20) & (py > 20) & (py < H - 20) & (g < 20) & (np.nan_to_num(ruwe, nan=9) < 1.4) & iso
    bg = sci - nd.median_filter(sci, size=25) if sci.size < 5e6 else sci - nd.uniform_filter(sci, 41)
    sm = nd.gaussian_filter(bg, 1.5)
    nz = sm[sm != 0]; mad = 1.4826 * np.median(np.abs(nz - np.median(nz)))
    pk = (sm == nd.maximum_filter(sm, size=7)) & (sm > 8 * mad)
    yy, xx = np.nonzero(pk)
    tp = cKDTree(np.c_[xx, yy]); r = search / scale; dv = []
    for i in np.flatnonzero(inside):
        for j in tp.query_ball_point([px[i], py[i]], r): dv.append((xx[j] - px[i], yy[j] - py[i]))
    dv = np.array(dv); bw = 0.25 / scale
    hist, ex_, ey_ = np.histogram2d(dv[:, 0], dv[:, 1], bins=int(2 * r / bw) + 1, range=[[-r, r], [-r, r]])
    hist = nd.uniform_filter(hist, 3); j = np.unravel_index(np.argmax(hist), hist.shape)
    dx0, dy0 = 0.5 * (ex_[j[0]] + ex_[j[0] + 1]), 0.5 * (ey_[j[1]] + ey_[j[1] + 1])
    near = (np.abs(dv[:, 0] - dx0) < 1.5 * bw) & (np.abs(dv[:, 1] - dy0) < 1.5 * bw)
    if near.sum() >= 3: dx0, dy0 = np.median(dv[near, 0]), np.median(dv[near, 1])
    rc = max(3, int(round(0.35 / scale)))
    rows = []
    for i in np.flatnonzero(inside):
        c = centroid(bg, px[i] + dx0, py[i] + dy0, rc)
        if c is not None: rows.append((i, *c))
    if len(rows) < 3: return None
    R = np.array(rows); idx = R[:, 0].astype(int)
    rc_, dc_ = w.all_pix2world(R[:, 1], R[:, 2], 0)
    a0, d0 = (float(v) for v in w.wcs.crval)
    fx, fy = to_std(rc_, dc_, a0, d0); gx, gy = to_std(ra[idx], de[idx], a0, d0)
    m = np.ones(len(idx), bool)
    for _ in range(6):
        A = np.zeros((2 * m.sum(), 4)); A[0::2, 0] = fx[m]; A[0::2, 1] = -fy[m]; A[0::2, 2] = 1
        A[1::2, 0] = fy[m]; A[1::2, 1] = fx[m]; A[1::2, 3] = 1
        bb = np.empty(2 * m.sum()); bb[0::2] = gx[m]; bb[1::2] = gy[m]
        q, *_ = np.linalg.lstsq(A, bb, rcond=None)
        ex = (q[0] * fx - q[1] * fy + q[2] - gx) * 3600; ey = (q[1] * fx + q[0] * fy + q[3] - gy) * 3600
        rr = np.hypot(ex, ey); m = rr < max(3 * 1.4826 * np.median(rr[m]), 0.03)
    rad = np.sqrt(np.mean((fx[m] - fx[m].mean()) ** 2 + (fy[m] - fy[m].mean()) ** 2)) * 3600
    sres = float(np.sqrt(np.mean(ex[m] ** 2 + ey[m] ** 2) / 2))
    return dict(file=str(path), name=Path(path).name, epoch=float(ep), a0=a0, d0=d0, q=q.tolist(), n=int(m.sum()),
                rms_arcsec=sres, scale_minus_1=float(np.hypot(q[0], q[1]) - 1),
                scale_err=float(sres / np.sqrt(max(m.sum(), 1)) / max(rad, 1e-9) * np.sqrt(2)),
                rot_arcsec=float(np.degrees(np.arctan2(q[1], q[0])) * 3600), shift_arcsec=[float(q[2] * 3600), float(q[3] * 3600)],
                star_sigma_px=float(np.median(R[m, 3])), pix_arcsec=float(scale))


def hst_on_grid(reg, S: Sitelle):
    sig_s = S.stats["star_sigma_px"] * 0.3167
    """The HST image on the SITELLE grid (smoothed to SITELLE's resolution), through both star solutions."""
    from astropy.wcs import WCS
    from scipy import ndimage as nd
    h, k, sci, wht = open_hst(reg["file"])
    wf = WCS(h[k].header, h)
    sig_h = reg["star_sigma_px"] * reg["pix_arcsec"]
    kk = math.sqrt(max(sig_s ** 2 - sig_h ** 2, 0)) / reg["pix_arcsec"]
    sm = nd.gaussian_filter(sci, kk); cov = nd.gaussian_filter((wht > 0).astype(np.float32), kk)
    yy, xx = np.mgrid[0:NY, 0:NX]
    gx, gy = S.std(xx, yy); ra, de = std_to_radec(gx, gy, S.A0, S.D0)
    q = reg["q"]; sx, sy = to_std(ra, de, reg["a0"], reg["d0"])
    Mi = np.linalg.inv(np.array([[q[0], -q[1]], [q[1], q[0]]]))
    fx = Mi[0, 0] * (sx - q[2]) + Mi[0, 1] * (sy - q[3]); fy = Mi[1, 0] * (sx - q[2]) + Mi[1, 1] * (sy - q[3])
    fra, fde = std_to_radec(fx, fy, reg["a0"], reg["d0"])
    px, py = wf.all_world2pix(fra.ravel(), fde.ravel(), 0)
    Hg = nd.map_coordinates(sm, [py, px], order=1, cval=np.nan).reshape(NY, NX)
    Cg = nd.map_coordinates(cov, [py, px], order=1, cval=0).reshape(NY, NX)
    Hg[Cg < 0.98] = np.nan
    return Hg


def star_mask(S: Sitelle, epoch):
    ra, de, g, _ = gaia(S.gaia_csv, epoch)
    x, y = S.pix(*to_std(ra, de, S.A0, S.D0))
    mask = np.zeros((NY, NX), bool)
    rad = np.clip(3.0 + 1.2 * (19 - np.nan_to_num(g, nan=20)), 3.0, 25.0)
    yy, xx = np.ogrid[0:NY, 0:NX]
    for xi_, yi_, r in zip(x, y, rad):
        if -30 < xi_ < NX + 30 and -30 < yi_ < NY + 30:
            x0, x1 = int(max(0, xi_ - r)), int(min(NX, xi_ + r + 1)); y0, y1 = int(max(0, yi_ - r)), int(min(NY, yi_ + r + 1))
            if x1 > x0 and y1 > y0: mask[y0:y1, x0:x1] |= (xx[:, x0:x1] - xi_) ** 2 + (yy[y0:y1] - yi_) ** 2 < r * r
    return mask


# ---------------------------------------------------------------- the model, imaged
def filt(path):
    from astropy.io.votable import parse
    t = parse(str(path)).get_first_table().to_table()
    return np.array(t["Wavelength"], float), np.array(t["Transmission"], float)


class Model:
    def __init__(self, model_dir: Path, S: Sitelle):
        z = np.load(model_dir / "crab2022_points.npz")
        self.x, self.y = z["cube_x"].astype(float), z["cube_y"].astype(float)
        self.v = z["v_kms"].astype(float)
        self.f = {lam: np.clip(z[k].astype(float), 0, None) for lam, k in LINES.items()}
        self.f[6549.86] = self.f[6585.27] / 3
        gx, gy = S.std(self.x, self.y); self.X = np.c_[gx, gy] * 3600
        self.S = S

    def weights(self, fw, ft):
        return sum(f * np.interp(lam * (1 + self.v / C_KMS), fw, ft, left=0, right=0) for lam, f in self.f.items()) / ft.max()

    def image(self, fw, ft, e=0.0, t=T22, centre=(0.0, 0.0)):
        """The model in this filter at epoch t, filaments moved homologously about `centre` (std arcsec)."""
        wgt = self.weights(fw, ft)
        if e == 0.0 or t == T22:
            return np.bincount(self.y.astype(int) * NX + self.x.astype(int), wgt, minlength=NY * NX).reshape(NY, NX)
        c = np.asarray(centre); s = 1 + (t - T22) * e
        Xs = c + s * (self.X - c)
        px, py = self.S.pix(Xs[:, 0] / 3600, Xs[:, 1] / 3600)
        x0, y0 = np.floor(px).astype(int), np.floor(py).astype(int); fx, fy = px - x0, py - y0
        img = np.zeros(NY * NX)
        for dx_, dy_, ww in ((0, 0, (1 - fx) * (1 - fy)), (1, 0, fx * (1 - fy)), (0, 1, (1 - fx) * fy), (1, 1, fx * fy)):
            xx, yy = x0 + dx_, y0 + dy_; ok = (xx >= 0) & (xx < NX) & (yy >= 0) & (yy < NY)
            img += np.bincount(yy[ok] * NX + xx[ok], wgt[ok] * ww[ok], minlength=NY * NX)
        return img.reshape(NY, NX)


# ---------------------------------------------------------------- displacements
def hpass(a, v):
    from scipy import ndimage as nd
    a0 = np.where(v, np.nan_to_num(a), 0.0)
    return np.where(v, a0 - nd.gaussian_filter(a0, HPS) / np.maximum(nd.gaussian_filter(v.astype(float), HPS), 1e-6), 0.0)


def ncc_int(Hp, Mp, vH):
    best = (-2.0, 0, 0); n = Hp.shape[0]
    h = Hp[SR:n - SR, SR:n - SR]; v = vH[SR:n - SR, SR:n - SR]
    if v.sum() < 0.5 * v.size: return best
    b = h[v] - h[v].mean()
    for dy in range(-SR, SR + 1):
        for dx in range(-SR, SR + 1):
            m = np.roll(np.roll(Mp, dy, 0), dx, 1)[SR:n - SR, SR:n - SR]
            a = m[v] - m[v].mean()
            c = (a @ b) / np.sqrt((a @ a) * (b @ b) + 1e-300)
            if c > best[0]: best = (c, dx, dy)
    return best


def refine(Hp, Mp, vH, d0):
    from scipy import ndimage as nd
    from scipy.optimize import least_squares
    n = Hp.shape[0]; sl = (slice(SR, n - SR), slice(SR, n - SR)); v = vH[sl]

    def res(p):
        return (v * (Hp[sl] - p[2] * nd.shift(Mp, (p[1], p[0]), order=3, mode="constant")[sl] - p[3])).ravel()
    m0 = np.roll(np.roll(Mp, d0[1], 0), d0[0], 1)[sl]; a0 = (m0[v] @ Hp[sl][v]) / max(m0[v] @ m0[v], 1e-300)
    s = least_squares(res, [d0[0], d0[1], a0, 0.0], x_scale=[0.3, 0.3, abs(a0) + 1e-30, abs(Hp[sl]).std() + 1e-30])
    cov = np.linalg.pinv(s.jac.T @ s.jac) * (np.sum(s.fun ** 2) / max(1, v.sum() - 4))
    return s.x, np.sqrt(np.diag(cov)[:2])


def measure(reg, M, stars, S: Sitelle, PS):
    from scipy import ndimage as nd
    H = hst_on_grid(reg, S)
    v = nd.binary_erosion(np.isfinite(H), iterations=12) & ~stars
    Hp = hpass(H, v); Mp = hpass(M, ~stars)
    rows = []; half = PS // 2 + SR
    oy, ox = np.mgrid[-(PS // 2):PS // 2, -(PS // 2):PS // 2]
    for yc in range(half, NY - half, PS):
        for xc in range(half, NX - half, PS):
            sy, sx = slice(yc - half, yc + half), slice(xc - half, xc + half)
            vH = v[sy, sx]
            if vH[SR:-SR, SR:-SR].mean() < 0.7: continue
            mp, hp = Mp[sy, sx], Hp[sy, sx]
            if np.abs(mp[SR:-SR, SR:-SR]).std() <= 0: continue
            c, dx, dy = ncc_int(hp, mp, vH)
            if c < 0.3 or abs(dx) >= SR or abs(dy) >= SR: continue
            p, e = refine(hp, mp, vH, (dx, dy))
            gy_, gx_ = np.gradient(mp); g = (gx_ ** 2 + gy_ ** 2)[SR:-SR, SR:-SR] * vH[SR:-SR, SR:-SR]
            xw, yw = xc + (g * ox).sum() / g.sum(), yc + (g * oy).sum() / g.sum()
            rows.append((reg["epoch"], xw, yw, p[0], p[1], e[0], e[1], c, float((mp[SR:-SR, SR:-SR] ** 2).sum()), xc, yc))
    return rows


def to_sky(rows, S: Sitelle, frame_ids):
    R = np.array(rows); t, xw, yw, dx, dy, ex, ey, c, pw = R[:, :9].T
    gx, gy = S.std(xw, yw); h = 0.5
    jx = (np.array(S.std(xw + h, yw)) - np.array(S.std(xw - h, yw))) / (2 * h) * 3600
    jy = (np.array(S.std(xw, yw + h)) - np.array(S.std(xw, yw - h))) / (2 * h) * 3600
    return dict(t=t - T22, X=np.c_[gx, gy] * 3600, D=np.c_[jx[0] * dx + jy[0] * dy, jx[1] * dx + jy[1] * dy],
                E=np.c_[np.hypot(jx[0] * ex, jy[0] * ey), np.hypot(jx[1] * ex, jy[1] * ey)], c=c, pw=pw, frame=np.asarray(frame_ids))


# ---------------------------------------------------------------- fits
def solve(S, w_extra):
    dt = S["t"]; X = S["X"]; n = len(dt); rows, rhs, wts = [], [], []
    for k in (0, 1):
        A = np.zeros((n, 4)); A[:, 0] = dt * X[:, k]; A[:, 1 + k] = -dt
        A[:, 3] = dt * (-X[:, 1] if k == 0 else X[:, 0])
        rows.append(A); rhs.append(S["D"][:, k]); wts.append(1 / (S["E"][:, k] ** 2 + w_extra ** 2))
    A = np.vstack(rows); b = np.concatenate(rhs); W = np.concatenate(wts)
    Aw = A * np.sqrt(W)[:, None]; bw = b * np.sqrt(W)
    p, *_ = np.linalg.lstsq(Aw, bw, rcond=None)
    return p, np.linalg.pinv(Aw.T @ Aw), float(np.sum((Aw @ p - bw) ** 2))


def sub(S, m): return {k: v[m] for k, v in S.items()}


def robust_fit(S, clip=4.0):
    keep = np.ones(len(S["t"]), bool)
    for _ in range(10):
        Sk = sub(S, keep); lo, hi = 0.0, 2.0
        for _ in range(40):
            mid = 0.5 * (lo + hi); p, cov, chi2 = solve(Sk, mid)
            if chi2 / (2 * keep.sum() - 4) > 1: lo = mid
            else: hi = mid
        dt = S["t"]; X = S["X"]
        pred = np.c_[dt * (p[0] * X[:, 0] - p[1] - p[3] * X[:, 1]), dt * (p[0] * X[:, 1] - p[2] + p[3] * X[:, 0])]
        res = S["D"] - pred; sig = 1.4826 * np.median(np.abs(res[keep]))
        new = np.hypot(*res.T) < clip * sig * 1.2
        if (new == keep).all(): break
        keep = new
    return p, mid, keep, res


def boot(S, wx, n=600, seed=1):
    rng = np.random.default_rng(seed)
    return np.array([solve(sub(S, rng.integers(0, len(S["t"]), len(S["t"]))), wx)[0] for _ in range(n)])


def summarise(S):
    p, wx, keep, res = robust_fit(S); Sk = sub(S, keep); B = boot(Sk, wx)
    e = float(p[0]); se = float(B[:, 0].std()); c = p[1:3] / e
    out = dict(n=int(keep.sum()), n_all=int(len(keep)), e=e, e_sd=se, t_conv=T22 - 1 / e, t_conv_sd=se / e ** 2,
               extra_scatter_axis_arcsec=float(wx), median_resid_arcsec=float(np.median(np.hypot(*res[keep].T))),
               centre_std_arcsec=c.tolist(), centre_sd_arcsec=(B[:, 1:3] / B[:, :1]).std(0).tolist(),
               rotation_over_e=float(p[3] / e), mean_dt_yr=float(np.mean(Sk["t"])),
               scale_at_mean_epoch=float(1 + np.mean(Sk["t"]) * e), scale_sd=float(abs(np.mean(Sk["t"])) * se))
    return out, p, wx, keep, res, Sk


def ml_fh(delta, sig_frac):
    from scipy.optimize import minimize_scalar

    def nll(f):
        v = f * f + sig_frac ** 2; mu = np.sum(delta / v) / np.sum(1 / v)
        return 0.5 * np.sum((delta - mu) ** 2 / v + np.log(v))
    f = minimize_scalar(nll, bounds=(1e-4, 0.5), method="bounded").x
    grid = np.linspace(1e-4, 0.3, 3000); L = np.array([nll(g) for g in grid]); ok = grid[L <= L.min() + 0.5]
    return float(f), float(ok.min()), float(ok.max())


def radial_parts(p, Sk):
    e = p[0]; c = p[1:3] / e
    r = Sk["X"] - c; R = np.hypot(*r.T); rh = r / R[:, None]
    Dr = (Sk["D"] * rh).sum(1); Dt = Sk["D"][:, 0] * -rh[:, 1] + Sk["D"][:, 1] * rh[:, 0]
    return R, Dr, Dt, Sk["t"] * e * R, np.degrees(np.arctan2(rh[:, 0], rh[:, 1])) % 360


rob = lambda a: float(1.4826 * np.median(np.abs(a - np.median(a))))


# ---------------------------------------------------------------- run
def run(a):
    work = Path(a.work); work.mkdir(parents=True, exist_ok=True)
    S = Sitelle(Path(a.model), Path(a.gaia), work)
    print("SITELLE vs Gaia:", S.stats, flush=True)
    model = Model(Path(a.model), S)
    fw0, ft0 = filt(Path(a.svo) / "HST_WFPC2-WF.F673N.xml"); fw4, ft4 = filt(Path(a.svo) / "HST_WFC3_UVIS1.F673N.xml")
    M0, M4 = model.image(fw0, ft0), model.image(fw4, ft4)
    sets = {"2000": (sorted(glob.glob(str(Path(a.hst2000) / "hst_08222_0*_wfpc2_f673n_wf_drz.fits"))), M0),
            "2024": (sorted(glob.glob(str(Path(a.hst2024) / "if850*040_drc.fits"))), M4),
            "exp": (sorted(glob.glob(str(Path(a.hst2000exp) / "hst_08222_0*_wfpc2_f673n_wf_0[12]_drz.fits"))), M0)}
    regs, meas = {}, {}
    for key, (files, M) in sets.items():
        regs[key] = [r for r in (register_hst(f, Path(a.gaia)) for f in files) if r is not None]
        for r in regs[key]:
            print(f"  {r['name']}: epoch {r['epoch']:.3f}, {r['n']} stars, rms {r['rms_arcsec']:.3f}\", scale {r['scale_minus_1']:+.2e} "
                  f"+- {r['scale_err']:.1e}", flush=True)
        for PS in ((72, 40) if key != "exp" else (72,)):
            rows, ids = [], []
            for i, r in enumerate(regs[key]):
                rr = measure(r, M, star_mask(S, r["epoch"]), S, PS); rows += rr; ids += [i] * len(rr)
            meas[f"{key}_ps{PS}"] = dict(rows=rows, ids=ids)
            print(f"  {key} {PS}px: {len(rows)} patches", flush=True)
    json.dump(dict(regs=regs, meas=meas, sitelle=S.stats), open(work / "measurements.json", "w"))
    # whole-image check: the 2000 mosaic and the model re-imaged at its mean epoch
    from scipy import ndimage as nd
    acc = np.zeros((NY, NX)); nn = np.zeros((NY, NX))
    for r in regs["2000"]:
        H = hst_on_grid(r, S); ok = np.isfinite(H); acc[ok] += H[ok]; nn[ok] += 1
    mos = np.where(nn > 0, acc / np.maximum(nn, 1), np.nan)
    tm = float(np.mean([r["epoch"] for r in regs["2000"]]))
    psr = pulsar(Path(a.gaia)); birth = psr["birth_std_arcsec"]
    stars = star_mask(S, tm); v = nd.binary_erosion(np.isfinite(mos), iterations=12) & ~stars; Hp = hpass(mos, v)

    def score(e):
        Mp = hpass(model.image(fw0, ft0, e, tm, birth), ~stars); x_, y_ = Mp[v], Hp[v]; x_ = x_ - x_.mean(); y_ = y_ - y_.mean()
        return float(x_ @ y_ / np.sqrt((x_ @ x_) * (y_ @ y_)))
    preds = {"a": 1 / (T22 - T_MARTIN), "b": 0.0, "c": E_APP_OLD, "c'": 1 / (T22 - T_NUGENT)}
    whole = {k: score(e) for k, e in preds.items()}
    grid = np.linspace(1.05e-3, 1.14e-3, 19); sc = [score(e) for e in grid]
    k = int(np.argmax(sc)); pf = np.polyfit(grid[max(0, k - 3):k + 4], sc[max(0, k - 3):k + 4], 2)
    np.savez_compressed(work / "images.npz", mos=mos.astype(np.float32), Ma=model.image(fw0, ft0, preds["a"], tm, birth).astype(np.float32),
                        Mb=M0.astype(np.float32), stars=stars, tm=tm)
    json.dump(dict(whole=whole, grid=grid.tolist(), score=sc, e_peak=float(-pf[1] / (2 * pf[0])), tm=tm, pulsar=psr),
              open(work / "whole.json", "w"), indent=1)
    analyse(work, S)


def pulsar(gaia_csv):
    """The Crab pulsar (Gaia DR3 3403818172572314624) and its birthplace in 1054, back along its proper motion."""
    r = [x for x in csv.DictReader(open(gaia_csv)) if x["source_id"] == "3403818172572314624"][0]
    ra, de, pmra, pmde = (float(r[k]) for k in ("ra", "dec", "pmra", "pmdec"))
    bra = ra - pmra * (2016.0 - 1054.0) / 3.6e6 / math.cos(math.radians(de)); bde = de - pmde * (2016.0 - 1054.0) / 3.6e6
    return dict(source_id=r["source_id"], ra_2016=ra, dec_2016=de, pmra=pmra, pmdec=pmde, birth_ra=bra, birth_dec=bde,
                birth_std_arcsec=[float(v) * 3600 for v in to_std(bra, bde, 83.63303351, 22.01164956)])


def analyse(work: Path, S: Sitelle):
    m = json.load(open(work / "measurements.json")); out = dict(sitelle=m["sitelle"], registration={})
    for key, regs in m["regs"].items():
        out["registration"][key] = [{k: r[k] for k in ("name", "epoch", "n", "rms_arcsec", "scale_minus_1", "scale_err", "rot_arcsec")} for r in regs]
    fits_ = {}
    for key in ("2000_ps72", "2000_ps40", "2024_ps72", "2024_ps40"):
        d = m["meas"][key]; Sx = to_sky(d["rows"], S, d["ids"])
        o, p, wx, keep, res, Sk = summarise(Sx); fits_[key] = (o, p, wx, Sk)
        if key.startswith("2000"):
            c = p[1:3] / p[0]; R = np.hypot(*(Sk["X"] - c).T)
            for lo, hi, nm in ((0, 90, "inner_R_lt_90"), (90, 400, "outer_R_ge_90")):
                mm = (R >= lo) & (R < hi); Sm = sub(Sk, mm); Sm["X"] = Sm["X"] - c
                pm = solve(Sm, wx)[0]; Bm = boot(Sm, wx)
                o[nm] = dict(n=int(mm.sum()), e=float(pm[0]), e_sd=float(Bm[:, 0].std()), t_conv=T22 - 1 / pm[0], t_conv_sd=float(Bm[:, 0].std() / pm[0] ** 2))
            for expo, nm in ((0.5, "light_weighted_sqrt"), (1.0, "light_weighted")):
                S2 = dict(Sk); f = (Sk["pw"] / np.median(Sk["pw"])) ** expo
                S2["E"] = np.sqrt(Sk["E"] ** 2 + wx ** 2) / np.sqrt(f)[:, None]
                pl = solve(S2, 0.0)[0]; o[nm] = dict(e=float(pl[0]), t_conv=T22 - 1 / pl[0])
            Rr, Dr, Dt, ex, pa = radial_parts(p, Sk); oo = Rr >= 90
            o["outer_radial_resid_arcsec"] = rob(Dr[oo] - ex[oo]); o["outer_tangential_arcsec"] = rob(Dt[oo])
            o["outer_delta_robust_sd"] = rob(Dr[oo] / ex[oo] - 1); o["outer_median_shift_arcsec"] = float(np.median(np.abs(ex[oo])))
            o["resid_by_R"] = [dict(R=[lo, hi], n=int(((Rr >= lo) & (Rr < hi)).sum()), radial=rob((Dr - ex)[(Rr >= lo) & (Rr < hi)]),
                                    tangential=rob(Dt[(Rr >= lo) & (Rr < hi)])) for lo, hi in ((0, 60), (60, 100), (100, 140), (140, 300))]
            o["delta_by_PA"] = []
            for a_ in range(0, 360, 45):
                mm = ((pa - a_) % 360 < 45) & (Rr >= 40); dd = (Dr / ex - 1)[mm]
                o["delta_by_PA"].append(dict(pa=[a_, a_ + 45], n=int(mm.sum()), mean=float(dd.mean()), err=float(dd.std() / math.sqrt(max(1, mm.sum())))))
        out[key] = o
        print(key, {k: v for k, v in o.items() if not isinstance(v, (list, dict))}, flush=True)
    # non-homology at patch scale (outer patches): noise floors from the 2024 fit and the 2000 tangential scatter
    for ps in ("72", "40"):
        o, p, wx, Sk = fits_[f"2000_ps{ps}"]; Rr, Dr, Dt, ex, pa = radial_parts(p, Sk); oo = Rr >= 90
        fl = fits_[f"2024_ps{ps}"][0]["extra_scatter_axis_arcsec"]; tg = rob(Dt[oo])
        out[f"2000_ps{ps}"]["f_h"] = {"noise_2024_floor": [fl, *ml_fh(Dr[oo] / ex[oo] - 1, fl / np.abs(ex[oo]))],
                                     "noise_2000_tangential": [tg, *ml_fh(Dr[oo] / ex[oo] - 1, tg / np.abs(ex[oo]))]}
        print(f"f_h {ps}px:", out[f"2000_ps{ps}"]["f_h"], flush=True)
    # photon noise: exposure 1 vs 2 of each 2000 visit, same patches
    d = m["meas"]["exp_ps72"]; regs = m["regs"]["exp"]; by = {}
    for row, i in zip(d["rows"], d["ids"]):
        nm = regs[i]["name"]; key = (nm.replace("_01_drz", "").replace("_02_drz", ""), int(row[9]), int(row[10]))
        by.setdefault(key, {})["1" if "_01_drz" in nm else "2"] = row
    pairs = np.array([(v["1"][3] - v["2"][3], v["1"][4] - v["2"][4]) for v in by.values() if len(v) == 2]) * 0.3167
    out["exposure_split"] = dict(pairs=int(len(pairs)), single_exposure_noise_axis_arcsec=rob(pairs.ravel()) / math.sqrt(2),
                                 combined_noise_axis_arcsec=rob(pairs.ravel()) / 2)
    print("exposure split:", out["exposure_split"], flush=True)
    w = json.load(open(work / "whole.json")); out["whole_image"] = w
    o = out["2000_ps72"]
    cra, cde = std_to_radec(o["centre_std_arcsec"][0] / 3600, o["centre_std_arcsec"][1] / 3600, S.A0, S.D0)
    b = w["pulsar"]["birth_std_arcsec"]
    out["centre_vs_pulsar_birthplace"] = dict(centre_ra=float(cra), centre_dec=float(cde), birth_ra=w["pulsar"]["birth_ra"], birth_dec=w["pulsar"]["birth_dec"],
                                             offset_arcsec=[o["centre_std_arcsec"][0] - b[0], o["centre_std_arcsec"][1] - b[1]], centre_sd_arcsec=o["centre_sd_arcsec"])
    preds = {"a": 1 / (T22 - T_MARTIN), "b": 0.0, "c": E_APP_OLD, "c'": 1 / (T22 - T_NUGENT)}
    out["prediction_labels"] = {"a": "Martin et al. 2025, t_conv 1105.5 (the app's e since 16b6a51)", "b": "no motion (the 2022 model as it is)",
                                "c": "the app's previous e = 1.160e-3 (t_conv 1160.9 seen from 2022.98)", "c'": "Nugent 1998, t_conv 1130"}
    out["predictions"] = {k: dict(e=e, t_conv=(T22 - 1 / e) if e else None, sigma_from_2000_ps72=(o["e"] - e) / o["e_sd"], sigma_from_2000_outer=(o["outer_R_ge_90"]["e"] - e) / o["outer_R_ge_90"]["e_sd"],
                                  sigma_from_2024=(out["2024_ps72"]["e"] - e) / out["2024_ps72"]["e_sd"]) for k, e in preds.items()}
    json.dump(out, open(work / "results.json", "w"), indent=1)


# ---------------------------------------------------------------- figure
def figure(a):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from scipy import ndimage as nd
    work = Path(a.work); R = json.load(open(work / "results.json")); I = np.load(work / "images.npz")
    mos, Ma, Mb, stars = I["mos"], I["Ma"], I["Mb"], I["stars"]
    bg, ink, dim = "#05070d", "#e9e4d8", "#8a8f9c"
    hub, ours = np.array([1.0, 0.35, 0.85]), np.array([0.35, 1.0, 0.55])
    plt.rcParams.update({"font.family": "DejaVu Sans", "text.color": ink, "axes.labelcolor": ink, "xtick.color": dim,
                         "ytick.color": dim, "axes.edgecolor": "#2a2f3a"})
    fig = plt.figure(figsize=(16, 10.4), dpi=170, facecolor=bg)
    ok = np.isfinite(mos); ys, xs = np.nonzero(ok)
    y0, y1, x0, x1 = ys.min(), ys.max(), xs.min(), xs.max()
    v = nd.binary_erosion(ok, iterations=6)

    def stretch(img, masked=True, q=99.7):
        im = (np.where(v, np.nan_to_num(img), 0) if masked else np.nan_to_num(img))[y0:y1, x0:x1]
        lo = np.percentile(im[v[y0:y1, x0:x1]], 20); hi = np.percentile(im[v[y0:y1, x0:x1]], q)
        return np.clip(np.arcsinh(np.clip(im - lo, 0, None) / (0.08 * (hi - lo))) / np.arcsinh(1 / 0.08), 0, 1)

    def hp_n(img):
        h = hpass(img, v & ~stars)[y0:y1, x0:x1]; s = np.percentile(np.abs(h[h != 0]), 99)
        return np.clip(h / s, 0, 1)
    ext = (0, (x1 - x0) * 0.3167, 0, (y1 - y0) * 0.3167)
    tm = float(I["tm"]); o = R["2000_ps72"]
    # row 1: the archive, our re-imaging, the blink
    panels = [(stretch(mos), "Hubble, 1999.8–2002.0 (WFPC2, [S II] F673N)", f"8 pointings, mean epoch {tm:.2f}; smoothed to SITELLE's 0.94\""),
              (stretch(Ma, masked=False), f"Our 2022 model, re-imaged for {tm:.2f}", "moved back 22.6 yr: t_conv 1105.5 (Martin+25), centre = pulsar's 1054 birthplace")]
    for i, (img, t1, t2) in enumerate(panels):
        ax = fig.add_axes([0.02 + i * 0.325, 0.43, 0.31, 0.49]); ax.imshow(img, origin="lower", cmap="magma", extent=ext, interpolation="lanczos")
        ax.set_axis_off()
        ax.text(0.02, 0.98, t1, transform=ax.transAxes, va="top", fontsize=11.5, color=ink, fontweight="bold")
        ax.text(0.02, 0.925, t2, transform=ax.transAxes, va="top", fontsize=8.5, color=dim)
    ax = fig.add_axes([0.67, 0.43, 0.31, 0.49])
    hb, ma = hp_n(mos), hp_n(Ma)
    rgb = np.clip(hb[..., None] * hub + ma[..., None] * ours, 0, 1) ** 0.8
    ax.imshow(rgb, origin="lower", extent=ext, interpolation="lanczos"); ax.set_axis_off()
    w = R["whole_image"]["whole"]
    ax.text(0.02, 0.98, "Blink: Hubble (magenta) + re-imaged model (green)", transform=ax.transAxes, va="top", fontsize=11.5, color=ink, fontweight="bold")
    ax.text(0.02, 0.925, f"fine-structure correlation {w['a']:.3f}; the same model left at its 2022 positions: {w['b']:.3f}",
            transform=ax.transAxes, va="top", fontsize=8.5, color=dim)
    ax.plot([ext[1] * 0.06, ext[1] * 0.06 + 60], [ext[3] * 0.04] * 2, color=ink, lw=1.5); ax.text(ext[1] * 0.06 + 30, ext[3] * 0.06, "60\"", ha="center", color=ink, fontsize=8)
    # row 2 left: a zoom, unmoved vs moved
    zs = 260                                     # the 82" window with the most filament structure in Hubble's image, inside its coverage
    pw_ = nd.uniform_filter(hp_n(mos) ** 2, zs); cov_ = nd.minimum_filter(v[y0:y1, x0:x1].astype(float), zs); pw_[cov_ < 1] = 0
    cy_, cx_ = np.unravel_index(np.argmax(pw_), pw_.shape)
    for i, (img, t1) in enumerate(((Mb, "2022 positions (no motion)"), (Ma, "moved back to 2000"))):
        ax = fig.add_axes([0.02 + i * 0.145, 0.06, 0.135, 0.3])
        z = np.clip(hp_n(mos)[..., None] * hub + hp_n(img)[..., None] * ours, 0, 1) ** 0.8
        ax.imshow(z[cy_ - zs // 2:cy_ + zs // 2, cx_ - zs // 2:cx_ + zs // 2], origin="lower", interpolation="lanczos")
        ax.set_axis_off()
        ax.text(0.03, 0.97, t1, transform=ax.transAxes, va="top", fontsize=9.5, color=ink, fontweight="bold")
        if i == 0: ax.text(0.0, -0.06, "82\" across: Hubble magenta, model green, white where they agree", transform=ax.transAxes, va="top", fontsize=8, color=dim)
    # row 2 middle: convergence date
    ax = fig.add_axes([0.47, 0.08, 0.21, 0.27], facecolor=(0, 0, 0, 0))
    o4 = R["2024_ps72"]; o40 = R["2000_ps40"]
    items = [("this work, 2000 vs model: patches (23\")", o["t_conv"], o["t_conv_sd"], ours),
             ("  outer (R ≥ 90\")", o["outer_R_ge_90"]["t_conv"], o["outer_R_ge_90"]["t_conv_sd"], ours),
             ("  inner (R < 90\")", o["inner_R_lt_90"]["t_conv"], o["inner_R_lt_90"]["t_conv_sd"], ours * 0.7),
             ("  patches (13\")", o40["t_conv"], o40["t_conv_sd"], ours * 0.85),
             ("  whole image, light-weighted", 2022.9847 - 1 / R["whole_image"]["e_peak"], 0.0, ours * 0.85),
             ("this work, 2024 vs model (1.2 yr)", o4["t_conv"], o4["t_conv_sd"], ours * 0.85),
             ("Martin et al. 2025 (CFHT 2007–19)", 1105.5, 0.5, np.array([0.5, 0.8, 1.0])),
             ("Nugent 1998", 1130.0, 16.0, np.array([1.0, 0.6, 0.3]))]
    for j, (lab, t, s, col) in enumerate(items):
        ax.errorbar(t, len(items) - j, xerr=s, fmt="o", color=col, ms=5, capsize=3, lw=1.5)
    ax.set_yticks(range(len(items), 0, -1)); ax.set_yticklabels([it[0] for it in items], fontsize=8, color=ink)
    red = np.array([1.0, 0.45, 0.35])
    ax.axvline(1160.9, color=red, lw=1, ls="--"); ax.text(1158, len(items) + 0.5, "app's previous\nrate 1.160e-3", ha="right", va="center", fontsize=7, color=red)
    ax.axvline(1054, color=dim, lw=0.8, ls=":"); ax.text(1056, len(items) + 0.5, "SN 1054", va="center", fontsize=7.5, color=dim)
    ax.set_xlim(1050, 1170); ax.set_ylim(0.4, len(items) + 1)
    ax.set_xlabel("convergence date t_conv (CE): e = 1 / (2022.98 − t_conv)", fontsize=9, color=dim)
    ax.set_title("When did the filaments start from one point?", fontsize=11, color=ink, loc="left")
    # row 2 right: residuals vs radius
    ax = fig.add_axes([0.745, 0.08, 0.235, 0.27], facecolor=(0, 0, 0, 0))
    rb = o["resid_by_R"]; xr = [0.5 * (b["R"][0] + min(b["R"][1], 220)) for b in rb]
    ax.plot(xr, [b["radial"] for b in rb], "o-", color=ours, label="radial (after one homologous flow)")
    ax.plot(xr, [b["tangential"] for b in rb], "s-", color=hub, label="tangential (homology predicts 0)")
    for yv_, lab_, ls_ in ((R["2024_ps72"]["extra_scatter_axis_arcsec"], "2024 floor (model-side systematics)", "--"),
                           (R["exposure_split"]["combined_noise_axis_arcsec"], "WFPC2 photon noise (exposure split)", ":")):
        ax.axhline(yv_, color=dim, ls=ls_, lw=1); ax.text(226, yv_ - 0.004, lab_, ha="right", va="top", fontsize=7.5, color=dim)
    ax.set_xlim(0, 230); ax.set_ylim(0, 0.2); ax.set_xlabel("distance from the expansion centre (arcsec)", fontsize=9, color=dim)
    ax.set_ylabel("per-patch scatter (arcsec, per axis)", fontsize=9, color=dim); ax.legend(fontsize=7.5, frameon=False, loc="upper right")
    ax.set_title("What one homologous flow leaves over 22.7 yr", fontsize=11, color=ink, loc="left")
    fig.text(0.02, 0.965, "The Crab re-imaged in 2000 from our 2022 model, against Hubble's own picture", fontsize=17, color=ink, fontweight="bold")
    p = R["predictions"]
    fig.text(0.02, 0.938, f"Registered on stars only (Gaia DR3). Measured e = {o['e'] * 1e3:.4f}e-3 /yr (t_conv {o['t_conv']:.0f} ± {o['t_conv_sd']:.0f} stat). "
             f"Measured minus predicted: t_conv 1105.5 {p['a']['sigma_from_2000_ps72']:+.0f}σ, 1130 {p[chr(39).join(['c', ''])]['sigma_from_2000_ps72']:+.1f}σ, "
             f"app's previous rate {p['c']['sigma_from_2000_ps72']:+.0f}σ, no motion {p['b']['sigma_from_2000_ps72']:+.0f}σ (statistical only; see the JSON for systematics)",
             fontsize=9, color=dim)
    fig.savefig(OUT_PNG, facecolor=bg); print("wrote", OUT_PNG)
    json.dump({k: v for k, v in R.items()}, open(OUT_JSON, "w"), indent=1); print("wrote", OUT_JSON)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest="cmd", required=True)
    r = sp.add_parser("run")
    for k in ("model", "gaia", "hst2000", "hst2000exp", "hst2024", "svo", "work"): r.add_argument("--" + k, required=True)
    f = sp.add_parser("figure"); f.add_argument("--work", required=True)
    a = ap.parse_args()
    run(a) if a.cmd == "run" else figure(a)
