"""The Crab's ages and distance from our data alone, measured blind (docs/research/2026-12-01-crab-blind-age-protocol.md).

Every choice here is the protocol's (committed first, dbf90ce); read it before this code. In short:
  (1) the expansion convergence date t_conv from Hubble [S II] F673N image to image (WFPC2 2000 against WFC3 2024),
      registered on Gaia field stars only, no model of ours in the chain;
  (2) the pulsar trace-back age t_birth: the pulsar's proper motion measured here from the same two epochs, traced
      back to its closest approach to the expansion centre from (1);
  (3) the acceleration implied by (1) against (2);
  (4) the expansion-parallax distance: our SITELLE 2022 line-of-sight velocities against the angular rate from (1).
BLINDING: a sealed file (crab_blind_age_seal.py) holds f1, f2, f3 and o2. Filament displacements are multiplied by f1
as they are measured, the pulsar's displacement by f2, the distance by f3, and o2 is added to the trace-back date.
CRAB_UNBLIND=1 sets f = 1, o2 = 0 (step D of the protocol, run once on the frozen code).

Usage (python -I; numpy, scipy, astropy):
    python -I tools/paper/crab_blind_age.py run --hst2000 DIR --hst2000exp DIR --hst2024 DIR --gaia CSV
        --sitelle NPZ --svo DIR --sealed JSON --work DIR
Writes <work>/results_blinded.json (or results_unblinded.json with CRAB_UNBLIND=1).
"""
from __future__ import annotations

import argparse
import glob
import json
import math
import os
import sys
import warnings
from pathlib import Path

import numpy as np

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from crab_epoch_reimaging import centroid, filt, gaia, open_hst, std_to_radec, to_std  # noqa: E402

A0, D0 = 83.6331, 22.0145               # the common tangent point (deg)
PIX, NG = 0.1, 5000                     # frame pixel (arcsec) and size: +-250"
PSR = (83.633083, 22.014500)            # the pulsar's nominal position (J2000): exclusions and the search start
T22 = 2022.9847                         # the SITELLE cube's epoch
HP_SIG = 2.0                            # high-pass sigma (arcsec)
SEARCH = 9.0                            # displacement search (arcsec)
C_KMS = 299_792.458
YR_S, PC_KM = 3.15576e7, 3.0857e13


# ---------------------------------------------------------------- blinding
def sealed(path):
    if os.environ.get("CRAB_UNBLIND") == "1":
        return {"f1": 1.0, "f2": 1.0, "f3": 1.0, "o2": 0.0}, False
    return json.loads(Path(path).read_text()), True


# ---------------------------------------------------------------- frame
def frame_std(ra, de):
    xi, eta = to_std(ra, de, A0, D0)
    return np.asarray(xi) * 3600, np.asarray(eta) * 3600


def frame_radec(x, y):
    return std_to_radec(np.asarray(x) / 3600, np.asarray(y) / 3600, A0, D0)


def frame_xy(i, j):                      # frame pixel index -> arcsec
    return (np.asarray(i) - NG / 2) * PIX, (np.asarray(j) - NG / 2) * PIX


def frame_ij(x, y):
    return np.asarray(x) / PIX + NG / 2, np.asarray(y) / PIX + NG / 2


# ---------------------------------------------------------------- registration (stars only, the pulsar excluded)
# The frozen run (db8094a) took the pixel scale as |CD1_1|, right only for an image with north up; for a rotated image
# (WFC3 at ~48 deg: 0.0265" for 0.040") it shrinks it. Found after the unblinding, in Follow-up A, where most ACS images
# are rotated. SCALE_FROM_DET = False keeps the frozen behaviour (so the recorded results reproduce); Follow-up A sets it
# True: the scale is sqrt(|det CD|).
SCALE_FROM_DET = False


def pixel_scale(hd):
    if SCALE_FROM_DET and "CD1_2" in hd:
        return math.sqrt(abs(hd["CD1_1"] * hd["CD2_2"] - hd["CD1_2"] * hd["CD2_1"])) * 3600
    return abs(hd["CD1_1"]) * 3600
def register(path, gaia_csv, search=4.0):
    from astropy.time import Time
    from astropy.wcs import WCS
    from scipy import ndimage as nd
    from scipy.spatial import cKDTree
    h, k, sci, wht = open_hst(path); hd = h[k].header; h0 = h[0].header
    w = WCS(hd, h)
    ep = Time(0.5 * (h0["EXPSTART"] + h0["EXPEND"]), format="mjd").decimalyear
    scale = pixel_scale(hd)
    ra, de, g, ruwe = gaia(gaia_csv, ep)
    px, py = w.all_world2pix(ra, de, 0)
    H, W = sci.shape
    cosd = math.cos(math.radians(22.0))
    t = cKDTree(np.c_[ra * cosd, de] * 3600)
    iso = np.array([len(t.query_ball_point(p, 3.0)) == 1 for p in np.c_[ra * cosd, de] * 3600])
    far_psr = np.hypot((ra - PSR[0]) * cosd, de - PSR[1]) * 3600 > 3.0
    inside = (px > 20) & (px < W - 20) & (py > 20) & (py < H - 20) & (g < 20) & (np.nan_to_num(ruwe, nan=9) < 1.4) & iso & far_psr
    bg = sci - nd.median_filter(sci, size=25) if sci.size < 5e6 else sci - nd.uniform_filter(sci, 41)
    sm = nd.gaussian_filter(bg, 1.5)
    nz = sm[sm != 0]; mad = 1.4826 * np.median(np.abs(nz - np.median(nz)))
    pk = (sm == nd.maximum_filter(sm, size=7)) & (sm > 8 * mad)
    yy, xx = np.nonzero(pk)
    tp = cKDTree(np.c_[xx, yy]); r = search / scale; dv = []
    for i in np.flatnonzero(inside):
        for j in tp.query_ball_point([px[i], py[i]], r): dv.append((xx[j] - px[i], yy[j] - py[i]))
    if not dv: return None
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
    a0, d0 = (float(v) for v in w.wcs.crval)
    rc_, dc_ = w.all_pix2world(R[:, 1], R[:, 2], 0)
    fx, fy = (np.asarray(v) * 3600 for v in to_std(rc_, dc_, a0, d0))        # image WCS std (arcsec)
    gx, gy = (np.asarray(v) * 3600 for v in to_std(ra[idx], de[idx], a0, d0))  # Gaia at the epoch (arcsec)
    keep = np.ones(len(idx), bool)
    for _ in range(6):
        q = fit_transform("sim", fx[keep], fy[keep], gx[keep], gy[keep])
        ex, ey = apply_transform("sim", q, fx, fy); ex = ex - gx; ey = ey - gy
        rr = np.hypot(ex, ey); keep = rr < max(3 * 1.4826 * np.median(rr[keep]), 0.03)
    rms = float(np.sqrt(np.mean(ex[keep] ** 2 + ey[keep] ** 2) / 2))
    out = dict(file=str(path), name=Path(path).name, epoch=float(ep), a0=a0, d0=d0, pix_arcsec=float(scale), n=int(keep.sum()),
               rms_arcsec=rms, star_sigma_px=float(np.median(R[keep, 3])), fx=fx[keep].tolist(), fy=fy[keep].tolist(),
               gx=gx[keep].tolist(), gy=gy[keep].tolist(), px=R[keep, 1].tolist(), py=R[keep, 2].tolist(), sig=R[keep, 3].tolist())
    for kind in ("sim", "aff", "poly2"):
        if kind == "poly2" and keep.sum() < 25: continue
        out["T_" + kind] = fit_transform(kind, fx[keep], fy[keep], gx[keep], gy[keep]).tolist()
    return out


def _design(kind, x, y):
    x = np.asarray(x, float); y = np.asarray(y, float)
    if kind == "aff": return np.c_[np.ones_like(x), x, y]
    if kind == "poly2": s = 1 / 60.0; return np.c_[np.ones_like(x), x, y, (x * s) ** 2 * 60, (x * s) * (y * s) * 60, (y * s) ** 2 * 60]
    raise ValueError(kind)


def fit_transform(kind, fx, fy, gx, gy):
    """Image WCS std (arcsec) -> true std (arcsec). sim: [a, b, tx, ty] with g = [[a, -b], [b, a]] f + t."""
    if kind == "sim":
        n = len(fx); A = np.zeros((2 * n, 4)); A[0::2, 0] = fx; A[0::2, 1] = -fy; A[0::2, 2] = 1
        A[1::2, 0] = fy; A[1::2, 1] = fx; A[1::2, 3] = 1
        b = np.empty(2 * n); b[0::2] = gx; b[1::2] = gy
        return np.linalg.lstsq(A, b, rcond=None)[0]
    A = _design(kind, fx, fy)
    return np.concatenate([np.linalg.lstsq(A, gx, rcond=None)[0], np.linalg.lstsq(A, gy, rcond=None)[0]])


def apply_transform(kind, q, fx, fy):
    q = np.asarray(q, float); fx = np.asarray(fx, float); fy = np.asarray(fy, float)
    if kind == "sim": return q[0] * fx - q[1] * fy + q[2], q[1] * fx + q[0] * fy + q[3]
    A = _design(kind, fx.ravel(), fy.ravel()); m = A.shape[1]
    return (A @ q[:m]).reshape(fx.shape), (A @ q[m:]).reshape(fx.shape)


def invert_sim(q, gx, gy):
    a, b, tx, ty = q; den = a * a + b * b
    u, v = np.asarray(gx) - tx, np.asarray(gy) - ty
    return (a * u + b * v) / den, (-b * u + a * v) / den


def pix_to_frame(reg, w, px, py, kind="sim", q=None):
    """Image pixel -> frame arcsec through the image WCS and its star registration."""
    ra, de = w.all_pix2world(np.ravel(px), np.ravel(py), 0)
    fx, fy = (np.asarray(v) * 3600 for v in to_std(ra, de, reg["a0"], reg["d0"]))
    gx, gy = apply_transform(kind, reg["T_" + kind] if q is None else q, fx, fy)
    r2, d2 = std_to_radec(gx / 3600, gy / 3600, reg["a0"], reg["d0"])
    X, Y = frame_std(r2, d2)
    return X.reshape(np.shape(px)), Y.reshape(np.shape(px))


def frame_to_pix(reg, w, X, Y):
    """Frame arcsec -> image pixel (primary similarity registration)."""
    ra, de = frame_radec(np.ravel(X), np.ravel(Y))
    gx, gy = (np.asarray(v) * 3600 for v in to_std(ra, de, reg["a0"], reg["d0"]))
    fx, fy = invert_sim(reg["T_sim"], gx, gy)
    r2, d2 = std_to_radec(fx / 3600, fy / 3600, reg["a0"], reg["d0"])
    px, py = w.all_world2pix(r2, d2, 0)
    return np.asarray(px).reshape(np.shape(X)), np.asarray(py).reshape(np.shape(X))


# ---------------------------------------------------------------- images on the frame
def footprint_box(reg, w, shape):
    H, W = shape
    cx = np.array([0, W - 1, 0, W - 1, W / 2, 0, W - 1, W / 2]); cy = np.array([0, 0, H - 1, H - 1, 0, H / 2, H / 2, H - 1])
    X, Y = pix_to_frame(reg, w, cx, cy)
    i, j = frame_ij(X, Y)
    return (max(0, int(np.floor(i.min())) - 2), min(NG, int(np.ceil(i.max())) + 3),
            max(0, int(np.floor(j.min())) - 2), min(NG, int(np.ceil(j.max())) + 3))


def on_frame(reg, smooth_to=None, cr_clean=False):
    """The image resampled onto its frame box: (box, values, valid). cr_clean: single exposures (not cosmic-ray
    rejected): pixels more than 6 sigma above their 3 x 3 median take the median."""
    from astropy.wcs import WCS
    from scipy import ndimage as nd
    h, k, sci, wht = open_hst(reg["file"]); w = WCS(h[k].header, h)
    if cr_clean:
        med = nd.median_filter(sci, size=3); dd = sci - med; nz = dd[sci != 0]
        sg = 1.4826 * np.median(np.abs(nz - np.median(nz)))
        sci = np.where(dd > 6 * sg, med, sci).astype(np.float32)
    if smooth_to is not None:
        s_own = reg["star_sigma_px"] * reg["pix_arcsec"]
        kk = math.sqrt(max(smooth_to ** 2 - s_own ** 2, 0)) / reg["pix_arcsec"]
        if kk > 0: sci = nd.gaussian_filter(sci, kk)
    cov = (wht > 0).astype(np.float32)
    i0, i1, j0, j1 = footprint_box(reg, w, sci.shape)
    jj, ii = np.mgrid[j0:j1, i0:i1]
    X, Y = frame_xy(ii + 0.0, jj + 0.0)
    px, py = frame_to_pix(reg, w, X, Y)
    V = nd.map_coordinates(sci, [py.ravel(), px.ravel()], order=1, cval=0).reshape(X.shape)
    C = nd.map_coordinates(cov, [py.ravel(), px.ravel()], order=1, cval=0).reshape(X.shape)
    ok = C > 0.999
    ok = nd.binary_erosion(ok, iterations=int(round(1.0 / PIX)))
    return (i0, i1, j0, j1), V.astype(np.float32), ok


def star_mask_frame(gaia_csv, epochs, box):
    i0, i1, j0, j1 = box
    m = np.zeros((j1 - j0, i1 - i0), bool)
    yy, xx = np.ogrid[j0:j1, i0:i1]
    for ep in epochs:
        ra, de, g, _ = gaia(gaia_csv, ep)
        X, Y = frame_std(ra, de); I, J = frame_ij(X, Y)
        rad = np.clip(0.6 + 0.25 * (19 - np.nan_to_num(g, nan=20)), 0.6, 4.0) / PIX
        for a, b, r in zip(I, J, rad):
            if i0 - r <= a < i1 + r and j0 - r <= b < j1 + r:
                xa, xb = int(max(i0, a - r)), int(min(i1, a + r + 1)); ya, yb = int(max(j0, b - r)), int(min(j1, b + r + 1))
                if xb > xa and yb > ya:
                    m[ya - j0:yb - j0, xa - i0:xb - i0] |= (xx[:, xa - i0:xb - i0] - a) ** 2 + (yy[ya - j0:yb - j0] - b) ** 2 < r * r
    X, Y = frame_std(*PSR); I, J = frame_ij(X, Y); r = 3.0 / PIX
    m |= (xx - I) ** 2 + (yy - J) ** 2 < r * r
    return m


def hpass(V, ok):
    from scipy import ndimage as nd
    s = HP_SIG / PIX
    a = np.where(ok, V, 0.0).astype(np.float64)
    lo = nd.gaussian_filter(a, s) / np.maximum(nd.gaussian_filter(ok.astype(np.float64), s), 1e-6)
    return np.where(ok, a - lo, 0.0).astype(np.float32)


# ---------------------------------------------------------------- displacements
def ncc_fft(t, mt, wv, mw):
    from scipy.signal import fftconvolve
    tz = np.where(mt, t - t[mt].mean(), 0.0)
    wz = np.where(mw, wv, 0.0)
    num = fftconvolve(wz, tz[::-1, ::-1], mode="valid")
    den_w = fftconvolve(wz ** 2, mt[::-1, ::-1].astype(float), mode="valid")
    s_w = fftconvolve(wz, mt[::-1, ::-1].astype(float), mode="valid")
    nmt = mt.sum()
    var_w = np.maximum(den_w - s_w ** 2 / nmt, 1e-30)
    return num / np.sqrt(var_w * (tz ** 2).sum())


def refine(t, mt, crop, mcrop, k, d0):
    """Sub-pixel shift (px) of crop (template size + 2k margin) that best matches t; returns shift, sd."""
    from scipy import ndimage as nd
    from scipy.optimize import least_squares
    n = t.shape[0]; sl = (slice(k, k + n), slice(k, k + n))

    def res(p):
        sh = nd.shift(crop, (-p[1], -p[0]), order=3, mode="constant")[sl]
        ms = nd.shift(mcrop.astype(float), (-p[1], -p[0]), order=1, mode="constant")[sl] > 0.99
        return (mt * ms * (t - p[2] * sh - p[3])).ravel()
    s = least_squares(res, [d0[0], d0[1], 1.0, 0.0], x_scale=[0.3, 0.3, 0.3, abs(t[mt]).std() + 1e-30])
    dof = max(1, int(mt.sum()) - 4)
    cov = np.linalg.pinv(s.jac.T @ s.jac) * (np.sum(s.fun ** 2) / dof)
    return s.x, np.sqrt(np.abs(np.diag(cov)[:2]))


def measure_pairs(A, B, f1, ps_arcsec, tag):
    """Patches of image A (template) found in image B. A, B: dicts with box, hp, ok, epoch (scalar or map)."""
    PS = int(round(ps_arcsec / PIX)); K = int(round(SEARCH / PIX))
    i0, i1, j0, j1 = A["box"]; I0, I1, J0, J1 = B["box"]
    rows = []
    start_i = (i0 // PS + 1) * PS; start_j = (j0 // PS + 1) * PS
    for jc in range(start_j, j1 - PS, PS):
        for ic in range(start_i, i1 - PS, PS):
            a_sl = (slice(jc - j0, jc - j0 + PS), slice(ic - i0, ic - i0 + PS))
            ta, ma = A["hp"][a_sl], A["ok"][a_sl] & ~A["mask"][a_sl]
            if ta.shape != (PS, PS) or ma.mean() < 0.9: continue
            wj0, wi0 = jc - K - J0, ic - K - I0
            if wj0 < 0 or wi0 < 0 or wj0 + PS + 2 * K > J1 - J0 or wi0 + PS + 2 * K > I1 - I0: continue
            b_sl = (slice(wj0, wj0 + PS + 2 * K), slice(wi0, wi0 + PS + 2 * K))
            wb, mb = B["hp"][b_sl], B["ok"][b_sl] & ~B["mask"][b_sl]
            if mb.mean() < 0.9 or np.abs(ta[ma]).std() <= 0: continue
            c = ncc_fft(ta, ma, wb, mb)
            jy, jx = np.unravel_index(np.nanargmax(c), c.shape); cpk = float(c[jy, jx])
            dx0, dy0 = jx - K, jy - K
            if cpk < 0.3 or abs(dx0) >= K - 1 or abs(dy0) >= K - 1: continue
            k = 4
            cr_sl = (slice(wj0 + K + dy0 - k, wj0 + K + dy0 + PS + k), slice(wi0 + K + dx0 - k, wi0 + K + dx0 + PS + k))
            crop, mcrop = B["hp"][cr_sl], B["ok"][cr_sl] & ~B["mask"][cr_sl]
            if crop.shape != (PS + 2 * k, PS + 2 * k): continue
            p, e = refine(ta, ma, crop, mcrop, k, (0.0, 0.0))
            if abs(p[0]) > 1 or abs(p[1]) > 1: continue
            dx, dy = (dx0 + p[0]) * PIX, (dy0 + p[1]) * PIX
            gy_, gx_ = np.gradient(ta); g = (gx_ ** 2 + gy_ ** 2) * ma
            oy, ox = np.mgrid[0:PS, 0:PS]
            ci, cj = ic + (g * ox).sum() / g.sum(), jc + (g * oy).sum() / g.sum()
            Xw, Yw = frame_xy(ci, cj); Xg, Yg = frame_xy(ic + PS / 2 - 0.5, jc + PS / 2 - 0.5)
            t1 = A["epoch"] if np.isscalar(A["epoch"]) else float(np.mean(A["epoch"][a_sl][ma]))
            t2 = B["epoch"] if np.isscalar(B["epoch"]) else float(np.mean(B["epoch"][b_sl][mb]))
            rows.append(dict(tag=tag, t1=float(t1), t2=float(t2), X=float(Xw), Y=float(Yw), Xg=float(Xg), Yg=float(Yg),
                             dx=float(dx * f1), dy=float(dy * f1), ex=float(e[0] * PIX * f1), ey=float(e[1] * PIX * f1), ncc=cpk))
    return rows


# ---------------------------------------------------------------- expansion fit
def fit_expansion(R, weights="ivar", rotation=True, centre="weighted", clip=4.0, n_boot=1000, seed=7):
    from scipy.optimize import least_squares
    X = np.c_[[r["X"] if centre == "weighted" else r["Xg"] for r in R], [r["Y"] if centre == "weighted" else r["Yg"] for r in R]]
    D = np.c_[[r["dx"] for r in R], [r["dy"] for r in R]]
    E = np.c_[[r["ex"] for r in R], [r["ey"] for r in R]]
    t1 = np.array([r["t1"] for r in R]); dt = np.array([r["t2"] for r in R]) - t1

    def lin(m, s):                                         # linear start: d / dt = e X - b + rho J X
        n = m.sum(); A = np.zeros((2 * n, 4)); b = np.empty(2 * n)
        A[0::2, 0] = X[m, 0]; A[0::2, 1] = -1; A[0::2, 3] = -X[m, 1]
        A[1::2, 0] = X[m, 1]; A[1::2, 2] = -1; A[1::2, 3] = X[m, 0]
        b[0::2] = D[m, 0] / dt[m]; b[1::2] = D[m, 1] / dt[m]
        w = np.ones(2 * n) if weights == "equal" else 1 / np.repeat((np.hypot(E[m, 0], s) + 0 * E[m, 1]) / dt[m], 2) ** 2
        if not rotation: A = A[:, :3]
        sw = np.sqrt(w); p = np.linalg.lstsq(A * sw[:, None], b * sw, rcond=None)[0]
        e, bx, by = p[:3]; rho = p[3] if rotation else 0.0
        return np.array([float(np.mean(t1[m]) - 1 / e), bx / e, by / e, rho])

    def model(p, m):
        tc, cx, cy, rho = p
        rx, ry = X[m, 0] - cx, X[m, 1] - cy; k = dt[m] / (t1[m] - tc)
        return k * rx - dt[m] * rho * ry, k * ry + dt[m] * rho * rx

    def fit(m, s, p0):
        def res(p):
            if not rotation: p = np.r_[p, 0.0]
            mx, my = model(p, m)
            sx = np.ones(m.sum()) if weights == "equal" else np.sqrt(E[m, 0] ** 2 + s ** 2)
            sy = np.ones(m.sum()) if weights == "equal" else np.sqrt(E[m, 1] ** 2 + s ** 2)
            return np.r_[(D[m, 0] - mx) / sx, (D[m, 1] - my) / sy]
        q = least_squares(res, p0 if rotation else p0[:3])
        p = q.x if rotation else np.r_[q.x, 0.0]
        return p, float(np.sum(q.fun ** 2))

    m = np.ones(len(R), bool); s = 0.05
    p = lin(m, s)
    for _ in range(12):
        if weights == "equal": s_new = 0.0
        else:
            lo, hi = 0.0, 5.0
            for _ in range(36):
                mid = 0.5 * (lo + hi); pp, chi2 = fit(m, mid, p)
                if chi2 / (2 * m.sum() - 4) > 1: lo = mid
                else: hi = mid
            s_new = mid
        p, chi2 = fit(m, s_new, p); s = s_new
        mx, my = model(p, np.ones(len(R), bool))
        res_ = D - np.c_[mx, my]                                       # robust: each axis's MAD over the kept patches
        sx_ = 1.4826 * np.median(np.abs(res_[m, 0] - np.median(res_[m, 0]))); sy_ = 1.4826 * np.median(np.abs(res_[m, 1] - np.median(res_[m, 1])))
        new = np.hypot(res_[:, 0] / max(sx_, 1e-9), res_[:, 1] / max(sy_, 1e-9)) < clip
        if (new == m).all(): break
        m = new
    rng = np.random.default_rng(seed); idx = np.flatnonzero(m); B = []
    for _ in range(n_boot):
        bi = rng.choice(idx, len(idx)); mb = np.zeros(len(R), bool)
        Xs, Ds, Es, t1s, dts = X, D, E, t1, dt
        # resample with replacement: rebuild the arrays through an index map
        X, D, E, t1, dt = Xs[bi], Ds[bi], Es[bi], t1s[bi], dts[bi]
        try: pb, _ = fit(np.ones(len(bi), bool), s, p)
        except Exception: pb = p * np.nan
        X, D, E, t1, dt = Xs, Ds, Es, t1s, dts
        B.append(pb)
    B = np.array(B)
    return dict(n=int(m.sum()), n_all=int(len(R)), kept=m.tolist(), t_conv=float(p[0]), centre=[float(p[1]), float(p[2])], rho=float(p[3]),
                extra_scatter=float(s), t1_mean=float(np.mean(t1[m])), dt_mean=float(np.mean(dt[m])),
                t_conv_sd=float(np.nanstd(B[:, 0])), centre_sd=[float(np.nanstd(B[:, 1])), float(np.nanstd(B[:, 2]))],
                rho_sd=float(np.nanstd(B[:, 3])), boot=B.tolist())


# ---------------------------------------------------------------- pulsar
def pulsar_fit(path, reg, radius=0.35, psf="gauss", reg_kind="sim"):
    from astropy.wcs import WCS
    from scipy import ndimage as nd
    from scipy.optimize import least_squares
    h, k, sci, wht = open_hst(path); w = WCS(h[k].header, h); s = reg["pix_arcsec"]
    x0, y0 = frame_to_pix(reg, w, *frame_std(*PSR))
    r2 = int(round(2.0 / s)); xi, yi = int(round(float(x0))), int(round(float(y0)))
    if not (r2 + 2 <= xi < sci.shape[1] - r2 - 2 and r2 + 2 <= yi < sci.shape[0] - r2 - 2): return None   # not in this image
    box = sci[yi - r2:yi + r2 + 1, xi - r2:xi + r2 + 1]; wb = wht[yi - r2:yi + r2 + 1, xi - r2:xi + r2 + 1]
    r1 = int(round(1.0 / s)); w1 = wht[yi - r1:yi + r1 + 1, xi - r1:xi + r1 + 1]
    if box.size == 0 or (w1 <= 0).any(): return None
    sm = nd.gaussian_filter(box, 1.0); jy, jx = np.unravel_index(np.argmax(sm), sm.shape)
    cx, cy = xi - r2 + jx, yi - r2 + jy
    rp = radius / s; R = int(math.ceil(rp)) + 1
    cut = sci[cy - R:cy + R + 1, cx - R:cx + R + 1].astype(float)
    yy, xx = np.mgrid[-R:R + 1, -R:R + 1]; inr = xx ** 2 + yy ** 2 <= rp ** 2
    pk = cut.max()
    sig_star = reg["star_sigma_px"]
    sat = False
    if psf == "gauss":
        def model(q, xx=xx, yy=yy):
            a, x_, y_, sx, sy, th, b0, bx, by = q
            ct, st = math.cos(th), math.sin(th); u = (xx - x_) * ct + (yy - y_) * st; v = -(xx - x_) * st + (yy - y_) * ct
            return a * np.exp(-0.5 * ((u / sx) ** 2 + (v / sy) ** 2)) + b0 + bx * xx + by * yy
        q0 = [pk, 0.0, 0.0, sig_star, sig_star, 0.0, float(np.median(cut)), 0.0, 0.0]
        use = inr.copy()
        fitq = least_squares(lambda q: (model(q) - cut)[use], q0)
        sig_fit = math.sqrt(abs(fitq.x[3] * fitq.x[4]))
        if not (0.5 * sig_star < sig_fit < 3.0 * sig_star) or abs(fitq.x[1]) > rp or abs(fitq.x[2]) > rp:
            return None                                     # the fit failed (not a point source here): image dropped
        if sig_fit > 1.25 * sig_star:                       # saturated (flat top): the wings only
            sat = True; use = inr & (cut < 0.5 * pk)
            fitq = least_squares(lambda q: (model(q) - cut)[use], fitq.x)
        q = fitq
        dof = max(1, int(use.sum()) - 9)
        cov = np.linalg.pinv(q.jac.T @ q.jac) * (np.sum(q.fun ** 2) / dof)
        ox, oy = q.x[1], q.x[2]; sx_, sy_ = math.sqrt(abs(cov[1, 1])), math.sqrt(abs(cov[2, 2]))
        sig_fit = math.sqrt(abs(q.x[3] * q.x[4]))
    else:                                                   # empirical PSF: the median of the registration stars
        stamps = []
        for px_, py_ in zip(reg["px"], reg["py"]):
            ix, iy = int(round(px_)), int(round(py_))
            st = sci[iy - R - 2:iy + R + 3, ix - R - 2:ix + R + 3].astype(float)
            if st.shape != (2 * R + 5, 2 * R + 5): continue
            st = nd.shift(st, (iy - py_, ix - px_), order=3)[2:-2, 2:-2]
            st = st - np.median(st); n_ = st.max()
            if n_ > 0: stamps.append(st / n_)
        P = np.median(np.array(stamps), 0) if stamps else None
        if P is None: return None

        def modelp(q):
            a, x_, y_, b0, bx, by = q
            return a * nd.shift(P, (y_, x_), order=3, mode="nearest") + b0 + bx * xx + by * yy
        use = inr
        q = least_squares(lambda q: (modelp(q) - cut)[use], [pk, 0, 0, float(np.median(cut)), 0, 0], diff_step=1e-3)
        dof = max(1, int(use.sum()) - 6)
        cov = np.linalg.pinv(q.jac.T @ q.jac) * (np.sum(q.fun ** 2) / dof)
        ox, oy = q.x[1], q.x[2]; sx_, sy_ = math.sqrt(abs(cov[1, 1])), math.sqrt(abs(cov[2, 2])); sig_fit = float("nan")
        if abs(ox) > rp or abs(oy) > rp: return None
    px_, py_ = cx + ox, cy + oy
    X, Y = pix_to_frame(reg, w, np.array([px_]), np.array([py_]), kind=reg_kind)
    # the centroid error in frame arcsec (scale only), and the registration error by bootstrapping the stars
    rng = np.random.default_rng(11); fx, fy, gx, gy = (np.array(reg[k_]) for k_ in ("fx", "fy", "gx", "gy")); P_ = []
    for _ in range(300):
        bi = rng.integers(0, len(fx), len(fx)); qb = fit_transform("sim", fx[bi], fy[bi], gx[bi], gy[bi])
        P_.append(np.ravel(pix_to_frame(reg, w, np.array([px_]), np.array([py_]), kind="sim", q=qb)))
    P_ = np.array(P_)
    return dict(file=Path(path).name, epoch=reg["epoch"], X=float(X[0]), Y=float(Y[0]),
                cen_sd=[float(sx_ * s), float(sy_ * s)], reg_sd=[float(P_[:, 0].std()), float(P_[:, 1].std())],
                sigma_px=float(sig_fit), star_sigma_px=float(sig_star), saturated=sat, peak=float(pk), pix=[float(px_), float(py_)])


def combine_pulsar(fits_):
    if not fits_: return None
    X = np.array([[f["X"], f["Y"]] for f in fits_]); S = np.array([np.hypot(f["cen_sd"], f["reg_sd"]) for f in fits_])
    w = 1 / S ** 2; m = (X * w).sum(0) / w.sum(0); sd = 1 / np.sqrt(w.sum(0))
    we = w.mean(1); ep = float((np.array([f["epoch"] for f in fits_]) * we).sum() / we.sum())   # the epoch weighted as the position
    return dict(X=float(m[0]), Y=float(m[1]), sd=[float(sd[0]), float(sd[1])], epoch=ep,
                files=[f["file"] for f in fits_])


def trace_back(P1, P2, c, c_cov, f2, o2):
    """Closest approach of the pulsar's track to c, with Monte Carlo errors. P1 is blinded: P2 - f2 (P2 - P1)."""
    rng = np.random.default_rng(5); n = 20000
    p1 = np.array([P1["X"], P1["Y"]]); p2 = np.array([P2["X"], P2["Y"]]); dtp = P2["epoch"] - P1["epoch"]
    p1b = p2 - f2 * (p2 - p1)
    def one(p1_, p2_, c_):
        mu = (p2_ - p1_) / dtp; m = np.hypot(*mu); u = mu / m; r = p2_ - c_
        tau = (r @ u) / m; b = abs(r[0] * u[1] - r[1] * u[0])
        return tau, b, mu
    tau, b, mu = one(p1b, p2, np.asarray(c))
    T = []; Bb = []
    s1 = np.array(P1["sd"]) * f2; s2 = np.array(P2["sd"])
    cs = rng.multivariate_normal(np.asarray(c), c_cov, n)
    for i in range(n):
        q1 = p1b + rng.normal(0, 1, 2) * np.hypot(s1, 0 * s1); q2 = p2 + rng.normal(0, 1, 2) * s2
        t_, b_, _ = one(q1, q2, cs[i]); T.append(t_); Bb.append(b_)
    T = np.array(T); Bb = np.array(Bb)
    return dict(t_birth=float(P2["epoch"] - tau + o2), t_birth_sd=float(T.std()), tau=float(tau), tau_sd=float(T.std()),
                mu_mas_yr=[float(mu[0] * 1e3), float(mu[1] * 1e3)], mu_total_mas_yr=float(np.hypot(*mu) * 1e3),
                pa_deg=float(np.degrees(np.arctan2(mu[0], mu[1])) % 360),
                b_arcsec=float(b), b_sd=float(Bb.std()), b_mc_median=float(np.median(Bb)))


# ---------------------------------------------------------------- distance
def wq(x, w, q):
    o = np.argsort(x); c = np.cumsum(w[o]); return float(np.interp(q * c[-1], c, x[o]))


def wks(a, wa, b, wb):
    """Light-weighted two-sample KS distance."""
    grid = np.sort(np.r_[a, b]); grid = grid[:: max(1, len(grid) // 4000)]
    def cdf(x, w):
        o = np.argsort(x); c = np.cumsum(w[o]) / w.sum(); return np.interp(grid, x[o], c, left=0, right=1)
    return float(np.max(np.abs(cdf(a, wa) - cdf(b, wb))))


def distance(sitelle_npz, c, t_conv, f3, q=(0.1, 0.9), weighting="light", vc_mode="mid"):
    z = np.load(sitelle_npz)
    L = (np.clip(z["flux_ha"], 0, None) + np.clip(z["flux_n2_6585"], 0, None) + np.clip(z["flux_s2_6718"], 0, None)
         + np.clip(z["flux_s2_6733"], 0, None)).astype(np.float64)
    v = z["v_kms"].astype(np.float64); ok = np.isfinite(v) & (L > 0)
    X, Y = frame_std(z["ra"], z["dec"]); X, Y, v, L = X[ok], Y[ok], v[ok], L[ok]
    w = L if weighting == "light" else np.ones_like(L)
    vc = 0.5 * (wq(v, w, 0.1) + wq(v, w, 0.9)) if vc_mode == "mid" else wq(v, w, 0.5)
    Zpc = (v - vc) * (T22 - t_conv) * YR_S / PC_KM
    W = lambda a: wq(a, w, q[1]) - wq(a, w, q[0])
    phis = np.radians(np.arange(0, 180, 5))
    U = [(X - c[0]) * math.sin(p) + (Y - c[1]) * math.cos(p) for p in phis]   # phi: position angle, east of north
    Wu = np.array([W(u) for u in U]); Wz = W(Zpc)
    D_iso = 206265 * Wz / Wu.mean() * f3; D_min = 206265 * Wz / Wu.min() * f3; D_maj = 206265 * Wz / Wu.max() * f3
    # shape test (subsample for speed: every 8th component, same weights)
    sub = slice(None, None, 8)
    std = lambda a: (a - wq(a, w, 0.5)) / W(a)
    sz = std(Zpc)[sub]; su = [std(u)[sub] for u in U]; ws_ = w[sub]
    ks_z = np.array([wks(sz, ws_, s, ws_) for s in su])
    ks_sky = max(wks(su[i], ws_, su[j], ws_) for i in range(0, len(su), 3) for j in range(i + 3, len(su), 3))
    near = wq(Zpc, w, 0.5) - wq(Zpc, w, 0.1); far = wq(Zpc, w, 0.9) - wq(Zpc, w, 0.5)
    fast = float(w[np.abs(v - vc) > 1500].sum() / w.sum())
    return dict(D_iso_pc=float(D_iso), D_minor_pc=float(D_min), D_major_pc=float(D_maj), v_c=float(vc),
                W_z_pc=float(Wz * f3), W_sky_mean_arcsec=float(Wu.mean()), W_sky_min=float(Wu.min()), W_sky_max=float(Wu.max()),
                pa_minor_deg=float(np.degrees(phis[np.argmin(Wu)])), pa_major_deg=float(np.degrees(phis[np.argmax(Wu)])),
                ks_z_min=float(ks_z.min()), ks_z_best_pa=float(np.degrees(phis[np.argmin(ks_z)])), ks_sky_max=float(ks_sky),
                shape_test_pass=bool(ks_z.min() <= ks_sky), near_side_width=float(near), far_side_width=float(far),
                light_fraction_fast=fast, n=int(len(v)))


# ---------------------------------------------------------------- the minimum-scatter estimator (protocol amendment 1)
def min_scatter_date(R, lo=500.0, hi=1950.0):
    """The date at which the patches, each moved back at its own measured rate, are least spread about their mean
    (biased toward the present: Bietenholz & Nugent 2015). Displacements are as measured (blinded with f1)."""
    from scipy.optimize import minimize_scalar
    X = np.c_[[r["X"] for r in R], [r["Y"] for r in R]]; V = np.c_[[r["dx"] for r in R], [r["dy"] for r in R]]
    t1 = np.array([r["t1"] for r in R]); V = V / (np.array([r["t2"] for r in R]) - t1)[:, None]
    def spread(t):
        Q = X + (t - t1)[:, None] * V; return float(((Q - Q.mean(0)) ** 2).sum(1).mean())
    t = minimize_scalar(spread, bounds=(lo, hi), method="bounded").x
    rng = np.random.default_rng(9); B = []
    for _ in range(300):
        bi = rng.integers(0, len(R), len(R)); Xs, Vs, ts = X, V, t1
        X, V, t1 = Xs[bi], Vs[bi], ts[bi]
        B.append(minimize_scalar(spread, bounds=(lo, hi), method="bounded").x)
        X, V, t1 = Xs, Vs, ts
    return dict(t_conv=float(t), t_conv_sd=float(np.std(B)))


# ---------------------------------------------------------------- filter mismatch per patch
def mismatch_fraction(rows, sitelle_npz, svo):
    z = np.load(sitelle_npz)
    fw0, ft0 = filt(Path(svo) / "HST_WFPC2-WF.F673N.xml"); fw4, ft4 = filt(Path(svo) / "HST_WFC3_UVIS1.F673N.xml")
    v = z["v_kms"].astype(float); X, Y = frame_std(z["ra"], z["dec"])
    tot = np.zeros(len(v)); bad = np.zeros(len(v))
    for lam, key in ((6718.29, "flux_s2_6718"), (6732.67, "flux_s2_6733")):
        f = np.clip(z[key].astype(float), 0, None); l = lam * (1 + v / C_KMS)
        a = np.interp(l, fw0, ft0, left=0, right=0) / ft0.max(); b = np.interp(l, fw4, ft4, left=0, right=0) / ft4.max()
        mx = np.maximum(a, b); mis = (mx > 0.02) & (np.abs(a - b) > 0.2 * mx)
        tot += f; bad += f * mis
    from scipy.spatial import cKDTree
    tr = cKDTree(np.c_[X, Y]); out = []
    for r in rows:
        ii = tr.query_ball_point([r["X"], r["Y"]], 10.0)
        out.append(float(bad[ii].sum() / max(tot[ii].sum(), 1e-30)) if ii else np.nan)
    return np.array(out)


# ---------------------------------------------------------------- run
def run(a):
    work = Path(a.work); work.mkdir(parents=True, exist_ok=True)
    S, blinded = sealed(a.sealed)
    f1, f2, f3, o2 = S["f1"], S["f2"], S["f3"], S["o2"]
    tag = "blinded" if blinded else "unblinded"
    log = lambda *x: print(*x, flush=True)
    # registrations (cached; dates are not involved)
    regf = work / "registrations.json"
    if regf.exists(): REG = json.loads(regf.read_text())
    else:
        REG = {}
        for p in sorted(glob.glob(str(Path(a.hst2000) / "*.fits"))) + sorted(glob.glob(str(Path(a.hst2024) / "*.fits"))) + \
                sorted(glob.glob(str(Path(a.hst2000exp) / "hst_08222_04_*.fits"))):
            r = register(p, a.gaia)
            if r: REG[Path(p).name] = r; log("registered", r["name"], r["n"], "stars, rms", round(r["rms_arcsec"], 4))
        regf.write_text(json.dumps(REG))
    usable = {k: r for k, r in REG.items() if r["n"] >= 8 and r["rms_arcsec"] <= 0.05}
    w2000 = [k for k in usable if "wfpc2" in k and "_wf_drz" in k]; w2024 = [k for k in usable if k.startswith("if85")]
    log("usable: 2000", len(w2000), "of 8; 2024", len(w2024), "of 6")
    sig2000 = float(np.median([usable[k]["star_sigma_px"] * usable[k]["pix_arcsec"] for k in w2000]))
    # the 2024 mosaic on the frame
    mos = work / "mosaic2024.npz"
    if mos.exists():
        z = np.load(mos); M24 = dict(box=tuple(z["box"]), hp=z["hp"], ok=z["ok"], epoch=z["epoch"], mask=z["mask"])
    else:
        parts = [(on_frame(usable[k], smooth_to=sig2000), usable[k]["epoch"]) for k in w2024]
        i0 = min(p[0][0][0] for p in parts); i1 = max(p[0][0][1] for p in parts)
        j0 = min(p[0][0][2] for p in parts); j1 = max(p[0][0][3] for p in parts)
        acc = np.zeros((j1 - j0, i1 - i0)); cnt = np.zeros_like(acc); ep = np.zeros_like(acc)
        for (box, V, ok), e in parts:
            sl = (slice(box[2] - j0, box[3] - j0), slice(box[0] - i0, box[1] - i0))
            acc[sl] += np.where(ok, V, 0); cnt[sl] += ok; ep[sl] += np.where(ok, e, 0)
        ok = cnt > 0; V = np.where(ok, acc / np.maximum(cnt, 1), 0); E = np.where(ok, ep / np.maximum(cnt, 1), 0)
        box = (i0, i1, j0, j1)
        M24 = dict(box=box, hp=hpass(V, ok), ok=ok, epoch=E.astype(np.float32),
                   mask=star_mask_frame(a.gaia, [float(np.mean([usable[k]["epoch"] for k in w2024]))] + [usable[k]["epoch"] for k in w2000[:1]], box))
        np.savez_compressed(mos, box=np.array(box), hp=M24["hp"], ok=M24["ok"], epoch=M24["epoch"], mask=M24["mask"])
    log("2024 mosaic", M24["box"])
    # patches, for each patch size
    def pointing(k, cr=False):
        box, V, ok = on_frame(usable[k], cr_clean=cr)
        return dict(box=box, hp=hpass(V, ok), ok=ok, epoch=usable[k]["epoch"],
                    mask=star_mask_frame(a.gaia, [usable[k]["epoch"], float(np.mean([usable[q]["epoch"] for q in w2024]))], box))
    rowsf = work / f"patch_rows_{tag}.json"
    if rowsf.exists(): ROWS = json.loads(rowsf.read_text())
    else:
        ROWS = {}
        for k in sorted(w2000):
            A = pointing(k)
            for ps in (10.0, 20.0, 40.0):
                rr = measure_pairs(A, M24, f1, ps, k)
                ROWS.setdefault(str(ps), []).extend(rr); log(k, ps, len(rr), "patches")
        rowsf.write_text(json.dumps(ROWS))
    # the registration variants as corrections at each patch (image pixel positions through each transform)
    from astropy.wcs import WCS
    def reg_correction(rows, kind):
        Wc = {}
        out = []
        for r in rows:
            k1 = r["tag"]
            if "T_" + kind not in usable[k1]: out.append(None); continue
            if k1 not in Wc: h, kk, *_ = open_hst(usable[k1]["file"]); Wc[k1] = WCS(h[kk].header, h)
            p1 = frame_to_pix(usable[k1], Wc[k1], np.array([r["X"]]), np.array([r["Y"]]))
            X1v = pix_to_frame(usable[k1], Wc[k1], *p1, kind=kind)
            X2 = (r["X"] + r["dx"] / f1, r["Y"] + r["dy"] / f1)
            # the 2024 image that covers X2 best (largest distance from its edges)
            best = None
            for k2 in w2024:
                if "T_" + kind not in usable[k2]: continue
                if k2 not in Wc: h, kk, *_ = open_hst(usable[k2]["file"]); Wc[k2] = WCS(h[kk].header, h)
                px, py = frame_to_pix(usable[k2], Wc[k2], np.array([X2[0]]), np.array([X2[1]]))
                H_, W_ = Wc[k2].pixel_shape[1], Wc[k2].pixel_shape[0]
                edge = min(px[0], py[0], W_ - px[0], H_ - py[0])
                if best is None or edge > best[0]: best = (edge, k2, px, py)
            if best is None or best[0] < 0: out.append(None); continue
            X2v = pix_to_frame(usable[best[1]], Wc[best[1]], best[2], best[3], kind=kind)
            d1 = (X1v[0][0] - r["X"], X1v[1][0] - r["Y"]); d2 = (X2v[0][0] - X2[0], X2v[1][0] - X2[1])
            q = dict(r); q["dx"] = r["dx"] + f1 * (d2[0] - d1[0]); q["dy"] = r["dy"] + f1 * (d2[1] - d1[1]); out.append(q)
        return [q for q in out if q is not None]
    # pulsar distance of each patch
    PX, PY = frame_std(*PSR)
    def cut(rows, rmin): return [r for r in rows if math.hypot(r["X"] - PX, r["Y"] - PY) >= rmin]
    prim_rows = cut(ROWS["20.0"], 40.0)
    if len(prim_rows) < 10:
        raise SystemExit("too few patches to fit")
    P = fit_expansion(prim_rows)
    log("primary t_conv (" + tag + "):", round(P["t_conv"], 2), "+-", round(P["t_conv_sd"], 2), "n", P["n"])
    V = {}
    V["pulsar_cut_0"] = fit_expansion(cut(ROWS["20.0"], 0.0), n_boot=200)
    V["pulsar_cut_80"] = fit_expansion(cut(ROWS["20.0"], 80.0), n_boot=200)
    V["patch_10"] = fit_expansion(cut(ROWS["10.0"], 40.0), n_boot=200)
    V["patch_40"] = fit_expansion(cut(ROWS["40.0"], 40.0), n_boot=200)
    V["geometric_centre"] = fit_expansion(prim_rows, centre="geometric", n_boot=200)
    V["equal_weights"] = fit_expansion(prim_rows, weights="equal", n_boot=200)
    V["no_rotation"] = fit_expansion(prim_rows, rotation=False, n_boot=200)
    V["reg_affine"] = fit_expansion(reg_correction(prim_rows, "aff"), n_boot=200)
    pr2 = reg_correction(prim_rows, "poly2")
    if len(pr2) >= 40: V["reg_poly2"] = fit_expansion(pr2, n_boot=200)
    mf = mismatch_fraction(prim_rows, a.sitelle, a.svo); med = np.nanmedian(mf)
    lo_r = [r for r, f in zip(prim_rows, mf) if f <= med]; hi_r = [r for r, f in zip(prim_rows, mf) if f > med]
    V["filter_low"] = fit_expansion(lo_r, n_boot=200); V["filter_high"] = fit_expansion(hi_r, n_boot=200)
    V["min_scatter"] = min_scatter_date([r for r, k in zip(prim_rows, P["kept"]) if k])   # the fit's patches (clipped set)
    d = lambda k: abs(V[k]["t_conv"] - P["t_conv"])
    sysd = {
        "registration": max([d(k) for k in ("reg_affine", "reg_poly2") if k in V]),
        "filter_mismatch": 0.5 * abs(V["filter_low"]["t_conv"] - V["filter_high"]["t_conv"]),
        "synchrotron_cut": 0.5 * (max(P["t_conv"], V["pulsar_cut_0"]["t_conv"], V["pulsar_cut_80"]["t_conv"])
                                  - min(P["t_conv"], V["pulsar_cut_0"]["t_conv"], V["pulsar_cut_80"]["t_conv"])),
        "patch_centre": d("geometric_centre"),
        "patch_size": 0.5 * (max(P["t_conv"], V["patch_10"]["t_conv"], V["patch_40"]["t_conv"])
                             - min(P["t_conv"], V["patch_10"]["t_conv"], V["patch_40"]["t_conv"])),
        "weighting": d("equal_weights"), "rotation_term": d("no_rotation"),
        "estimator": 0.5 * d("min_scatter")}
    t_sys = float(math.sqrt(sum(v ** 2 for v in sysd.values())))
    # noise null: WFPC2 exposure split (pointing 04, exposures 01 vs 02)
    null = {}
    ex = [k for k in usable if k.startswith("hst_08222_04_wfpc2_f673n_wf_0")]
    if len(ex) == 2:
        A = pointing(sorted(ex)[0], cr=True); B = pointing(sorted(ex)[1], cr=True)
        nr = measure_pairs(A, B, 1.0, 20.0, "null")
        if nr:
            dd = np.array([[r["dx"], r["dy"]] for r in nr]); ee = np.array([[r["ex"], r["ey"]] for r in nr])
            mean = dd.mean(0); sem = dd.std(0) / math.sqrt(len(dd))
            (work / "null_rows.json").write_text(json.dumps(nr))
            mad = 1.4826 * np.median(np.abs(dd - np.median(dd, 0)), 0)
            null = dict(n=len(nr), mean_arcsec=mean.tolist(), sem_arcsec=sem.tolist(), scatter_arcsec=dd.std(0).tolist(),
                        robust_scatter_arcsec=mad.tolist(), median_arcsec=np.median(dd, 0).tolist(),
                        median_formal_arcsec=np.median(ee, 0).tolist(), bias_sigma=float(np.max(np.abs(mean) / np.maximum(sem, 1e-12))))
    # the pulsar
    puls = {}
    for rad in (0.25, 0.35, 0.5):
        for psf in ("gauss", "emp"):
            for kind in ("sim", "aff"):
                key = f"r{rad}_{psf}_{kind}"
                f00 = [pulsar_fit(usable[k]["file"], usable[k], rad, psf, kind) for k in w2000]
                f24 = [pulsar_fit(usable[k]["file"], usable[k], rad, psf, kind) for k in w2024]
                f00 = [f for f in f00 if f]; f24 = [f for f in f24 if f]
                puls[key] = dict(p2000=combine_pulsar(f00), p2024=combine_pulsar(f24), fits=f00 + f24)
    pnull = {}
    if len(ex) == 2:
        fa = pulsar_fit(usable[sorted(ex)[0]]["file"], usable[sorted(ex)[0]]); fb = pulsar_fit(usable[sorted(ex)[1]]["file"], usable[sorted(ex)[1]])
        if fa and fb: pnull = dict(diff_arcsec=float(math.hypot((fa["pix"][0] - fb["pix"][0]) * usable[sorted(ex)[0]]["pix_arcsec"],
                                                                (fa["pix"][1] - fb["pix"][1]) * usable[sorted(ex)[0]]["pix_arcsec"])))
    c_cov = np.cov(np.array(P["boot"])[:, 1:3].T)
    TB = {}
    for key, pv in puls.items():
        if pv["p2000"] and pv["p2024"]:
            TB[key] = trace_back(pv["p2000"], pv["p2024"], P["centre"], c_cov, f2, o2)
    prim_key = "r0.35_gauss_sim"
    tb = TB.get(prim_key)
    tb_sys = {}
    if tb:
        tb_sys["fit_radius"] = 0.5 * (max(TB[k]["t_birth"] for k in TB if k.endswith("gauss_sim")) - min(TB[k]["t_birth"] for k in TB if k.endswith("gauss_sim")))
        if "r0.35_emp_sim" in TB: tb_sys["psf_model"] = abs(TB["r0.35_emp_sim"]["t_birth"] - tb["t_birth"])
        if "r0.35_gauss_aff" in TB: tb_sys["registration"] = abs(TB["r0.35_gauss_aff"]["t_birth"] - tb["t_birth"])
        tb_sys["common_motion"] = 3.0 * abs(P["t_conv"] - tb["t_birth"]) / max(tb["mu_total_mas_yr"], 1e-9)
        tb_sys_total = float(math.sqrt(sum(v ** 2 for v in tb_sys.values())))
    else: tb_sys_total = float("nan")
    # acceleration (Monte Carlo over the expansion bootstrap and the trace-back spread)
    acc = {}
    if tb:
        rng = np.random.default_rng(3); Bt = np.array(P["boot"])[:, 0]; Bt = Bt[np.isfinite(Bt)]
        tc = rng.choice(Bt, 20000) + rng.normal(0, t_sys, 20000)
        tbr = tb["t_birth"] + rng.normal(0, math.hypot(tb["t_birth_sd"], tb_sys_total), 20000)
        kap = (P["t1_mean"] - tbr) / (P["t1_mean"] - tc); x = 2 * (kap - 1) / (2 - kap)
        k0 = (P["t1_mean"] - tb["t_birth"]) / (P["t1_mean"] - P["t_conv"])
        acc = dict(kappa=float(k0), kappa_sd=float(kap.std()), x=float(2 * (k0 - 1) / (2 - k0)), x_sd=float(np.std(x)),
                   x_16_84=[float(np.percentile(x, 16)), float(np.percentile(x, 84))])
    # distance
    Dp = distance(a.sitelle, P["centre"], P["t_conv"], f3)
    Dv = {"q25_75": distance(a.sitelle, P["centre"], P["t_conv"], f3, q=(0.25, 0.75)),
          "counts": distance(a.sitelle, P["centre"], P["t_conv"], f3, weighting="count"),
          "vc_median": distance(a.sitelle, P["centre"], P["t_conv"], f3, vc_mode="median"),
          "t_conv_plus": distance(a.sitelle, P["centre"], P["t_conv"] + math.hypot(P["t_conv_sd"], t_sys), f3),
          "t_conv_minus": distance(a.sitelle, P["centre"], P["t_conv"] - math.hypot(P["t_conv_sd"], t_sys), f3)}
    d_sys = {"quantiles": abs(Dv["q25_75"]["D_iso_pc"] - Dp["D_iso_pc"]), "weighting": abs(Dv["counts"]["D_iso_pc"] - Dp["D_iso_pc"]),
             "v_c": abs(Dv["vc_median"]["D_iso_pc"] - Dp["D_iso_pc"]),
             "e_error": 0.5 * abs(Dv["t_conv_plus"]["D_iso_pc"] - Dv["t_conv_minus"]["D_iso_pc"])}
    # statistical error of D: bootstrap over components is dominated by e; resample components in 4" cells (64 resamples)
    out = dict(state=tag, protocol="docs/research/2026-12-01-crab-blind-age-protocol.md",
               registrations={k: {q: v[q] for q in ("epoch", "n", "rms_arcsec", "star_sigma_px", "pix_arcsec")} for k, v in usable.items()},
               expansion=dict(primary={k: v for k, v in P.items() if k not in ("boot", "kept")}, t_conv_sys=t_sys, systematics=sysd,
                              variants={k: {q: w for q, w in v.items() if q not in ("boot", "kept")} for k, v in V.items()},
                              exact_homology_note="under exact homology this is a 2-D magnification fit; only the distance tests depth",
                              failed=bool(P["n"] < 40 or (null and null["bias_sigma"] > 3) or P["extra_scatter"] > 0.5),
                              systematics_limited=bool(t_sys > P["t_conv_sd"])),
               noise_null=null, pulsar=dict(primary=puls.get(prim_key), trace_back=TB, systematics=tb_sys, t_birth_sys=tb_sys_total,
                                            exposure_split=pnull,
                                            failed=bool((not tb) or (pnull and pnull["diff_arcsec"] > 0.03) or (tb and tb["b_arcsec"] > 3 * tb["b_sd"])),
                                            informative=bool(tb and math.hypot(tb["t_birth_sd"], tb_sys_total) <= 60.0)),
               acceleration=acc, distance=dict(primary=Dp, variants=Dv, systematics=d_sys,
                                               D_sys=float(math.sqrt(sum(v ** 2 for v in d_sys.values()))),
                                               failed=not Dp["shape_test_pass"]))
    (work / f"results_{tag}.json").write_text(json.dumps(out, indent=1))
    log("written", work / f"results_{tag}.json")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); sp = ap.add_subparsers(dest="cmd")
    r = sp.add_parser("run")
    for k in ("hst2000", "hst2000exp", "hst2024", "gaia", "sitelle", "svo", "sealed", "work"): r.add_argument("--" + k, required=True)
    a = ap.parse_args()
    if a.cmd == "run": run(a)
