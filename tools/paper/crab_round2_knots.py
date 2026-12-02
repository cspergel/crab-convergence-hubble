"""Crab Round 2 (EXTENDED, NOT BLIND): compact knots tracked between Hubble's WFPC2 2000 and WFC3 2024 [S II] F673N.

Designed on 1 December 2026, after the blind analysis was unblinded (docs/research/2026-12-01-crab-blind-age-protocol.md)
and with its results known: nothing here is blind. See docs/research/2026-12-02-crab-round2.md.

The blind analysis measured 20" patches; its error was dominated by the patch size (5.8 yr) and by which point of a
patch its displacement is assigned to (5.0 yr). Here each measurement is a compact knot: a local maximum of the
difference-of-Gaussians of the 2000 image, its template centred on it, so the position it belongs to is the knot.

Pipeline (re-uses crab_blind_age.py read-only: its frame, Gaia-star registrations, resampling and sub-pixel refine):
  1. The 2024 WFC3 mosaic on the common 0.1" frame, smoothed to the 2000 images' resolution, with the WFC3 pixel scale
     taken from the CD determinant (the frozen blind code used |CD1_1|; see crab_blind_age.py SCALE_FROM_DET).
  2. Each 2000 WFPC2 pointing on the frame; knots = local maxima of DoG(sigma 0.15", 0.5") of the 2" high-passed
     image, with signal-to-noise >= SNR_MIN (MAD of the DoG), 0.9" apart, away from masked Gaia stars and edges.
  3. Matching prior (the only prior): each knot's 2024 position is searched within +-WIN" of the displacement the
     blind 20" patches measured nearby (median of the 8 nearest patch displacements within 60"; no expansion centre,
     no rate). Normalised cross-correlation of a T x T template; peak >= NCC_MIN, not on the window edge; sub-pixel
     refine; then a forward-backward check (the 2024 template found back in 2000 within 0.06").
  4. Knots seen in two overlapping 2000 pointings: the higher-correlation one is kept.
Output: <work>/knots_T<T>.json (rows in the blind format: X, Y at t1, dx, dy, formal ex, ey, t1, t2, ncc, snr).

Usage: python -I tools/paper/crab_round2_knots.py --work DIR --blindwork DIR --hst2024 DIR --gaia CSV [--T 17] [--procs 8]
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import crab_blind_age as cb  # noqa: E402

SNR_MIN = 5.0          # detection floor; the analysis cuts at higher thresholds (variants)
WIN = 1.0              # search half-width around the patch-field prediction (arcsec)
NCC_MIN = 0.5          # stored floor; the analysis cuts higher
FB_TOL = 0.06          # forward-backward tolerance (arcsec)


def true_pix(reg):
    from astropy.io import fits
    h = fits.open(reg["file"]); k = 1 if len(h) > 1 else 0; hd = h[k].header
    if "CD1_2" in hd:
        return math.sqrt(abs(hd["CD1_1"] * hd["CD2_2"] - hd["CD1_2"] * hd["CD2_1"])) * 3600
    return abs(hd["CD1_1"]) * 3600


def mosaic2024(REG, keys, sig2000, gaia_csv, out):
    if Path(out).exists():
        z = np.load(out); return dict(box=tuple(int(v) for v in z["box"]), hp=z["hp"], ok=z["ok"], epoch=z["epoch"], mask=z["mask"])
    parts = []
    for k in keys:
        r = dict(REG[k]); r["pix_arcsec"] = true_pix(r)          # the corrected WFC3 scale (smoothing only)
        parts.append((cb.on_frame(r, smooth_to=sig2000), r["epoch"]))
    i0 = min(p[0][0][0] for p in parts); i1 = max(p[0][0][1] for p in parts)
    j0 = min(p[0][0][2] for p in parts); j1 = max(p[0][0][3] for p in parts)
    acc = np.zeros((j1 - j0, i1 - i0)); cnt = np.zeros_like(acc); ep = np.zeros_like(acc)
    for (box, V, ok), e in parts:
        sl = (slice(box[2] - j0, box[3] - j0), slice(box[0] - i0, box[1] - i0))
        acc[sl] += np.where(ok, V, 0); cnt[sl] += ok; ep[sl] += np.where(ok, e, 0)
    ok = cnt > 0; V = np.where(ok, acc / np.maximum(cnt, 1), 0); E = np.where(ok, ep / np.maximum(cnt, 1), 0)
    box = (i0, i1, j0, j1)
    M = dict(box=box, hp=cb.hpass(V, ok), ok=ok, epoch=E.astype(np.float32),
             mask=cb.star_mask_frame(gaia_csv, [float(np.mean([REG[k]["epoch"] for k in keys])), 2000.2], box))
    np.savez_compressed(out, box=np.array(box), hp=M["hp"], ok=M["ok"], epoch=M["epoch"], mask=M["mask"])
    return M


def patch_field(rows):
    from scipy.spatial import cKDTree
    P = np.array([[r["X"], r["Y"]] for r in rows]); D = np.array([[r["dx"], r["dy"]] for r in rows])
    t = cKDTree(P)
    def pred(x, y):
        d, i = t.query([x, y], k=8)
        i = i[d < 60.0]
        if len(i) < 3: return None
        return np.median(D[i], 0)
    return pred


def detect(hp, ok, mask):
    from scipy import ndimage as nd
    good = ok & ~mask
    dog = nd.gaussian_filter(hp, 1.5) - nd.gaussian_filter(hp, 5.0)
    z = dog[good]; mad = 1.4826 * np.median(np.abs(z - np.median(z)))
    pk = (dog == nd.maximum_filter(dog, size=9)) & (dog > SNR_MIN * mad) & nd.binary_erosion(good, iterations=20)
    jj, ii = np.nonzero(pk)
    # sub-pixel peak: parabola through the DoG's 3 x 3
    out = []
    for j, i in zip(jj, ii):
        c = dog[j - 1:j + 2, i - 1:i + 2]
        den_x = c[1, 0] - 2 * c[1, 1] + c[1, 2]; den_y = c[0, 1] - 2 * c[1, 1] + c[2, 1]
        ox = 0.5 * (c[1, 0] - c[1, 2]) / den_x if den_x < 0 else 0.0
        oy = 0.5 * (c[0, 1] - c[2, 1]) / den_y if den_y < 0 else 0.0
        out.append((i + float(np.clip(ox, -0.5, 0.5)), j + float(np.clip(oy, -0.5, 0.5)), float(dog[j, i] / mad)))
    return out


def match_one(A, B, ic, jc, d0, T):
    """Knot template (T x T, centred on frame pixel ic, jc of A) found in B near frame displacement d0 (arcsec).
    Returns (dx, dy, ex, ey, ncc) in arcsec, or None."""
    h = T // 2; K = int(round(WIN / cb.PIX))
    i0, i1, j0, j1 = A["box"]; I0, I1, J0, J1 = B["box"]
    ia, ja = int(round(ic)), int(round(jc))
    a_sl = (slice(ja - h - j0, ja + h + 1 - j0), slice(ia - h - i0, ia + h + 1 - i0))
    ta, ma = A["hp"][a_sl], A["ok"][a_sl] & ~A["mask"][a_sl]
    if ta.shape != (T, T) or ma.mean() < 0.95 or np.abs(ta[ma]).std() <= 0: return None
    ci = ia + int(round(d0[0] / cb.PIX)); cj = ja + int(round(d0[1] / cb.PIX))
    wj0, wi0 = cj - h - K - J0, ci - h - K - I0
    if wj0 < 0 or wi0 < 0 or wj0 + T + 2 * K > J1 - J0 or wi0 + T + 2 * K > I1 - I0: return None
    b_sl = (slice(wj0, wj0 + T + 2 * K), slice(wi0, wi0 + T + 2 * K))
    wb, mb = B["hp"][b_sl], B["ok"][b_sl] & ~B["mask"][b_sl]
    if mb.mean() < 0.95: return None
    c = cb.ncc_fft(ta, ma, wb, mb)
    jy, jx = np.unravel_index(np.nanargmax(c), c.shape); cpk = float(c[jy, jx])
    if cpk < NCC_MIN or jx in (0, c.shape[1] - 1) or jy in (0, c.shape[0] - 1): return None
    k = 4; oy, ox = wj0 + jy, wi0 + jx
    cr_sl = (slice(oy - k, oy + T + k), slice(ox - k, ox + T + k))
    crop, mcrop = B["hp"][cr_sl], B["ok"][cr_sl] & ~B["mask"][cr_sl]
    if crop.shape != (T + 2 * k, T + 2 * k): return None
    p, e = cb.refine(ta, ma, crop, mcrop, k, (0.0, 0.0))
    if abs(p[0]) > 1 or abs(p[1]) > 1: return None
    # the template's top-left in B's frame pixels, minus A's
    dpx = (ox + I0 + p[0]) - (ia - h); dpy = (oy + J0 + p[1]) - (ja - h)
    return float(dpx * cb.PIX), float(dpy * cb.PIX), float(e[0] * cb.PIX), float(e[1] * cb.PIX), cpk


def do_pointing(args):
    key, reg, mos_path, gaia_csv, patch_rows, T = args
    z = np.load(mos_path); B = dict(box=tuple(int(v) for v in z["box"]), hp=z["hp"], ok=z["ok"], epoch=z["epoch"], mask=z["mask"])
    box, V, ok = cb.on_frame(reg)
    A = dict(box=box, hp=cb.hpass(V, ok), ok=ok, epoch=reg["epoch"],
             mask=cb.star_mask_frame(gaia_csv, [reg["epoch"], 2024.16], box))
    pred = patch_field(patch_rows)
    PX, PY = cb.frame_std(*cb.PSR)
    rows = []
    for (x, y, snr) in detect(A["hp"], A["ok"], A["mask"]):
        ic, jc = x + box[0], y + box[2]
        X, Y = cb.frame_xy(ic, jc)
        d0 = pred(float(X), float(Y))
        if d0 is None: continue
        m = match_one(A, B, ic, jc, d0, T)
        if m is None: continue
        dx, dy, ex, ey, cpk = m
        # forward-backward: the 2024 template at the found place, searched back in 2000 near -d
        mb_ = match_one(B, A, ic + dx / cb.PIX, jc + dy / cb.PIX, (-dx, -dy), T)
        if mb_ is None or math.hypot(dx + mb_[0], dy + mb_[1]) > FB_TOL: continue
        # 2024 epoch at the matched place
        I0, I1, J0, J1 = B["box"]
        jj, ii = int(round(jc + dy / cb.PIX)) - J0, int(round(ic + dx / cb.PIX)) - I0
        t2 = float(B["epoch"][jj, ii]) if 0 <= jj < J1 - J0 and 0 <= ii < I1 - I0 else 2024.16
        rows.append(dict(tag=key, t1=float(reg["epoch"]), t2=t2, X=float(X), Y=float(Y), Xg=float(X), Yg=float(Y),
                         dx=dx, dy=dy, ex=ex, ey=ey, ncc=cpk, ncc_back=float(mb_[4]), fb=float(math.hypot(dx + mb_[0], dy + mb_[1])),
                         snr=snr, rpsr=float(math.hypot(float(X) - PX, float(Y) - PY))))
    print(key, len(rows), "knots", flush=True)
    return rows


def dedupe(rows, r=0.3):
    from scipy.spatial import cKDTree
    if not rows: return rows
    P = np.array([[q["X"], q["Y"]] for q in rows]); order = np.argsort([-q["ncc"] for q in rows])
    t = cKDTree(P); taken = np.zeros(len(rows), bool); keep = []
    for i in order:
        if taken[i]: continue
        nb = t.query_ball_point(P[i], r); taken[nb] = True; keep.append(rows[i])
    return keep


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", required=True); ap.add_argument("--blindwork", required=True)
    ap.add_argument("--gaia", required=True); ap.add_argument("--T", type=int, default=17); ap.add_argument("--procs", type=int, default=8)
    a = ap.parse_args()
    work = Path(a.work); work.mkdir(parents=True, exist_ok=True)
    REG = json.loads((Path(a.blindwork) / "registrations.json").read_text())
    usable = {k: r for k, r in REG.items() if r["n"] >= 8 and r["rms_arcsec"] <= 0.05}
    w2000 = sorted(k for k in usable if "wfpc2" in k and "_wf_drz" in k); w2024 = sorted(k for k in usable if k.startswith("if85"))
    sig2000 = float(np.median([usable[k]["star_sigma_px"] * usable[k]["pix_arcsec"] for k in w2000]))
    mos = work / "mosaic2024_r2.npz"
    mosaic2024(usable, w2024, sig2000, a.gaia, mos)
    prow = json.loads((Path(a.blindwork) / "patch_rows_unblinded.json").read_text())["20.0"]
    jobs = [(k, usable[k], str(mos), a.gaia, prow, a.T) for k in w2000]
    from multiprocessing import Pool
    with Pool(min(a.procs, len(jobs))) as pool:
        res = pool.map(do_pointing, jobs)
    rows = [r for rr in res for r in rr]
    kept = dedupe(rows)
    (work / f"knots_T{a.T}.json").write_text(json.dumps(dict(T=a.T, n_raw=len(rows), rows=kept, sig2000=sig2000,
                                                               prior="median of the 8 nearest blind 20-arcsec patch displacements within 60 arcsec, +-%.1f arcsec window" % WIN)))
    print("knots", len(rows), "->", len(kept), "after de-duplication")


if __name__ == "__main__":
    main()
