"""Resampling control for the whole-image check in crab_epoch_reimaging.py (reviewer's request).

Model.image() bins the UNMOVED model straight into native cube pixels (its e == 0 / t == T22 branch), but deposits the
PROPAGATED model bilinearly after a pixel -> sky -> moved sky -> pixel transform. Bilinear deposition at fractional
positions smooths the image slightly, which by itself could raise a correlation against Hubble's (smoothed) mosaic.
This control sends a zero-displacement model through the same transform + bilinear path and scores every variant with
exactly the whole-image statistic of crab_epoch_reimaging.run() (results.json whole_image.whole a / b):

    v  = binary_erosion(isfinite(mos), 12) & ~stars;  Hp = hpass(mos, v)
    Mp = hpass(model image, ~stars);  r = Pearson(Mp[v], Hp[v])

Variants:
  direct_unmoved      model.image(e=0)                      direct binning (archived b, 0.181)
  bilinear_unmoved    model.image(e=1e-15)                  the real code path, s = 1 - 2e-14 (displacement < 1e-11")
  bilinear_s1_exact   the bilinear branch copied with s = 1 exactly
  propagated          model.image(e = 1/(T22 - 1105.5))      archived a, 0.945
  unmoved_with_propagated_subpixel_spread   native positions + the propagated case's own sub-pixel fractions,
                      deposited bilinearly: the same smoothing kernel weights with no flow
  unmoved_with_propagated_spread_zero_mean  the same, with the mean sub-pixel shift removed (blur only)
  unmoved_half_pixel_spread                 native positions + (0.5, 0.5) px: maximal bilinear blur, no flow
  propagated_nearest_pixel                  propagated positions rounded to whole pixels: flow, no bilinear blur
It also reports how far the round trip pixel -> sky -> pixel lands from the native pixel centres (the fractional
offsets that bilinear deposition would spread).

    python -I tools/paper/crab_resampling_control.py --run <crab_epoch_reimaging work dir> --model <crab2022 model dir>
                                                    --svo <dir with HST_WFPC2-WF.F673N.xml>
Writes results/crab_resampling_control.json.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import crab_epoch_reimaging as cer  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "crab_resampling_control.json"


def bilinear_s(model, fw, ft, s, tm, centre):
    """Model.image's propagated branch, copied verbatim except that the scale factor s is given directly."""
    wgt = model.weights(fw, ft)
    c = np.asarray(centre)
    Xs = c + s * (model.X - c)
    px, py = model.S.pix(Xs[:, 0] / 3600, Xs[:, 1] / 3600)
    x0, y0 = np.floor(px).astype(int), np.floor(py).astype(int); fx, fy = px - x0, py - y0
    img = np.zeros(cer.NY * cer.NX)
    for dx_, dy_, ww in ((0, 0, (1 - fx) * (1 - fy)), (1, 0, fx * (1 - fy)), (0, 1, (1 - fx) * fy), (1, 1, fx * fy)):
        xx, yy = x0 + dx_, y0 + dy_; ok = (xx >= 0) & (xx < cer.NX) & (yy >= 0) & (yy < cer.NY)
        img += np.bincount(yy[ok] * cer.NX + xx[ok], wgt[ok] * ww[ok], minlength=cer.NY * cer.NX)
    return img.reshape(cer.NY, cer.NX), px, py


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True); ap.add_argument("--model", required=True); ap.add_argument("--svo", required=True)
    a = ap.parse_args()
    from scipy import ndimage as nd

    run = Path(a.run)
    I = np.load(run / "images.npz"); W = json.load(open(run / "whole.json")); R = json.load(open(run / "results.json"))
    mos, stars, tm = I["mos"], I["stars"], float(I["tm"])
    birth = W["pulsar"]["birth_std_arcsec"]
    S = cer.Sitelle(Path(a.model), None, run)
    model = cer.Model(Path(a.model), S)
    fw, ft = cer.filt(Path(a.svo) / "HST_WFPC2-WF.F673N.xml")

    v = nd.binary_erosion(np.isfinite(mos), iterations=12) & ~stars
    Hp = cer.hpass(mos, v)

    def score(img):
        Mp = cer.hpass(img, ~stars); x_, y_ = Mp[v], Hp[v]; x_ = x_ - x_.mean(); y_ = y_ - y_.mean()
        return float(x_ @ y_ / np.sqrt((x_ @ x_) * (y_ @ y_)))

    e_a = 1 / (cer.T22 - cer.T_MARTIN)
    imgs = {"direct_unmoved": model.image(fw, ft, 0.0, tm, birth),
            "bilinear_unmoved": model.image(fw, ft, 1e-15, tm, birth),
            "propagated": model.image(fw, ft, e_a, tm, birth)}
    imgs["bilinear_s1_exact"], px, py = bilinear_s(model, fw, ft, 1.0, tm, birth)
    # At s = 1 the round trip lands on pixel centres, so the bilinear path deposits like direct binning. The propagated
    # case lands at fractional positions; these two controls separate its bilinear smoothing from its displacement.
    _, qx, qy = bilinear_s(model, fw, ft, 1 + (tm - cer.T22) * e_a, tm, birth)
    fxp, fyp = qx - np.floor(qx), qy - np.floor(qy)              # the propagated case's sub-pixel fractions
    wgt0 = model.weights(fw, ft)

    def deposit(xp, yp):
        x0, y0 = np.floor(xp).astype(int), np.floor(yp).astype(int); fx, fy = xp - x0, yp - y0
        img = np.zeros(cer.NY * cer.NX)
        for dx_, dy_, ww in ((0, 0, (1 - fx) * (1 - fy)), (1, 0, fx * (1 - fy)), (0, 1, (1 - fx) * fy), (1, 1, fx * fy)):
            xx, yy = x0 + dx_, y0 + dy_; ok = (xx >= 0) & (xx < cer.NX) & (yy >= 0) & (yy < cer.NY)
            img += np.bincount(yy[ok] * cer.NX + xx[ok], wgt0[ok] * ww[ok], minlength=cer.NY * cer.NX)
        return img.reshape(cer.NY, cer.NX)
    imgs["unmoved_with_propagated_subpixel_spread"] = deposit(model.x + fxp, model.y + fyp)   # same kernel weights, no flow
    imgs["unmoved_with_propagated_spread_zero_mean"] = deposit(model.x + fxp - fxp.mean(), model.y + fyp - fyp.mean())
    imgs["unmoved_half_pixel_spread"] = deposit(model.x + 0.5, model.y + 0.5)                 # maximal bilinear blur
    imgs["propagated_nearest_pixel"] = deposit(np.round(qx), np.round(qy))                    # flow, no bilinear blur
    r = {k: score(im) for k, im in imgs.items()}

    # where the round trip lands relative to the native pixel (the bilinear spread at zero displacement)
    dx, dy = px - model.x, py - model.y
    frac = np.maximum(np.abs(dx), np.abs(dy))
    wgt = model.weights(fw, ft)
    diff = imgs["bilinear_s1_exact"] - imgs["direct_unmoved"]
    out = dict(
        statistic="Pearson r of hpass(model, ~stars) vs hpass(Hubble mosaic, v) over v = eroded(12) Hubble coverage & ~stars "
                  "(crab_epoch_reimaging.run score(); HPS = %.1f px)" % cer.HPS,
        r=r,
        archived=dict(a_propagated=R["whole_image"]["whole"]["a"], b_unmoved=R["whole_image"]["whole"]["b"]),
        reproduces_archive=dict(direct_unmoved=abs(r["direct_unmoved"] - R["whole_image"]["whole"]["b"]) < 1e-6,
                                propagated=abs(r["propagated"] - R["whole_image"]["whole"]["a"]) < 1e-6),
        round_trip_offset_px=dict(median_abs_dx=float(np.median(np.abs(dx))), median_abs_dy=float(np.median(np.abs(dy))),
                                  p99_max_abs=float(np.percentile(frac, 99)), max_abs=float(frac.max()),
                                  light_fraction_offset_gt_0_01px=float(wgt[frac > 0.01].sum() / wgt.sum())),
        bilinear_s1_vs_direct=dict(max_abs_pixel_diff_over_max=float(np.abs(diff).max() / imgs["direct_unmoved"].max()),
                                   total_flux_ratio=float(imgs["bilinear_s1_exact"].sum() / imgs["direct_unmoved"].sum())),
        epoch=tm, e_propagated=e_a, inputs=dict(run=str(run), model=str(Path(a.model) / "crab2022_points.npz")),
        script="tools/paper/crab_resampling_control.py",
    )
    OUT.parent.mkdir(parents=True, exist_ok=True)
    json.dump(out, open(OUT, "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
