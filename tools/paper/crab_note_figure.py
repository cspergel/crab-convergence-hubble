"""(The cube grid already has east to the left: dxi/dx < 0, so its images are drawn unmirrored.)
The single figure for the Crab research note (RNAAS allows one figure): our model against Hubble, then the blind result.

    python -I tools/paper/crab_note_figure.py --reimage <work dir of crab_epoch_reimaging.py> --blind <work dir of crab_blind_age.py>

Top row, from crab_epoch_reimaging.py's archived images (exploratory, not blind; the model is moved back with Martin et al.
2025's convergence date, as the app ships it):
  (a) Hubble WFPC2 [S II] F673N, 1999.8-2002.0, smoothed to SITELLE's resolution;
  (b) our 2022 SITELLE model re-imaged for the same epoch;
  (c) the two high-passed and overlaid (Hubble magenta, model green, white where they agree), with the archived
      fine-structure correlations (moved back, and left at 2022 positions).
Bottom row, the blind analysis (crab_blind_age.py, frozen db8094a, unblinded 91a4d42):
  (d) displacements 2000 -> 2024, the fit's accepted patches green, clipped and inner ones grey (counts asserted);
  (e) the convergence date and its variants beside the pulsar trace-backs and published values;
  (f) the pulsar's track run back to the expansion centre.
Writes results/crab_note_figure.{png,json}.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from crab_blind_age import PSR, frame_std  # noqa: E402
from crab_blind_age_blocks import accepted_rows  # noqa: E402
from crab_epoch_reimaging import hpass  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
FIG = ROOT / "results"
BG, FG, DIM, GRID = "#07080b", "#ece6da", "#8b8f98", "#262a33"
GREEN, GOLD, BLUE = "#5cf0a0", "#f5c26b", "#7fb4ff"
HUB, OURS = np.array([1.0, 0.35, 0.85]), np.array([0.35, 1.0, 0.55])


def label(ax, letter, title, sub=None):
    ax.text(0.02, 0.98, f"({letter})  {title}", transform=ax.transAxes, va="top", fontsize=9, color=FG, fontweight="bold")
    if sub: ax.text(0.02, 0.915, sub, transform=ax.transAxes, va="top", fontsize=7.5, color=DIM)


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from scipy import ndimage as nd
    ap = argparse.ArgumentParser(); ap.add_argument("--reimage", required=True); ap.add_argument("--blind", required=True)
    a = ap.parse_args(); rw, bw = Path(a.reimage), Path(a.blind)
    plt.rcParams.update({"font.family": "DejaVu Sans", "text.color": FG, "axes.labelcolor": FG, "xtick.color": DIM,
                         "ytick.color": DIM, "axes.edgecolor": GRID, "axes.facecolor": BG, "figure.facecolor": BG,
                         "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "axes.labelsize": 8.5, "pdf.fonttype": 42})
    fig = plt.figure(figsize=(9, 6.1), dpi=300)   # 6.5 in on the page: fonts here print at ~70%

    # ---------------- top row: model against telescope (exploratory re-imaging, archived)
    RR = json.loads((rw / "results.json").read_text()); I = np.load(rw / "images.npz")
    mos, Ma, stars, tm = I["mos"], I["Ma"], I["stars"], float(I["tm"])
    ok = np.isfinite(mos); ys, xs = np.nonzero(ok); y0, y1, x0, x1 = ys.min(), ys.max(), xs.min(), xs.max()
    v = nd.binary_erosion(ok, iterations=6)

    def stretch(img, masked=True, q=99.7):
        im = (np.where(v, np.nan_to_num(img), 0) if masked else np.nan_to_num(img))[y0:y1, x0:x1]
        lo = np.percentile(im[v[y0:y1, x0:x1]], 20); hi = np.percentile(im[v[y0:y1, x0:x1]], q)
        return np.clip(np.arcsinh(np.clip(im - lo, 0, None) / (0.08 * (hi - lo))) / np.arcsinh(1 / 0.08), 0, 1)

    def hp_n(img):
        h = hpass(img, v & ~stars)[y0:y1, x0:x1]; s = np.percentile(np.abs(h[h != 0]), 99)
        return np.clip(h / s, 0, 1)

    ext = (0, (x1 - x0) * 0.3167, 0, (y1 - y0) * 0.3167)
    w = RR["whole_image"]["whole"]
    top = [("a", stretch(mos), f"Hubble, {tm:.1f}", "WFPC2 F673N, smoothed to 0.94\""),
           ("b", stretch(Ma, masked=False), "Rebuilt from 2022 spectra", "SITELLE line emission, propagated to 2000.35")]
    for i, (L, img, t1, t2) in enumerate(top):
        ax = fig.add_axes([0.01 + i * 0.33, 0.50, 0.32, 0.46]); ax.imshow(img, origin="lower", cmap="magma", extent=ext, interpolation="lanczos")
        ax.set_axis_off(); label(ax, L, t1, t2)
    ax = fig.add_axes([0.67, 0.50, 0.32, 0.46])
    rgb = np.clip(hp_n(mos)[..., None] * HUB + hp_n(Ma)[..., None] * OURS, 0, 1) ** 0.8
    ax.imshow(rgb, origin="lower", extent=ext, interpolation="lanczos"); ax.set_axis_off()
    label(ax, "c", "Overlay", f"Hubble magenta, model green, white where they agree\nr = {w['a']:.3f} ({w['b']:.3f} if not moved back)")
    ax.plot([ext[1] * 0.06, ext[1] * 0.06 + 60], [ext[3] * 0.04] * 2, color=FG, lw=1.8)
    ax.text(ext[1] * 0.06 + 30, ext[3] * 0.065, "60\"", ha="center", color=FG, fontsize=7.5)

    # ---------------- bottom row: the blind analysis
    R = json.loads((bw / "results_unblinded.json").read_text()); E = R["expansion"]; P = E["primary"]
    _, elig, kept, rejected, inner, _ = accepted_rows(bw)
    assert len(kept) == P["n"] == 146 and len(elig) == P["n_all"] == 168, (len(kept), len(elig))
    z = np.load(bw / "mosaic2024.npz"); i0, i1, j0, j1 = tuple(z["box"]); hp = z["hp"]; okm = z["ok"]
    ax = fig.add_axes([0.01, 0.03, 0.31, 0.44])
    e2 = [(i0 - 2500) * 0.1, (i1 - 2500) * 0.1, (j0 - 2500) * 0.1, (j1 - 2500) * 0.1]
    vv = np.where(okm, hp, np.nan); s = np.nanpercentile(np.abs(vv), 99.3)
    ax.imshow(np.clip(np.nan_to_num(vv) / s, 0, 1) ** 0.8, origin="lower", extent=e2, cmap="magma", vmin=0, vmax=1, interpolation="lanczos", alpha=0.75)

    def arrows(rs, **kw):
        if rs: ax.quiver([r["X"] for r in rs], [r["Y"] for r in rs], [r["dx"] for r in rs], [r["dy"] for r in rs],
                         angles="xy", scale_units="xy", scale=1 / 5, **kw)
    arrows(inner, color=DIM, width=0.0022, alpha=0.4); arrows(rejected, color=DIM, width=0.0024, alpha=0.8)
    arrows(kept, color=GREEN, width=0.0026, alpha=0.95)
    cx, cy = P["centre"]; ax.plot(cx, cy, "+", color=GOLD, ms=11, mew=1.5)
    px, py = frame_std(*PSR); ax.plot(px, py, "o", mfc="none", mec=BLUE, ms=6.5, mew=1.1)
    ax.set_xlim(e2[1], e2[0]); ax.set_ylim(e2[2], e2[3]); ax.set_axis_off()
    label(ax, "d", "Motion 2000 → 2024 (× 5)", f"green: {len(kept)} fitted; grey: {len(rejected)} clipped, {len(inner)} inner")
    ax.text(0.02, 0.855, "gold +: centre   blue ○: pulsar", transform=ax.transAxes, va="top", fontsize=7.5, color=DIM)

    bx = fig.add_axes([0.555, 0.08, 0.17, 0.35])
    tsys = E["t_conv_sys"]; tb = R["pulsar"]["trace_back"]["r0.35_gauss_sim"]
    FA = json.loads((FIG / "crab_blind_age_followup_a_unblinded.json").read_text())
    items = [("convergence (primary)", P["t_conv"], math.hypot(P["t_conv_sd"], tsys), GREEN)]
    for k, lab in (("patch_10", "  10\" patches"), ("patch_40", "  40\" patches"), ("geometric_centre", "  geometric centres"),
                   ("equal_weights", "  equal weights"), ("reg_affine", "  affine registration")):
        items.append((lab, E["variants"][k]["t_conv"], E["variants"][k]["t_conv_sd"], "#3aa877"))
    items += [("pulsar, 2 images (failed)", tb["t_birth"], math.hypot(tb["t_birth_sd"], R["pulsar"]["t_birth_sys"]), BLUE),
              (f"pulsar, {FA['n_used']} images (passes)", FA["t_birth"], FA["t_birth_sd"], GOLD),
              ("Martin et al. 2025", 1105.5, 0.5, DIM), ("Nugent 1998", 1130, 16, DIM)]
    for k, (lab, x, e, c) in enumerate(items):
        yv = len(items) - k
        bx.errorbar([x], [yv], xerr=[e], fmt="o", color=c, ms=4, capsize=2, lw=1.1)
        bx.text(-0.02, yv, lab, va="center", ha="right", fontsize=7.5, color=c, transform=bx.get_yaxis_transform())
    bx.axvline(1054, color=GOLD, ls=":", lw=1.3); bx.text(1055, len(items) + 0.6, "SN 1054", color=GOLD, fontsize=7.5)
    bx.set_xlim(1030, 1200); bx.set_ylim(0.3, len(items) + 1.1); bx.set_yticks([]); bx.grid(axis="x", color=GRID)
    bx.set_xlabel("date (CE)", fontsize=8.5)
    bx.set_title("(e)  When the filaments met", fontsize=9, loc="left", color=FG, fontweight="bold")

    cx_ = fig.add_axes([0.785, 0.10, 0.205, 0.30])
    pv = R["pulsar"]["primary"]
    p1 = np.array([pv["p2000"]["X"], pv["p2000"]["Y"]]); p2 = np.array([pv["p2024"]["X"], pv["p2024"]["Y"]]); c = np.array(P["centre"])
    mu = (p2 - p1) / (pv["p2024"]["epoch"] - pv["p2000"]["epoch"])
    tt = np.linspace(0, tb["tau"] * 1.15, 200); tr = p2[None, :] - tt[:, None] * mu[None, :]
    cx_.plot(tr[:, 0], tr[:, 1], color=BLUE, lw=1.5, label="2 images (failed)")
    mf = np.array(FA["mu_mas_yr"]) / 1e3; P0f = np.array([FA["motion_similarity"]["X"]["pos"], FA["motion_similarity"]["Y"]["pos"]])
    ttf = np.linspace(-(2024.2 - FA["t0"]), FA["t0"] - 1000, 200); trf = P0f[None, :] - ttf[:, None] * mf[None, :]
    cx_.plot(trf[:, 0], trf[:, 1], color=GOLD, lw=1.8, label=f"{FA['n_used']} images (passes)")
    cx_.errorbar([c[0]], [c[1]], xerr=[P["centre_sd"][0]], yerr=[P["centre_sd"][1]], fmt="+", color=GOLD, ms=9, mew=1.4, capsize=2)
    cx_.plot(*p2, "o", color=BLUE, ms=4.5)
    for yr in (1054, 1400, 1800):
        q = p2 - (pv["p2024"]["epoch"] - yr) * mu; cx_.plot(*q, ".", color=FG, ms=5); cx_.text(q[0], q[1], f" {yr}", fontsize=7, color=DIM)
    cx_.set_aspect("equal"); cx_.invert_xaxis(); cx_.grid(color=GRID); cx_.set_xlabel("east (arcsec)"); cx_.set_ylabel("north (arcsec)")
    cx_.legend(loc="lower right", fontsize=6, facecolor=BG, edgecolor=GRID, labelcolor=FG)
    cx_.set_title("(f)  Pulsar track", fontsize=9, loc="left", color=FG, fontweight="bold")

    fig.savefig(FIG / "crab_note_figure.png", facecolor=BG)
    fig.savefig(FIG / "crab_note_figure.pdf", facecolor=BG)   # vector text, for the journal
    (FIG / "crab_note_figure.json").write_text(json.dumps(dict(
        source="tools/paper/crab_note_figure.py", reimage_epoch=tm, fine_structure_correlation=w,
        reimage_note="exploratory model-based re-imaging (4ad6277), not blind; model moved back with t_conv 1105.5 (Martin et al. 2025)",
        n_fitted=len(kept), n_eligible=len(elig), n_clipped=len(rejected), n_inner=len(inner),
        t_conv=P["t_conv"], t_conv_sd=P["t_conv_sd"], t_conv_sys=tsys), indent=1))
    print("wrote", FIG / "crab_note_figure.png")


if __name__ == "__main__":
    main()
