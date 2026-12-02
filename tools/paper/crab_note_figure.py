"""The single figure for the Crab research note (RNAAS allows one figure): the blind measurement and what the
post-unblinding checks found. Light background, sized for print at 6.5 in wide (fonts >= 7 pt as printed).

    python -I tools/paper/crab_note_figure.py --blind <work dir of crab_blind_age.py> [--reimage DIR] [--robustness JSON]

--reimage is accepted for compatibility with the earlier version of this figure and is no longer used (the Hubble-vs-
model comparison and the pulsar track were dropped on Dec 2 2026). --robustness defaults to
results/crab_robustness.json (tools/paper/crab_robustness.py: POST-UNBLINDING, NOT BLIND).

  (a) the blind analysis (crab_blind_age.py, frozen db8094a, unblinded 91a4d42): displacements 2000 -> 2024 (x 5), the
      fit's accepted patches green, clipped and inner ones grey (counts asserted), the fitted expansion centre;
      east left, north up;
  (b) the convergence dates: the blinded patch fit, the post-unblinding magnification-matched patch fits and the whole-
      image warp fit (crab_extended_global.json), and published values. Thick bars: statistical; thin: statistical and
      systematic combined; published values as quoted;
  (c) the date by 45-deg position-angle sector (magnification-matched; blind values faint) against Martin et al. 2025's
      18-deg wedges, digitised from their Fig. 8;
  (d) the date against patch size, blind and magnification-matched, with the warp fit's band.
Writes results/crab_note_figure.{png,pdf,json}; the JSON carries every plotted value and a copy of
crab_robustness.json.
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

ROOT = Path(__file__).resolve().parents[2]
FIG = ROOT / "results"
INK, MUTE, FAINT, GRID = "#1d1d1f", "#5f6368", "#a7abb1", "#e3e5e8"
GREEN, BLIND, MATCH, WARP, LIT, SN = "#1b8a4b", "#1f5fae", "#8e3b9a", "#2a8a57", "#4a4f57", "#c0392b"
MARTIN = "#b07d12"
LITERATURE = [  # (label, date, quoted error); sources as in crab_vs_literature.py
    ("Martin et al. 2025", 1105.5, 0.5, "Martin et al. 2025, MNRAS 544, 1 (arXiv:2502.19632): fit, CFHT 2007-2019"),
    ("Bietenholz & Nugent 2015", 1091.0, 34.0, "Bietenholz & Nugent 2015, MNRAS 454, 2416: re-analysis of Nugent's data"),
    ("Nugent 1998", 1130.0, 16.0, "Nugent 1998, PASP 110, 831"),
    ("Wyckoff & Murray 1977", 1120.0, 7.0, "Wyckoff & Murray 1977, MNRAS 180, 717 (via Martin+2025 Table 5)"),
    ("Trimble 1968", 1140.0, 15.0, "Trimble 1968, AJ 73, 535 (error via Martin+2025)")]


def title(ax, letter, text):
    ax.set_title(f"({letter}) {text}", loc="left", fontsize=8, color=INK, fontweight="bold", pad=3)


def tidy(ax):
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    for s in ("left", "bottom"): ax.spines[s].set_color(MUTE); ax.spines[s].set_linewidth(0.6)
    ax.tick_params(length=2.5, width=0.6, color=MUTE, labelcolor=INK)


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ap = argparse.ArgumentParser()
    ap.add_argument("--reimage", default=None, help="unused (kept for compatibility)")
    ap.add_argument("--blind", required=True); ap.add_argument("--robustness", default=str(FIG / "crab_robustness.json"))
    a = ap.parse_args(); bw = Path(a.blind)
    RB = json.loads(Path(a.robustness).read_text())
    G = json.loads((FIG / "crab_extended_global.json").read_text())["primary"]
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7.5, "text.color": INK, "axes.labelcolor": INK,
                         "axes.labelsize": 7.5, "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
                         "axes.facecolor": "white", "figure.facecolor": "white", "pdf.fonttype": 42, "ps.fonttype": 42})
    fig = plt.figure(figsize=(6.5, 5.6), dpi=300)

    # ---------------- (a) the blind measurement
    R = json.loads((bw / "results_unblinded.json").read_text()); E = R["expansion"]; P = E["primary"]
    _, elig, kept, rejected, inner, _ = accepted_rows(bw)
    assert len(kept) == P["n"] == 146 and len(elig) == P["n_all"] == 168, (len(kept), len(elig))
    z = np.load(bw / "mosaic2024.npz"); i0, i1, j0, j1 = tuple(int(v) for v in z["box"]); hp = z["hp"]; okm = z["ok"]
    ax = fig.add_axes([0.005, 0.50, 0.43, 0.455])
    e2 = [(i0 - 2500) * 0.1, (i1 - 2500) * 0.1, (j0 - 2500) * 0.1, (j1 - 2500) * 0.1]
    vv = np.where(okm, hp, np.nan); s = np.nanpercentile(np.abs(vv), 99.3)
    ax.imshow(np.clip(np.nan_to_num(vv) / s, 0, 1) ** 0.8, origin="lower", extent=e2, cmap="Greys", vmin=0, vmax=1.25,
              interpolation="lanczos")

    def arrows(rs, **kw):
        if rs: ax.quiver([r["X"] for r in rs], [r["Y"] for r in rs], [r["dx"] for r in rs], [r["dy"] for r in rs],
                         angles="xy", scale_units="xy", scale=1 / 5, **kw)
    arrows(inner, color="#8a8f96", width=0.0035, alpha=0.6, headwidth=3.5, headlength=4)
    arrows(rejected, color="#6b7078", width=0.0038, alpha=0.9, headwidth=3.5, headlength=4)
    arrows(kept, color=GREEN, width=0.0040, alpha=1.0, headwidth=3.5, headlength=4)
    cx, cy = P["centre"]; ax.plot(cx, cy, "+", color=SN, ms=9, mew=1.4, zorder=5)
    px, py = frame_std(*PSR); ax.plot(px, py, "o", mfc="none", mec=BLIND, ms=5.5, mew=1.0, zorder=5)
    allx = [r["X"] for r in elig + inner]; ally = [r["Y"] for r in elig + inner]
    xl = (max(allx) + 22, min(allx) - 22); yl = (min(ally) - 22, max(ally) + 30)        # east left: x decreasing
    ax.set_xlim(*xl); ax.set_ylim(*yl); ax.set_aspect("equal"); ax.set_axis_off()
    ax.set_title("(a) Filament motion 2000 → 2024 (× 5)", loc="left", fontsize=8, color=INK, fontweight="bold", pad=3)
    ax.text(0.01, 0.995, f"green: {len(kept)} fitted patches; grey: {len(rejected)} clipped, {len(inner)} within 40″ of the pulsar\n"
            "red +: expansion centre    blue ○: pulsar", transform=ax.transAxes, va="top", ha="left", fontsize=7, color=INK,
            bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none", alpha=0.8))
    # scale bar and compass (east is left)
    sx0 = xl[0] - 8; sy0 = yl[0] + 10
    ax.plot([sx0, sx0 - 60], [sy0, sy0], color=INK, lw=1.4); ax.text(sx0 - 30, sy0 + 4, "60″", ha="center", va="bottom", fontsize=7)
    qx, qy = xl[1] + 16, yl[0] + 8
    ax.annotate("", xy=(qx, qy + 28), xytext=(qx, qy), arrowprops=dict(arrowstyle="-|>", color=INK, lw=0.8))
    ax.annotate("", xy=(qx + 28, qy), xytext=(qx, qy), arrowprops=dict(arrowstyle="-|>", color=INK, lw=0.8))
    ax.text(qx, qy + 31, "N", ha="center", va="bottom", fontsize=7); ax.text(qx + 31, qy, "E", ha="right", va="center", fontsize=7)

    # ---------------- (b) the dates
    bx = fig.add_axes([0.66, 0.535, 0.325, 0.42]); tidy(bx)
    tsys = E["t_conv_sys"]
    MM = RB["magnification_matched"]["results"]["real_prewarp"]
    items = [  # label, value, stat, total (None: one bar), colour, group
        ("blinded patch fit, 20″", P["t_conv"], P["t_conv_sd"], math.hypot(P["t_conv_sd"], tsys), BLIND, "blind"),
        ("magnification-matched, 20″", MM["20.0"]["weighted"]["t_conv"], MM["20.0"]["weighted"]["sd"], None, MATCH, "after"),
        ("    same, 10″ patches", MM["10.0"]["weighted"]["t_conv"], MM["10.0"]["weighted"]["sd"], None, MATCH, "after"),
        ("    same, 40″ (unstable)", MM["40.0"]["weighted"]["t_conv"], MM["40.0"]["weighted"]["sd"], None, MATCH, "after"),
        ("whole-image warp fit", G["t_conv"], G["t_conv_sd"], G["t_conv_err"], WARP, "after")]
    items += [(lab, d, None, e, LIT, "lit") for lab, d, e, _ in LITERATURE]
    n = len(items); ys = {}
    gap = {"blind": 0.0, "after": 0.6, "lit": 1.2}
    for k, (lab, x, st, tot, c, grp) in enumerate(items):
        yv = n - k - gap[grp] + 1.2; ys[lab] = yv
        if tot is not None: bx.errorbar([x], [yv], xerr=[tot], fmt="none", ecolor=c, elinewidth=0.8, capsize=1.8, capthick=0.8)
        if st is not None: bx.errorbar([x], [yv], xerr=[st], fmt="none", ecolor=c, elinewidth=2.4, capsize=0)
        bx.plot([x], [yv], "o" if grp != "lit" else "s", ms=3.6 if grp != "lit" else 3.0, color=c,
                mfc=c if (grp != "lit" and "unstable" not in lab) else "white", mew=0.9, zorder=4)
        bx.text(-0.03, yv, lab, va="center", ha="right", fontsize=7, color=c, transform=bx.get_yaxis_transform())
    yb = ys["blinded patch fit, 20″"]; ya = ys["magnification-matched, 20″"]; yw = ys["whole-image warp fit"]; yl_ = ys[LITERATURE[0][0]]
    for y_, t_ in ((yb + 0.62, "blind"), (ya + 0.62, "after unblinding"), (yl_ + 0.62, "published")):
        bx.text(-0.03, y_, t_, va="center", ha="right", fontsize=7, color=MUTE, style="italic", transform=bx.get_yaxis_transform())
    bx.axvspan(G["t_conv"] - G["t_conv_err"], G["t_conv"] + G["t_conv_err"], color=WARP, alpha=0.08, lw=0, zorder=0)
    bx.axvline(1054, color=SN, ls=":", lw=1.1); bx.text(1056, yb + 0.55, "SN 1054", color=SN, fontsize=7, va="center")
    bx.set_xlim(1040, 1170); bx.set_xticks([1050, 1100, 1150]); bx.set_ylim(0.2, yb + 1.1); bx.set_yticks([])
    bx.spines["left"].set_visible(False); bx.grid(axis="x", color=GRID, lw=0.5); bx.set_axisbelow(True)
    bx.set_xlabel("convergence date (CE)")
    bx.text(1169, yl_ + 0.98,"thick: statistical\nthin: stat. ⊕ syst.\npublished: as quoted", ha="right",
            va="center", fontsize=7, color=MUTE, linespacing=1.15)
    fig.text(0.455, 0.958, "(b) Filament convergence dates", ha="left", va="bottom", fontsize=8, color=INK, fontweight="bold")

    # ---------------- (c) position-angle sectors
    S = RB["sectors"]
    FC = json.loads((FIG / "crab_final_checks.json").read_text())["matched_sector_centre_sensitivity"]
    cx_ = fig.add_axes([0.085, 0.10, 0.455, 0.32]); tidy(cx_)
    mw = S["martin2025"]["wedges"]; pa_m = np.array([w["pa_deg"] for w in mw]); t_m = np.array([w["t_conv"] for w in mw])
    o = np.argsort(pa_m); pa_m, t_m = pa_m[o], t_m[o]
    cx_.plot(np.r_[pa_m, 360], np.r_[t_m, t_m[0]], "-", color=MARTIN, lw=0.9, zorder=1)
    cx_.plot(pa_m, t_m, "o", ms=2.4, color=MARTIN, zorder=2)
    cx_.plot([], [], "-o", ms=2.4, lw=0.9, color=MARTIN, label="Martin et al. 2025, 18° wedges (digitised)")
    for key, col, mk, dx, lab, al in (("primary_centre", BLIND, "o", -5, "blinded patch fit", 0.35),
                                      ("magnification_matched_20", MATCH, "s", 5, "magnification-matched", 1.0)):
        sec = S[key]["pa_sectors"]
        cx_.errorbar(np.array([x["pa_centre_deg"] for x in sec]) + dx, [x["t_conv"] for x in sec], yerr=[x["sd"] for x in sec],
                     fmt=mk, ms=3.4 if mk == "o" else 3.2, color=col, mfc=col, mew=0.8, elinewidth=0.9, capsize=0, alpha=al,
                     zorder=4 if al == 1 else 3, label=lab + ", 45° sectors" + ("" if al < 1 else
                     f"; r = {FC['own_centre']['correlation_with_martin']:.2f} with Martin\n(r = "
                     f"{FC['martin_centre']['correlation_with_martin']:.2f} if sectors are taken about Martin et al.'s centre)"))
    cx_.axvspan(67.5, 112.5, color=GRID, alpha=0.5, lw=0, zorder=0); cx_.axvspan(247.5, 292.5, color=GRID, alpha=0.5, lw=0, zorder=0)
    cx_.text(90, 1072.5, "E bay", ha="center", fontsize=7, color=MUTE); cx_.text(270, 1072.5, "W bay", ha="center", fontsize=7, color=MUTE)
    cx_.set_xlim(-22, 382); cx_.set_xticks(range(0, 361, 45))
    cx_.set_xticklabels(["N", "45", "E", "135", "S", "225", "W", "315", "N"])
    cx_.set_ylim(1068, 1156); cx_.set_xlabel("position angle about the expansion centre (°, east of north)")
    cx_.set_ylabel("convergence date (CE)")
    cx_.legend(loc="upper left", frameon=False, handlelength=1.5, borderaxespad=0.1, ncol=1, labelspacing=0.3)
    title(cx_, "c", "Date by position angle")

    # ---------------- (d) patch size
    dx_ = fig.add_axes([0.66, 0.10, 0.325, 0.32]); tidy(dx_)
    Z = RB["size_extrapolation"]["by_size"]; sizes = np.array([10.0, 20.0, 40.0])
    tb = [Z[f"{s}"]["weighted"]["t_conv"] for s in sizes]; sb = [Z[f"{s}"]["weighted"]["sd"] for s in sizes]
    tm = [MM[f"{s}"]["weighted"]["t_conv"] for s in sizes]; sm = [MM[f"{s}"]["weighted"]["sd"] for s in sizes]
    dx_.axhspan(G["t_conv"] - G["t_conv_err"], G["t_conv"] + G["t_conv_err"], color=WARP, alpha=0.13, lw=0, zorder=0)
    dx_.axhline(G["t_conv"], color=WARP, lw=0.8, zorder=0)
    dx_.text(44, G["t_conv"] + G["t_conv_err"] + 0.6, "whole-image warp fit", color=WARP, ha="right", va="bottom", fontsize=7)
    dx_.errorbar(sizes - 0.8, tb, yerr=sb, fmt="o-", ms=3.6, lw=0.6, color=BLIND, elinewidth=0.9, capsize=0, label="blinded patch fit")
    dx_.errorbar(sizes + 0.8, tm, yerr=sm, fmt="s-", ms=3.4, lw=0.6, color=MATCH, elinewidth=0.9, capsize=0, label="magnification-matched")
    dx_.plot([sizes[-1] + 0.8], [tm[-1]], "s", ms=3.4, color=MATCH, mfc="white", mew=0.9, zorder=5)   # 40″: unstable final iterate (open)
    dx_.set_xlim(4, 46); dx_.set_xticks([10, 20, 40]); dx_.set_ylim(1078, 1118)
    dx_.set_xlabel("patch size (arcsec)"); dx_.set_ylabel("convergence date (CE)")
    dx_.legend(loc="lower left", frameon=False, handlelength=1.6, borderaxespad=0.1, labelspacing=0.3)
    dx_.text(0.02, 0.985, "statistical errors", transform=dx_.transAxes, ha="left", va="top", fontsize=7, color=MUTE)
    title(dx_, "d", "Date against patch size")

    fig.text(0.995, 0.004, "(b)–(d): blind values, and checks made after unblinding (not blind)", ha="right", va="bottom",
             fontsize=7, color=MUTE, style="italic")
    fig.savefig(FIG / "crab_note_figure.png", facecolor="white")
    fig.savefig(FIG / "crab_note_figure.pdf", facecolor="white")   # vector text, for the journal
    (FIG / "crab_note_figure.json").write_text(json.dumps(dict(
        source="tools/paper/crab_note_figure.py",
        panels=dict(
            a="Blind analysis: patch displacements 2000 -> 2024 (x 5); fitted (green), clipped and inner (grey); fitted centre; east left, north up.",
            b="Convergence dates. Thick bars statistical, thin bars statistical and systematic combined; published values with their quoted errors.",
            c="Date by 45-deg PA sector (centre fixed), magnification-matched and blind, against Martin et al. 2025's wedges DIGITISED from their Fig. 8 (no table published).",
            d="Date against patch size, blind and magnification-matched, with the whole-image warp fit (stat and syst) band."),
        blind=dict(label="blinded patch fit (frozen db8094a, unblinded 91a4d42)", n_fitted=len(kept), n_eligible=len(elig),
                   n_clipped=len(rejected), n_inner=len(inner), t_conv=P["t_conv"], t_conv_sd=P["t_conv_sd"], t_conv_sys=tsys,
                   t_conv_total=math.hypot(P["t_conv_sd"], tsys), centre=P["centre"],
                   by_size={k: dict(t_conv=v["weighted"]["t_conv"], sd=v["weighted"]["sd"], n=v["weighted"]["n"]) for k, v in Z.items()}),
        after_unblinding=dict(
            label="POST-UNBLINDING, NOT BLIND",
            magnification_matched={k: dict(t_conv=v["weighted"]["t_conv"], sd_stat=v["weighted"]["sd"], n=v["weighted"]["n"],
                                           n_all=v["weighted"]["n_all"]) for k, v in MM.items()},
            paired_shift_from_blind=RB["magnification_matched"]["paired_with_frozen"],
            final_checks="results/crab_final_checks.json (sector centre sensitivity; pointing bootstrap of the paired shift)",
            warp_fit=dict(t_conv=G["t_conv"], sd_stat=G["t_conv_sd"], sys=G["t_conv_sys"], total=G["t_conv_err"],
                          source="results/crab_extended_global.json")),
        sectors=dict(blind=S["primary_centre"]["pa_sectors"], magnification_matched=S["magnification_matched_20"]["pa_sectors"],
                     martin2025_wedges=S["martin2025"]["wedges"],
                     martin2025_note=("DIGITISED from Martin et al. 2025 Fig. 8 (arXiv:2502.19632v1); the paper publishes no "
                                      "table of wedge dates. " + S["martin2025"]["source"])),
        literature=[dict(label=l, t_conv=d, err_quoted=e, source=src) for l, d, e, src in LITERATURE],
        robustness=RB), indent=1))
    print("wrote", FIG / "crab_note_figure.png")


if __name__ == "__main__":
    main()
