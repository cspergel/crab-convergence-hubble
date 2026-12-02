"""Social figure: how well the rewound 2022 Crab map matches Hubble's 2000 image, against how far it is rewound.

The statistic is exactly crab_epoch_reimaging.run()'s whole-image check (results.json whole_image): Pearson r between
hpass(model, ~stars) and hpass(Hubble mosaic, v), v = Hubble coverage eroded by 12 px with field stars masked, i.e.
observed, star-masked pixels at SITELLE's 0.94". The model is the 2022 SITELLE fit through the F673N curve
(Model.weights), propagated back t years at the adopted rate e = 1 / (2022.98 - 1105.5) about the pulsar's birthplace
(Model.image with epoch 2022.98 - t): every position shrinks by s = 1 - t e about that centre. t = 22.63 yr is Hubble's
mean epoch (2000.35), where r is the archived 0.945; t = 0 is the unmoved map (0.181).

Other convergence dates correspond to different shrink factors at Hubble's epoch. Each is marked at the equivalent
rewind t_eq = 22.63 yr x e(t_conv) / e(1105.5): the blind result 1099.6 CE (docs/research/2026-12-01-crab-blind-age-
protocol.md), Nugent 1998 (1130), and this image's own whole-image peak (e = 1.1153e-3 /yr, ~1126). The archived grid
(whole_image.grid, e = 1.05e-3 .. 1.14e-3, convergence ~1070 .. ~1146) gives r 0.938 .. 0.947: the peak is broad. The
filament patterns align best after roughly 2.5% rescaling; the image match does not pin the rate precisely.

    python -I tools/paper/fig_rewind_curve.py --run <crab_epoch_reimaging work dir> --model <crab2022 model dir>
                                             --svo <dir with HST_WFPC2-WF.F673N.xml>
Writes results/rewind_curve.png (1080 x 1080), rewind_curve_wide.png (1920 x 1080) and
rewind_curve.json.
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
OUT = ROOT / "results"
T_BLIND = 1099.6
BG, INK, DIM, FAINT = "#050507", "#f3ede2", "#aaa298", "#4a463f"
GOLD, EMBER, TEAL, ROSE = "#f6b84e", "#e8612a", "#7fd1c7", "#e58fb6"
TITLE = "The Crab grew ~2.5% between 2000 and 2022: shrink the 2022 map back and its filaments line up with Hubble's"


def half_height(ts, rs, base):
    """Where the curve crosses halfway between the unmoved value and its peak (linear interpolation)."""
    ts, rs = np.asarray(ts), np.asarray(rs); i = int(np.argmax(rs)); h = 0.5 * (rs[i] + base)
    lo = np.interp(h, rs[: i + 1], ts[: i + 1])
    hi = np.interp(h, rs[i:][::-1], ts[i:][::-1])
    return dict(level=float(h), t=[float(lo), float(hi)], full_width_yr=float(hi - lo))


def compute(a):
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
    e = 1 / (cer.T22 - cer.T_MARTIN)

    def score(t):
        Mp = cer.hpass(model.image(fw, ft, e, cer.T22 - t, birth), ~stars); x_, y_ = Mp[v], Hp[v]
        x_ = x_ - x_.mean(); y_ = y_ - y_.mean()
        return float(x_ @ y_ / np.sqrt((x_ @ x_) * (y_ @ y_)))
    t_h = cer.T22 - tm
    ts = sorted(set(np.round(np.arange(0, 45.01, 1.0), 3).tolist() + [round(t_h, 4)] + np.round(np.arange(18, 28.01, 0.25), 3).tolist()))
    rs = [score(t) for t in ts]
    teq = lambda tc: t_h * (1 / (cer.T22 - tc)) / e
    wi = R["whole_image"]
    marks = {"adopted (Martin et al. 2025), 1105.5": dict(t_conv=cer.T_MARTIN, t_eq=t_h),
             "blind result, 1099.6": dict(t_conv=T_BLIND, t_eq=teq(T_BLIND)),
             "Nugent 1998, 1130": dict(t_conv=cer.T_NUGENT, t_eq=teq(cer.T_NUGENT)),
             "image peak, ~1126": dict(t_conv=cer.T22 - 1 / wi["e_peak"], t_eq=t_h * wi["e_peak"] / e)}
    for k in marks: marks[k]["r"] = score(marks[k]["t_eq"])
    grid_tc = [cer.T22 - 1 / g for g in wi["grid"]]
    grid_teq = [t_h * g / e for g in wi["grid"]]
    i = int(np.argmax(rs))
    return dict(t=ts, r=rs, t_hubble=t_h, e_adopted=e, marks=marks, archived=dict(a=wi["whole"]["a"], b=wi["whole"]["b"]),
                grid=dict(e=wi["grid"], t_conv=grid_tc, t_eq=grid_teq, r=wi["score"], r_min=min(wi["score"]), r_max=max(wi["score"])),
                curve_peak=dict(t=ts[i], r=rs[i], shrink_pct=100 * ts[i] * e),
                curve_width=dict(r_ge_0_94=[min(t for t, r in zip(ts, rs) if r >= 0.94), max(t for t, r in zip(ts, rs) if r >= 0.94)],
                                 half_height=half_height(ts, rs, rs[0])),
                growth_since_2000_pct=100 * (1 / (1 - t_h * e) - 1), tm=tm)


def draw(D, path, wide):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family": ["Segoe UI", "DejaVu Sans"], "text.color": INK, "axes.labelcolor": INK,
                         "xtick.color": DIM, "ytick.color": DIM, "axes.edgecolor": FAINT})
    serif = ["Georgia", "DejaVu Serif"]
    W, H, dpi = (1920, 1080, 160) if wide else (1080, 1080, 160)
    fig = plt.figure(figsize=(W / dpi, H / dpi), dpi=dpi, facecolor=BG)
    t, r = np.array(D["t"]), np.array(D["r"])
    th, e = D["t_hubble"], D["e_adopted"]
    fs = 12.5 if wide else 11.5
    if wide:
        fig.text(0.045, 0.925, "The Crab grew ~2.5% between 2000 and 2022:", fontsize=23, family=serif, va="center")
        fig.text(0.045, 0.855, "shrink the 2022 map back and its filaments line up with Hubble's", fontsize=23, family=serif,
                 va="center", color=GOLD)
        ax = fig.add_axes([0.075, 0.22, 0.52, 0.5], facecolor=BG)
        zx = fig.add_axes([0.675, 0.22, 0.29, 0.5], facecolor="#0c0b0e")
    else:
        for i, (s, c) in enumerate((("The Crab grew ~2.5% between 2000", INK), ("and 2022: shrink the 2022 map back", INK),
                                    ("and its filaments line up with", GOLD), ("Hubble's", GOLD))):
            fig.text(0.06, 0.945 - i * 0.052, s, fontsize=19, family=serif, va="center", color=c)
        ax = fig.add_axes([0.125, 0.275, 0.5, 0.40], facecolor=BG)
        zx = fig.add_axes([0.70, 0.275, 0.26, 0.40], facecolor="#0c0b0e")
    g0, g1 = min(D["grid"]["t_eq"]), max(D["grid"]["t_eq"])
    ra, rb = D["archived"]["a"], D["archived"]["b"]
    # main curve
    ax.axvspan(g0, g1, color=GOLD, alpha=0.18, lw=0, zorder=1)
    ax.plot(t, r, color=EMBER, lw=2.8, zorder=3)
    ax.plot([0], [rb], "o", color=INK, ms=7, zorder=4)
    ax.plot([th], [ra], "o", color=GOLD, ms=9, zorder=5, mec=BG, mew=1.2)
    ax.annotate(f"not rewound\nr = {rb:.2f}", xy=(0, rb), xytext=(2.5, rb - 0.02), fontsize=fs, color=INK, va="top")
    ax.annotate(f"rewound {th:.1f} yr\nto Hubble's date\nr = {ra:.3f}", xy=(th, ra), xytext=(0.5, 1.0), fontsize=fs, color=GOLD,
                va="top", arrowprops=dict(arrowstyle="-", color=GOLD, lw=0.9, shrinkB=6))
    ax.set_xlim(-1, 46); ax.set_ylim(0.0, 1.03)
    ax.set_xlabel("years the 2022 map is rewound\n(at the Martin et al. 2025 rate)" if not wide else
                  "years the 2022 map is rewound (at the Martin et al. 2025 rate)", fontsize=fs - 0.5, color=DIM)
    ax.set_ylabel("match to Hubble 2000 (Pearson r)", fontsize=fs - 0.5, color=DIM)
    ax.tick_params(labelsize=fs - 1.5)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    top = ax.secondary_xaxis("top", functions=(lambda x: 100 * x * e, lambda p: p / (100 * e)))
    top.set_xlabel("shrunk by (%)", fontsize=fs - 1.5, color=DIM); top.tick_params(labelsize=fs - 2.5)
    ax.grid(axis="y", color=FAINT, lw=0.5, alpha=0.6)
    # the peak, close up
    x0, x1 = 20.5, 25.5
    m = (t >= x0 - 0.3) & (t <= x1 + 0.3)
    zx.axvspan(g0, g1, color=GOLD, alpha=0.18, lw=0)
    zx.plot(t[m], r[m], color=EMBER, lw=2.4)
    zx.set_xlim(x0, x1); zx.set_ylim(0.915, 0.952)
    cols = [("adopted", GOLD, "Martin+ 2025: 1105.5"), ("blind", TEAL, "blinded fit: 1099.6"), ("Nugent", ROSE, "Nugent 1998: 1130"),
            ("image", INK, "image peak ~1126")]
    for key, c, lab in cols:
        mk = next(v for k, v in D["marks"].items() if k.startswith(key))
        zx.plot([mk["t_eq"]], [mk["r"]], "o", color=c, ms=7, mec=BG, mew=1.1, zorder=4)
    for i, (key, c, lab) in enumerate(cols):
        mk = next(v for k, v in D["marks"].items() if k.startswith(key))
        yy = 0.27 - i * 0.068
        zx.text(0.25, yy, "●", transform=zx.transAxes, color=c, fontsize=fs - 1, va="center")
        zx.text(0.31, yy, f"{lab} CE  r {mk['r']:.3f}" if wide else f"{lab}", transform=zx.transAxes, color=DIM,
                fontsize=fs - 2.5, va="center")
    zx.set_title("the peak, close up", fontsize=fs, color=INK, loc="left")
    zx.set_xlabel("years rewound", fontsize=fs - 1, color=DIM)
    zx.tick_params(labelsize=fs - 2.5)
    zx.set_xticks([21, 22, 23, 24, 25])
    for sp in zx.spines.values(): sp.set_color(FAINT)
    zx.text(0.5, 0.97, f"shaded: start dates\n{min(D['grid']['t_conv']):.0f}–{max(D['grid']['t_conv']):.0f} CE, "
            f"r {D['grid']['r_min']:.3f}–{D['grid']['r_max']:.3f}", transform=zx.transAxes, ha="center", va="top",
            fontsize=fs - 3, color=GOLD, linespacing=1.3)
    if wide:
        note = (f"Every convergence date from about {min(D['grid']['t_conv']):.0f} to {max(D['grid']['t_conv']):.0f} CE gives "
                f"r {D['grid']['r_min']:.3f}–{D['grid']['r_max']:.3f}: the filaments align best after ~2.5% rescaling, but the peak does not pin the precise rate.\n"
                "Same metric as the paper: high-pass images at 0.94″, observed Hubble pixels, field stars masked. "
                "Model: 2022 CFHT SITELLE cube through Hubble's F673N filter.")
        fig.text(0.045, 0.035, note, fontsize=10.5, color=DIM, va="bottom", linespacing=1.5)
    else:
        note = (f"Every convergence date from about {min(D['grid']['t_conv']):.0f} to {max(D['grid']['t_conv']):.0f} CE gives\n"
                f"r {D['grid']['r_min']:.3f}–{D['grid']['r_max']:.3f}: the filaments align best after ~2.5%\n"
                "rescaling, but the peak does not pin the precise rate. Same metric as\n"
                "the paper: high-pass images at 0.94″, observed Hubble pixels, stars masked.")
        fig.text(0.06, 0.03, note, fontsize=10.5, color=DIM, va="bottom", linespacing=1.45)
    fig.savefig(path, facecolor=BG, dpi=dpi)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run"); ap.add_argument("--model"); ap.add_argument("--svo")
    ap.add_argument("--replot", action="store_true", help="redraw from rewind_curve.json without recomputing")
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    if a.replot:
        D = json.load(open(OUT / "rewind_curve.json"))
    else:
        D = compute(a)
        D["inputs"] = dict(run=str(a.run), model=str(Path(a.model) / "crab2022_points.npz"), script="tools/paper/fig_rewind_curve.py")
        json.dump(D, open(OUT / "rewind_curve.json", "w"), indent=1)
    draw(D, OUT / "rewind_curve.png", wide=False)
    draw(D, OUT / "rewind_curve_wide.png", wide=True)
    tt = np.array(D["t"]); rr = np.array(D["r"])
    for q in (0, 10, D["t_hubble"], 30, 45):
        print(f"t = {q:6.2f}  r = {rr[np.argmin(np.abs(tt - q))]:.4f}")
    print("peak", D["curve_peak"], "r>=0.94 for t in", D["curve_width"]["r_ge_0_94"], "half height", D["curve_width"]["half_height"])
    print({k: (round(v["t_eq"], 2), round(v["r"], 4)) for k, v in D["marks"].items()})


if __name__ == "__main__":
    main()
