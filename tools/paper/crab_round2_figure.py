"""Plate: the Crab's blind, extended and Round 2 results side by side (Round 2 is EXTENDED, NOT BLIND).

Usage: python -I tools/paper/crab_round2_figure.py --fit round2_fit.json --knots knots_T17.json [--extended JSON] --out PNG
Writes the PNG and a JSON of every number it plots next to it.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
BLIND = ROOT / "results/crab_blind_age_results_unblinded.json"
FUA = ROOT / "results/crab_blind_age_followup_a_unblinded.json"
BG, PANEL, FG, MUTED, GRID = "#07090d", "#0c1017", "#ece6da", "#9aa0a8", "#1e2530"
C_BLIND, C_EXT, C_R2, C_LIT, C_HIST = "#57e39b", "#f0b35a", "#7fb2ff", "#a8adb5", "#f2d16b"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fit", required=True); ap.add_argument("--knots", required=True)
    ap.add_argument("--extended"); ap.add_argument("--out", required=True)
    a = ap.parse_args()
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    F = json.loads(Path(a.fit).read_text()); B = json.loads(BLIND.read_text())
    FA = json.loads(FUA.read_text()) if FUA.exists() else None
    X = json.loads(Path(a.extended).read_text()) if a.extended and Path(a.extended).exists() else None
    K = json.loads(Path(a.knots).read_text())["rows"]
    plt.rcParams.update({"font.family": "DejaVu Sans", "text.color": FG, "axes.labelcolor": FG, "xtick.color": MUTED, "ytick.color": MUTED,
                         "axes.edgecolor": GRID, "axes.facecolor": PANEL, "figure.facecolor": BG, "savefig.facecolor": BG})
    fig = plt.figure(figsize=(26, 15.5), dpi=110)
    gs = fig.add_gridspec(2, 3, left=0.04, right=0.985, top=0.885, bottom=0.07, wspace=0.62, hspace=0.32, width_ratios=[1.0, 1.05, 0.9])
    fig.text(0.04, 0.955, "The Crab, a step further: knots, an errors-in-variables fit, and what moved", fontsize=26, weight="bold")
    fig.text(0.04, 0.925, "ROUND 2 IS EXTENDED, NOT BLIND: designed after the blind results were known. The blind results (green) are unchanged and remain the headline.",
             fontsize=14, color=C_EXT)
    plotted = {}

    # ---- A: knot motions (arrows x 10) on the sky
    ax = fig.add_subplot(gs[:, 0])
    P = F["primary_selection"]
    sel = [r for r in K if r["snr"] >= P["snr"] and r["ncc"] >= P["ncc"] and r["ncc_back"] >= P["ncc"] and r["rpsr"] >= P["rpsr"]]
    Xs = np.array([[r["X"], r["Y"]] for r in sel]); D = np.array([[r["dx"], r["dy"]] for r in sel])
    sp = np.hypot(D[:, 0], D[:, 1])
    ax.scatter(-Xs[:, 0], Xs[:, 1], s=1.2, c=sp, cmap="magma", vmin=0, vmax=np.percentile(sp, 98), alpha=0.85, lw=0)
    rng = np.random.default_rng(1); pick = rng.choice(len(Xs), min(450, len(Xs)), replace=False)
    ax.quiver(-Xs[pick, 0], Xs[pick, 1], -D[pick, 0] * 5, D[pick, 1] * 5, angles="xy", scale_units="xy", scale=1, width=0.0016, color="#6ef0b0", alpha=0.8)
    c = F["knots_eiv"]["post"]; cx, cy = c["cx"]["median"], c["cy"]["median"]
    ax.plot([-cx], [cy], marker="+", ms=22, mew=2.5, color=C_HIST)
    ax.set_aspect("equal"); ax.set_xlim(190, -190); ax.set_ylim(-190, 190)
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_title(f"{len(Xs):,} compact knots, Hubble 2000 to 2024 (arrows x 5)", fontsize=15, color=FG, loc="left", pad=10)
    ax.text(0.02, 0.02, "colour: distance moved in 24 yr; + the fitted expansion centre; east left, north up", transform=ax.transAxes, fontsize=11, color=MUTED)
    ax.plot([150, 90], [-150, -150], color=FG, lw=2); ax.text(120, -145, '60"', color=FG, ha="center", fontsize=11)

    # ---- B: convergence date forest
    ax = fig.add_subplot(gs[0, 1])
    rows = []
    bp = B["expansion"]["primary"]
    rows.append(("blind: patches, linear (primary)", bp["t_conv"], bp["t_conv_sd"], B["expansion"]["t_conv_sys"], C_BLIND))
    if X:
        for lab, key in (("extended: multi-epoch fit", "t_conv"),):
            v = X.get("expansion", {}) if isinstance(X.get("expansion"), dict) else {}
            if "t_conv" in v: rows.append(("extended (first analysis)", v["t_conv"], v.get("t_conv_stat", v.get("t_conv_sd", 0)), v.get("t_conv_sys", 0), C_EXT))
    kl = F["knots_linear"]; ke = F["knots_eiv"]["post"]["t_conv"]; km = F["knots_min_scatter"]
    rows.append(("R2: knots, linear", kl["t_conv"], kl["t_conv_sd"], F["knot_t_conv_sys"], C_R2))
    rows.append(("R2: knots, errors-in-variables", ke["median"], ke["sd"], F["knot_t_conv_sys"], C_R2))
    rows.append(("R2: knots, minimum scatter", km["t_conv"], km["t_conv_sd"], 0, C_R2))
    pq = F["knot_population"]["snr_quartiles"]
    rows.append(("R2: faintest quarter of knots (S/N %.0f-%.0f)" % tuple(pq[0]["snr"]), pq[0]["t_conv"], pq[0]["t_conv_sd"], 0, "#9fc4ff"))
    rows.append(("R2: brightest quarter of knots (S/N %.0f-%.0f)" % tuple(pq[-1]["snr"]), pq[-1]["t_conv"], pq[-1]["t_conv_sd"], 0, "#9fc4ff"))
    pe = F["patches_eiv"]["post"]["t_conv"]; pm = F["patches_min_scatter"]; plin = F["patches_linear"]
    rows.append(("R2: blind patches, errors-in-variables", pe["median"], pe["sd"], 0, C_R2))
    rows.append(("R2: blind patches, minimum scatter", pm["t_conv"], pm["t_conv_sd"], 0, C_R2))
    rows.append(("Martin et al. 2025 (fit)", 1105.5, 0.5, 0, C_LIT))
    rows.append(("Martin et al. 2025 (closest approach)", 1140.5, 1.4, 0, C_LIT))
    rows.append(("Bietenholz & Nugent 2015 (Bayesian, Nugent's data)", 1091, 34, 0, C_LIT))
    rows.append(("Nugent 1998 (minimum scatter)", 1130, 16, 0, C_LIT))
    for i, (lab, t, s, sy, col) in enumerate(rows):
        y = len(rows) - i
        if sy: ax.errorbar(t, y, xerr=math.hypot(s, sy), fmt="none", ecolor=col, alpha=0.45, lw=6, capsize=0)
        ax.errorbar(t, y, xerr=s, fmt="o", color=col, ms=7, capsize=4, lw=1.8)
        plotted.setdefault("convergence", []).append(dict(label=lab, t=t, stat=s, sys=sy))
    ax.axvline(1054, color=C_HIST, ls=":", lw=1.4); ax.text(1055, len(rows) + 0.6, "SN 1054", color=C_HIST, fontsize=11)
    ax.set_xlim(1045, 1160); ax.set_ylim(0.3, len(rows) + 1.0)
    ax.set_yticks([len(rows) - i for i in range(len(rows))]); ax.set_yticklabels([r[0] for r in rows], fontsize=11.5)
    for tl, r in zip(ax.get_yticklabels(), rows): tl.set_color(r[4])
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel("convergence date (CE): thin bar statistical, wide bar with systematics", fontsize=12)
    ax.grid(axis="x", color=GRID); ax.set_title("When did the filaments start from one point?", fontsize=15, loc="left", pad=10)

    # ---- C: estimator bias (simulation)
    ax = fig.add_subplot(gs[1, 1])
    S = F["bias_simulation"]["results"]; names = [("linear", "linear (weighted)"), ("eiv", "errors-in-variables"), ("min_scatter", "minimum scatter")]
    for i, (k, lab) in enumerate(names):
        ax.errorbar(S[k]["mean_bias"], 3 - i, xerr=S[k]["sd"], fmt="s", ms=9, capsize=5, color=[C_R2, C_BLIND, "#ff7a8a"][i], lw=2)
        ax.text(ax.get_xlim()[0] if False else -0.0, 3 - i + 0.28, f"{lab}: bias {S[k]['mean_bias']:+.2f} yr, scatter {S[k]['sd']:.2f} yr", fontsize=12,
                color=[C_R2, C_BLIND, "#ff7a8a"][i], ha="center")
    ax.axvline(0, color=FG, lw=1, alpha=0.6)
    lim = max(3.0, max(abs(S[k]["mean_bias"]) + 2.5 * S[k]["sd"] for k, _ in names)); ax.set_xlim(-lim, lim); ax.set_ylim(0.3, 3.8); ax.set_yticks([])
    ax.set_xlabel("estimated minus true convergence date (yr), %d simulated knot sets" % S["linear"]["n"], fontsize=12)
    ax.set_title("Which estimator is biased? (simulated with our knots' positions and errors)", fontsize=15, loc="left", pad=10); ax.grid(axis="x", color=GRID)
    plotted["bias_simulation"] = S

    # ---- D: f_h and distance
    ax = fig.add_subplot(gs[0, 2])
    fk = F["knots_eiv"]["post"]["f_h"]; fp = F["patches_eiv"]["post"]["f_h"]
    items = [("evidence cone, optimistic bracket", 0.02, 0, C_LIT), ("evidence cone, pessimistic bracket", 0.10, 0, C_LIT),
             ("model re-imaging, patch scale (2000)", 0.02, 0.01, C_EXT),
             ("R2: knots, errors-in-variables", fk["median"], fk["sd"], C_R2), ("R2: patches, errors-in-variables", fp["median"], fp["sd"], C_R2)]
    for i, (lab, v, s, col) in enumerate(items):
        y = len(items) - i
        ax.errorbar(v, y, xerr=s if s else None, fmt="o", ms=8, capsize=4, color=col); ax.text(0.003, y + 0.3, lab + (f": {v:.3f}" + (f" +- {s:.3f}" if s else "")), fontsize=11.5, color=col)
    ax.set_xlim(0, 0.12); ax.set_ylim(0.3, len(items) + 0.9); ax.set_yticks([]); ax.grid(axis="x", color=GRID)
    ax.set_xlabel("f_h: filament speeds' scatter about one homologous flow (fraction)", fontsize=12)
    ax.set_title("How uniform is the expansion?", fontsize=15, loc="left", pad=10)
    plotted["f_h"] = items

    ax = fig.add_subplot(gs[1, 2])
    bd = B["distance"]["primary"]; dl = F["distance"]["knots_linear"]; de = F["distance"]["knots_eiv"]
    items = [("blind (patches)", bd["D_iso_pc"] / 1000, bd["D_minor_pc"] / 1000, bd["D_major_pc"] / 1000, C_BLIND),
             ("R2: knots' date, linear", dl["D_iso_pc"] / 1000, dl["D_minor_pc"] / 1000, dl["D_major_pc"] / 1000, C_R2),
             ("R2: knots' date, errors-in-variables", de["D_iso_pc"] / 1000, de["D_minor_pc"] / 1000, de["D_major_pc"] / 1000, C_R2),
             ("VLBI parallax, Lin et al. 2023", 1.90, 1.72, 2.12, C_LIT), ("Gaia EDR3, Antoniadis 2021", 2.08, 1.63, 2.86, C_LIT)]
    for i, (lab, v, lo, hi, col) in enumerate(items):
        y = len(items) - i
        ax.errorbar(v, y, xerr=[[v - min(lo, hi)], [max(lo, hi) - v]], fmt="o", ms=8, capsize=4, color=col); ax.text(1.32, y + 0.25, lab, fontsize=11.5, color=col)
    ax.set_xlim(1.3, 3.0); ax.set_ylim(0.3, len(items) + 0.9); ax.set_yticks([]); ax.grid(axis="x", color=GRID)
    ax.set_xlabel("distance (kpc); our bars: depth like the minor .. major sky axis", fontsize=12)
    ax.set_title("Expansion-parallax distance", fontsize=15, loc="left", pad=10)
    plotted["distance"] = items
    fig.text(0.04, 0.02, "Data: HST programs 8222 (WFPC2) and 17500 (WFC3/UVIS), F673N, from MAST at STScI; Gaia DR3 (ESA/Gaia/DPAC) field stars for registration only; "
             "CFHT SITELLE SN3 2022 (raw frames 22BD14, cube under 22BQ15; CADC). Scripts: tools/paper/crab_round2_*.py. Notes: docs/research/2026-12-02-crab-round2.md.",
             fontsize=10.5, color=MUTED)
    fig.savefig(a.out, dpi=110)
    Path(a.out).with_suffix(".json").write_text(json.dumps(dict(note="Round 2: EXTENDED, NOT BLIND", plotted=plotted, fit=F), indent=1, default=float))
    print("written", a.out)


if __name__ == "__main__":
    main()
