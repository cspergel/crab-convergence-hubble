"""Paper plate for the blind Crab dating measurement: convergence date and the pulsar's epoch of closest approach (docs/research/2026-12-01-crab-blind-age-protocol.md).

    python -I tools/paper/crab_blind_age_figure.py --work <work dir of crab_blind_age.py, after unblinding>
        --hst2024 <dir of if850N040_drc.fits> --hst2000 <dir of hst_08222_0N_wfpc2_f673n_wf_drz.fits>

Reads results_unblinded.json and patch_rows_unblinded.json (made by the frozen code with CRAB_UNBLIND=1) and writes
results/crab_blind_age.{png,json}. Comparison values (1054, Martin et al. 2025, Nugent 1998, our
model-based re-imaging, Gaia's pulsar motion, 2.0 kpc) appear only here, after unblinding.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from crab_blind_age import PSR, frame_std, open_hst, frame_to_pix  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
OUT_PNG = ROOT / "results" / "crab_blind_age.png"
OUT_JSON = ROOT / "results" / "crab_blind_age.json"
BG, FG, DIM, GRID = "#07080b", "#ece6da", "#8b8f98", "#262a33"
GREEN, MAG, GOLD, BLUE, RED = "#5cf0a0", "#ff5fd2", "#f5c26b", "#7fb4ff", "#ff7a6b"


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from astropy.wcs import WCS
    ap = argparse.ArgumentParser(); ap.add_argument("--work", required=True); ap.add_argument("--hst2024", required=True)
    ap.add_argument("--hst2000", required=True); ap.add_argument("--followup_a", default=None, help="followup_a_unblinded.json (Follow-up A)")
    ap.add_argument("--gaia_pm", default=None,
                                                                 help="pmra,pmdec of the pulsar in mas/yr (Gaia DR3), for the after-unblinding cross-check")
    a = ap.parse_args()
    work = Path(a.work)
    FA = json.loads(Path(a.followup_a).read_text()) if a.followup_a else None
    R = json.loads((work / "results_unblinded.json").read_text())
    rows = json.loads((work / "patch_rows_unblinded.json").read_text())["20.0"]
    z = np.load(work / "mosaic2024.npz"); box = tuple(z["box"]); hp = z["hp"]; ok = z["ok"]
    E = R["expansion"]; P = E["primary"]; TB = R["pulsar"]["trace_back"]; tb = TB.get("r0.35_gauss_sim"); D = R["distance"]["primary"]
    plt.rcParams.update({"font.family": "DejaVu Sans", "text.color": FG, "axes.labelcolor": FG, "xtick.color": DIM,
                         "ytick.color": DIM, "axes.edgecolor": GRID, "axes.facecolor": BG, "figure.facecolor": BG})
    fig = plt.figure(figsize=(24, 14.5), dpi=110)
    fig.text(0.02, 0.965, "Crab filament convergence and conditional distance from a scale-masked analysis", fontsize=25, weight="bold")
    tsys = E["t_conv_sys"]
    sub = (f"Hubble [S II] F673N, WFPC2 {P['t1_mean']:.1f} vs WFC3 2024.16, registered on Gaia field stars only; analysis fixed and "
           f"committed before unblinding. Convergence {P['t_conv']:.0f} ± {P['t_conv_sd']:.0f} stat ± {tsys:.0f} sys CE")
    if tb: sub += f"; pulsar trace-back {tb['t_birth']:.0f} ± {tb['t_birth_sd']:.0f} stat ± {R['pulsar']['t_birth_sys']:.0f} sys CE"
    sub += f"; distance {D['D_iso_pc'] / 1000:.2f} kpc (iso)"
    fig.text(0.02, 0.935, sub, fontsize=13, color=DIM)
    # ---- panel A: the 2024 image with the measured displacements (x 5) and the centre
    ax = fig.add_axes([0.02, 0.33, 0.42, 0.59]); ax.set_facecolor(BG)
    i0, i1, j0, j1 = box
    ext = [(i0 - 2500) * 0.1, (i1 - 2500) * 0.1, (j0 - 2500) * 0.1, (j1 - 2500) * 0.1]
    v = np.where(ok, hp, np.nan); s = np.nanpercentile(np.abs(v), 99.3)
    ax.imshow(np.clip(np.nan_to_num(v) / s, 0, 1) ** 0.8, origin="lower", extent=ext, cmap="magma", vmin=0, vmax=1, interpolation="lanczos")
    # the fit's accepted patches (crab_blind_age_blocks.py re-derives the frozen fit's mask and checks it reproduces the result)
    from crab_blind_age_blocks import accepted_rows
    _, elig, kept, rejected, inner, Pchk = accepted_rows(work)
    assert len(kept) == P["n"] and len(elig) == P["n_all"], (len(kept), P["n"], len(elig), P["n_all"])
    def arrows(rs, **kw):
        if not rs: return
        ax.quiver([r["X"] for r in rs], [r["Y"] for r in rs], [r["dx"] for r in rs], [r["dy"] for r in rs],
                  angles="xy", scale_units="xy", scale=1 / 5, **kw)
    arrows(inner, color=DIM, width=0.0014, alpha=0.35)
    arrows(rejected, color=DIM, width=0.0016, alpha=0.75)
    arrows(kept, color=GREEN, width=0.0018, alpha=0.9)
    cx, cy = P["centre"]; ax.plot(cx, cy, "+", color=GOLD, ms=22, mew=2.2)
    px, py = frame_std(*PSR); ax.plot(px, py, "o", mfc="none", mec=BLUE, ms=12, mew=1.6)
    ax.set_xlim(ext[1], ext[0]); ax.set_ylim(ext[2], ext[3]); ax.set_xticks([]); ax.set_yticks([])
    ax.text(0.02, 0.98, f"Where the filaments went, 2000 → 2024 (arrows × 5; 20\" patches)", transform=ax.transAxes,
            va="top", fontsize=14, weight="bold")
    ax.text(0.02, 0.945, f"green: the {len(kept)} patches the fit used, of {len(elig)} eligible (≥ 40\" from the pulsar)   "
            f"grey: {len(rejected)} clipped (> 4σ) and, faint, {len(inner)} inside 40\"",
            transform=ax.transAxes, va="top", fontsize=11, color=DIM)
    ax.text(0.02, 0.915, "gold +: the expansion centre (where they all were at the convergence date)   blue ○: the pulsar's catalogue (J2000) position",
            transform=ax.transAxes, va="top", fontsize=11, color=DIM)
    ax.plot([ext[1] - 70, ext[1] - 10], [ext[2] + 12] * 2, color=FG, lw=2); ax.text(ext[1] - 40, ext[2] + 16, "60\"", ha="center", fontsize=11)
    # ---- panel B: the dates
    bx = fig.add_axes([0.70, 0.50, 0.28, 0.40]); bx.set_facecolor(BG)
    items = [("this work: convergence (primary)", P["t_conv"], math.hypot(P["t_conv_sd"], tsys), GREEN)]
    for k, lab in (("patch_10", "  10\" patches"), ("patch_40", "  40\" patches"), ("pulsar_cut_0", "  all patches (no 40\" cut)"),
                   ("pulsar_cut_80", "  outer (≥ 80\" from pulsar)"), ("equal_weights", "  equal weights"), ("reg_affine", "  affine registration"),
                   ("filter_low", "  low filter-mismatch half"), ("filter_high", "  high filter-mismatch half")):
        if k in E["variants"]: items.append((lab, E["variants"][k]["t_conv"], E["variants"][k]["t_conv_sd"], "#3aa877"))
    if tb: items.append(("this work (2): pulsar trace-back, 2 images (FAILED its closest-approach test)", tb["t_birth"], math.hypot(tb["t_birth_sd"], R["pulsar"]["t_birth_sys"]), BLUE))
    if FA and not FA.get("failed"):
        items.append((f"Follow-up A: trace-back, {FA['n_used']} HST images 1994–2024 (passes)", FA["t_birth"], FA["t_birth_sd"], GOLD))
    pv0 = R["pulsar"]["primary"]
    # Published-motion trace-backs (read after unblinding). Their sd propagates only the expansion centre's errors and
    # treats the published proper motion as exact, so they are kept as cross-checks (JSON, Gaia text line, Gaia dashed
    # track in panel D) and are not plotted as dates in panel B.
    def tb_with(mu):
        p2 = np.array([pv0["p2024"]["X"], pv0["p2024"]["Y"]]); c0 = np.array(P["centre"]); m = np.array(mu) / 1e3; mm = np.hypot(*m)
        u = m / mm; r = p2 - c0; tau = (r @ u) / mm
        sd = math.hypot(P["centre_sd"][0] * u[0], P["centre_sd"][1] * u[1]) / mm
        return pv0["p2024"]["epoch"] - tau, sd, abs(r[0] * u[1] - r[1] * u[0])
    COMP = {}
    if pv0 and pv0["p2024"]:
        for lab, mu in (("Gaia DR3", (-11.513, 2.302)), ("VLBI, Lin et al. 2023", (-11.34, 2.65))):
            t_, sd_, b_ = tb_with(mu); COMP[lab] = dict(t_birth=t_, sd=sd_, b=b_)
    items += [("model-based re-imaging (4ad6277)", 1127.1, 2.3, DIM), ("Martin et al. 2025", 1105.5, 0.5, DIM), ("Nugent 1998", 1130, 16, DIM)]
    for i, (lab, x, e, c) in enumerate(items):
        y = len(items) - i
        bx.errorbar([x], [y], xerr=[e], fmt="o", color=c, ms=7, capsize=4, lw=1.8)
        bx.text(-0.02, y, lab, va="center", ha="right", fontsize=11, color=c, transform=bx.get_yaxis_transform())
    bx.axvline(1054, color=GOLD, ls=":", lw=1.4); bx.text(1054.5, len(items) + 0.7, "SN 1054", color=GOLD, fontsize=11)
    bx.set_xlim(1030, 1200); bx.set_ylim(0.3, len(items) + 1.2); bx.set_yticks([]); bx.grid(axis="x", color=GRID)
    bx.set_xlabel("date (CE)", fontsize=12)
    bx.set_title("When did it start? Two clocks from the same images", fontsize=15, loc="left", color=FG)
    # ---- panel C: the depth distribution against the sky's
    cx_ = fig.add_axes([0.47, 0.05, 0.51, 0.36]); cx_.set_facecolor(BG)
    acc = R.get("acceleration", {})
    lines = [f"filaments' present speed / mean speed since birth: κ = {acc.get('kappa', float('nan')):.3f} ± {acc.get('kappa_sd', float('nan')):.3f}",
             f"velocity gain since birth (constant acceleration): {100 * acc.get('x', float('nan')):.1f}% "
             f"(68%: {100 * acc.get('x_16_84', [float('nan')] * 2)[0]:+.1f}% to {100 * acc.get('x_16_84', [float('nan')] * 2)[1]:+.1f}%) — rests on the failed pulsar measurement"]
    if tb:
        # signed closest approach, same sign convention as crab_blind_age_pulsar.py trace(): r x u, r = p2024 - centre,
        # u = unit motion p2000 -> p2024 (the archived b_arcsec is its magnitude; b_sd is kept for the uncertainty)
        _p1 = np.array([pv0["p2000"]["X"], pv0["p2000"]["Y"]]); _p2 = np.array([pv0["p2024"]["X"], pv0["p2024"]["Y"]])
        _u = (_p2 - _p1) / np.hypot(*(_p2 - _p1)); _r = _p2 - np.array(P["centre"]); b_signed = float(_r[0] * _u[1] - _r[1] * _u[0])
        assert abs(abs(b_signed) - tb["b_arcsec"]) < 1e-6, (b_signed, tb["b_arcsec"])
        lines += [f"pulsar proper motion (ours): ({tb['mu_mas_yr'][0]:.2f}, +{tb['mu_mas_yr'][1]:.2f}) mas/yr, {tb['mu_total_mas_yr']:.1f} toward PA {tb['pa_deg']:.0f}°",
                  f"closest approach to the centre: {b_signed:+.2f}\" ± {tb['b_sd']:.2f}\" — pre-registered test FAILED (> 3σ)"]
        if a.gaia_pm:
            g = [float(v) for v in a.gaia_pm.split(",")]
            lines += [f"Gaia DR3 (read after unblinding): ({g[0]:.2f}, +{g[1]:.2f}) mas/yr; its track passes {COMP['Gaia DR3']['b']:.2f}\" from our centre"]
    if FA:
        lines += [f"Follow-up A (designed after unblinding, re-blinded): {FA['n_used']} images, {FA['n_epochs']} epochs over {FA['baseline_yr']:.0f} yr: "
                  f"({FA['mu_mas_yr'][0]:.2f}, +{FA['mu_mas_yr'][1]:.2f}) ± ({math.hypot(FA['mu_stat'][0], FA['mu_sys'][0]):.2f}, {math.hypot(FA['mu_stat'][1], FA['mu_sys'][1]):.2f}) mas/yr",
                  f"   closest approach {FA['closest_approach_arcsec']:+.2f}\" ± {FA['closest_approach_sd']:.2f}\" — {'passes' if FA['test_passed'] else 'FAILS'}; "
                  f"epoch of closest approach {FA['t_birth']:.0f} ± {FA['t_birth_sd']:.0f} CE; κ = {FA['acceleration']['kappa']:.3f} ± {FA['acceleration']['kappa_sd']:.3f} (unconstrained)" if FA.get("acceleration") else
                  f"   closest approach {FA['closest_approach_arcsec']:+.2f}\" ± {FA['closest_approach_sd']:.2f}\" — FAILS"]
    lines += [f"expansion-parallax distance (line-of-sight width = mean projected width): {D['D_iso_pc'] / 1000:.2f} ± {R['distance']['D_sys'] / 1000:.2f} kpc",
              "   VLBI parallax 1.90 +0.22/−0.18 kpc (Lin+2023); Gaia EDR3 2.08 +0.78/−0.45 (Antoniadis 2021); adopted 2.0",
              f"   projected minor / major width instead: {D['D_minor_pc'] / 1000:.2f} / {D['D_major_pc'] / 1000:.2f} kpc",
              f"   shape test ({'passes' if D['shape_test_pass'] else 'FAILS'}): KS {D['ks_z_min']:.3f} vs sky's own spread {D['ks_sky_max']:.3f}"]
    cx_.axis("off")
    cx_.text(0, 1, "Acceleration, pulsar and distance", fontsize=15, va="top", weight="bold")
    for i, t in enumerate(lines): cx_.text(0, 0.9 - i * 0.075, t, fontsize=11.5, va="top", color=(RED if "FAILED" in t else FG) if not t.startswith("   ") else DIM)
    # ---- panel D: the pulsar, 2000 and 2024
    dx_ = fig.add_axes([0.05, 0.06, 0.37, 0.22]); dx_.set_facecolor(BG)
    pv = R["pulsar"]["primary"]
    if pv and pv["p2000"] and pv["p2024"]:
        p1 = np.array([pv["p2000"]["X"], pv["p2000"]["Y"]]); p2 = np.array([pv["p2024"]["X"], pv["p2024"]["Y"]])
        c = np.array(P["centre"]); mu = (p2 - p1) / (pv["p2024"]["epoch"] - pv["p2000"]["epoch"])
        tt = np.linspace(0, tb["tau"] * 1.15, 200); tr = p2[None, :] - tt[:, None] * mu[None, :]
        dx_.plot(tr[:, 0], tr[:, 1], color=BLUE, lw=1.5, label="(2) our 2-image motion (failed)")
        if FA:
            mf = np.array(FA["mu_mas_yr"]) / 1e3; P0f = np.array([FA["motion_similarity"]["X"]["pos"], FA["motion_similarity"]["Y"]["pos"]])
            ttf = np.linspace(-(2024.2 - FA["t0"]), FA["t0"] - 1000, 200); trf = P0f[None, :] - ttf[:, None] * mf[None, :]
            dx_.plot(trf[:, 0], trf[:, 1], color=GOLD, lw=1.8, label=f"Follow-up A: {FA['n_used']} images 1994–2024 (passes)")
            q = P0f - (FA["t0"] - FA["t_birth"]) * mf; dx_.plot(*q, "*", color=GOLD, ms=12)
        mg = np.array([-11.513, 2.302]) / 1e3; trg = p2[None, :] - tt[:, None] * mg[None, :]
        dx_.plot(trg[:, 0], trg[:, 1], color=DIM, lw=1.2, ls="--", label="Gaia DR3 motion (after unblinding)")
        dx_.legend(loc="lower right", fontsize=9, facecolor=BG, edgecolor=GRID, labelcolor=FG)
        dx_.errorbar([c[0]], [c[1]], xerr=[P["centre_sd"][0]], yerr=[P["centre_sd"][1]], fmt="+", color=GOLD, ms=16, mew=2, capsize=3)
        dx_.plot(*p2, "o", color=BLUE, ms=8)
        for yr in (1054, 1200, 1400, 1600, 1800):
            q = p2 - (pv["p2024"]["epoch"] - yr) * mu; dx_.plot(*q, ".", color=FG, ms=5); dx_.text(q[0], q[1], f" {yr}", fontsize=9, color=DIM)
        dx_.set_aspect("equal"); dx_.invert_xaxis(); dx_.grid(color=GRID)
        dx_.set_xlabel("east (arcsec)"); dx_.set_ylabel("north (arcsec)")
        dx_.set_title("The pulsar's track, run back to the centre", fontsize=15, loc="left", color=FG)
    fig.text(0.02, 0.008, "Data: HST programs 8222 (WFPC2) and 17500 (WFC3/UVIS), F673N, from MAST at STScI; Gaia DR3 (ESA/Gaia/DPAC) "
             "field stars for registration; CFHT SITELLE SN3 2022 (program 22BD14, to be confirmed; also used by Ding et al. 2026).\n"
             "Protocol: docs/research/2026-12-01-crab-blind-age-protocol.md; frozen code db8094a."
             + (f" Follow-up A: {FA['n_used']} archival HST images (WFPC2, ACS, WFC3/UVIS; MAST), frozen code bdd2fa3." if FA else ""), fontsize=9.5, color=DIM)
    fig.savefig(OUT_PNG, facecolor=BG)
    OUT_JSON.write_text(json.dumps({"source": "tools/paper/crab_blind_age.py (results_unblinded.json)", "results": R,
                                    "post_unblinding_comparisons": {"trace_back_with_published_motion": COMP,
                                                                    "note": "sd propagates only the expansion centre's errors and treats the published proper motion as exact; not plotted in the date panel"},
                                    "followup_a": FA}, indent=1, default=float))
    print("wrote", OUT_PNG)


if __name__ == "__main__":
    main()
