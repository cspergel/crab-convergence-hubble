"""Our Crab results (blind and extended) against every published estimate we could find: a forest plot per quantity.

    python -I tools/paper/crab_vs_literature.py --work <crab_extended work dir>
writes results/crab_vs_literature.{png,json}.

Literature values: docs/research/2026-12-01-crab-prior-art.md and docs/research/2026-12-01-crab-extended-analysis.md
(references section). Each entry carries `checked`: "abstract" (read in the paper's own abstract or arXiv listing),
"secondary" (read in a later paper's table or text, named), or "notes" (from our prior-art notes, not re-read).
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
FIG = ROOT / "results"

# value, minus, plus (1 sigma; None = no error given), label, method, reference, checked, kind ("lit", "lit_other", "model")
LIT = {
    "convergence": [
        (1172, None, None, "Duncan 1939", "early plates", "Duncan 1939 (via Martin+2025 Table 5)", "secondary", "lit"),
        (1140, 15, 15, "Trimble 1968", "132 filaments, closest approach", "Trimble 1968, AJ 73, 535", "abstract (date); error via Martin+2025", "lit"),
        (1120, 7, 7, "Wyckoff & Murray 1977", "re-fit of Trimble's plates", "Wyckoff & Murray 1977, MNRAS 180, 717 (via Martin+2025 Table 5)", "secondary", "lit"),
        (1130, 16, 16, "Nugent 1998", "50 filaments, plates 1939-1992", "Nugent 1998, PASP 110, 831", "secondary (BN15, Martin+2025)", "lit"),
        (1091, 34, 34, "Bietenholz & Nugent 2015", "Bayesian re-analysis of Nugent's data", "Bietenholz & Nugent 2015, MNRAS 454, 2416 (arXiv:1509.04687)", "abstract", "lit"),
        (1140.5, 1.4, 1.4, "Martin+2025 (closest approach)", "CFHT 2007-2019, 19,974 vectors", "Martin et al. 2025, MNRAS 544 (arXiv:2502.19632)", "notes", "lit"),
        (1105.5, 0.5, 0.5, "Martin+2025 (fit)", "CFHT 2007-2019, 19,974 vectors", "Martin et al. 2025, MNRAS 544 (arXiv:2502.19632)", "abstract", "lit"),
        (1055, 24, 24, "Rudie+2008 (northern jet)", "jet knots, KPNO 1988 vs Subaru 2005", "Rudie, Fesen & Yamada 2008, MNRAS 384, 1200 (arXiv:0801.0893)", "abstract", "lit_other"),
        (1255, 27, 27, "Bietenholz & Nugent 2015 (radio nebula)", "VLA 1982-2012, synchrotron nebula", "Bietenholz & Nugent 2015", "abstract", "lit_other"),
    ],
    "pulsar": [
        (1067, 138, 138, "Kaplan+2008 (Trimble centre)", "HST pulsar motion 1995-2005", "Kaplan et al. 2008, ApJ 677, 1201 (arXiv:0801.1142)", "notes", "lit"),
        (1114, 78, 78, "Kaplan+2008 (W&M centre)", "HST pulsar motion 1995-2005", "Kaplan et al. 2008", "notes", "lit"),
        (947, 138, 138, "Kaplan+2008 (Nugent centre)", "HST pulsar motion 1995-2005", "Kaplan et al. 2008", "notes", "lit"),
    ],
    "distance": [
        (2.02, None, None, "Trimble 1968", "proper motions + radial velocities + other data", "Trimble 1968, AJ 73, 535", "abstract", "lit"),
        (2.0, 0.5, 0.5, "Trimble 1973 (review)", "12 methods; commonly quoted", "Trimble 1973, PASP 85, 579", "notes", "lit"),
        (3.37, 0.97, 4.04, "Gaia DR2", "parallax 0.27 +- 0.12 mas", "Fraser & Boubert 2019, ApJ (arXiv:1811.12272)", "abstract-level search", "lit"),
        (2.08, 0.45, 0.78, "Gaia EDR3/DR3", "parallax 0.51 +- 0.08 mas", "Antoniadis 2021, RNAAS (arXiv:2012.06335)", "secondary (Lin+2023)", "lit"),
        (1.90, 0.18, 0.22, "VLBI (EVN)", "parallax 0.53 +- 0.06 mas", "Lin et al. 2023, ApJ 952, 161 (arXiv:2306.01617)", "abstract", "lit"),
        (1.7, None, None, "NE2001 (DM model)", "dispersion measure, Galactic model", "via Lin et al. 2023", "secondary", "model"),
        (1.3, None, None, "YMW16 (DM model)", "dispersion measure, Galactic model", "via Lin et al. 2023", "secondary", "model"),
    ],
    "accel": [
        (1.040, 0.039, 0.039, "Bietenholz & Nugent 2015 (filaments)", "R ~ t^m from the convergence date and 1054", "Bietenholz & Nugent 2015", "notes", "lit"),
        (1.06, None, None, "Martin+2025", "mean v / v_h", "Martin et al. 2025", "notes", "lit"),
        (1.264, 0.049, 0.049, "Bietenholz & Nugent 2015 (radio nebula)", "synchrotron nebula, not filaments", "Bietenholz & Nugent 2015", "notes", "lit_other"),
        (1.2, None, None, "theory: constant wind power", "the wind's swept-up shell, R ~ t^(6/5)", "Chevalier 1977; Yang & Chevalier 2015", "notes", "model"),
    ],
}


# effective mean epoch of each convergence date (its baseline's mean epoch) and that epoch's uncertainty (yr)
EPOCH = {"Duncan 1939": (1923.5, 8, "Mt Wilson plates 1909-1938 (NRAO history; Baade 1942)"),
         "Trimble 1968": (1951.5, 5, "two plate pairs 1939-1953 and 1950-1964 (as described by Martin+2025)"),
         "Wyckoff & Murray 1977": (1951.5, 8, "re-fit of Trimble's plates (assumed the same epoch)"),
         "Nugent 1998": (1966.75, 5, "plates 1939, 1960, 1976, 1992"),
         "Bietenholz & Nugent 2015": (1966.75, 5, "Nugent's plates re-analysed"),
         "Martin+2025 (fit)": (2014.0, 2, "CFHT 2007, 2016, 2019"),
         "Martin+2025 (closest approach)": (2014.0, 2, "CFHT 2007, 2016, 2019"),
         "Rudie+2008 (northern jet)": (1996.5, 2, "KPNO 1988 and Subaru 2005")}


def epoch_corrected(O, work):
    """Convergence dates moved to one epoch (ours) with our extended m: T(t_ref) = T + (t_ref - t_eff)(1 - 1/m).
    MODEL-DEPENDENT: power-law expansion R ~ (t - 1054.5)^m, the same m for every study and every filament."""
    W = Path(work); A = json.loads((W / "extended_accel.json").read_text()); G = json.loads((W / "extended_global.json").read_text())
    m, sm = A["m"], A["m_sd"]; t_ref = G["primary"]["t_mid"]; f = 1 - 1 / m; sf = sm / m ** 2
    rows = []
    for v, lo, hi, lab, meth, refn, chk, kind in LIT["convergence"]:
        if lab not in EPOCH: continue
        te, se, src = EPOCH[lab]; shift = (t_ref - te) * f
        s_shift = math.hypot((t_ref - te) * sf, f * se)
        rows.append(dict(label=lab, kind=kind, published=v, err=lo, t_eff=te, t_eff_source=src, shift=shift,
                         shift_err=s_shift, corrected=v + shift, corrected_err=(math.hypot(lo, s_shift) if lo else None)))
    bu = json.loads((FIG / "crab_blind_age_results_unblinded.json").read_text())["expansion"]
    tb = bu["primary"]["t1_mean"] + 0.5 * bu["primary"]["dt_mean"]; eb = math.hypot(bu["primary"]["t_conv_sd"], bu["t_conv_sys"])
    for lab, v, e, te in (("this work, BLIND", bu["primary"]["t_conv"], eb, tb),
                          ("this work, EXTENDED", G["primary"]["t_conv"], G["primary"]["t_conv_err"], t_ref)):
        shift = (t_ref - te) * f
        rows.append(dict(label=lab, kind="blind" if "BLIND" in lab else "extended", published=v, err=e, t_eff=te, t_eff_source="pair mid-epoch", shift=shift,
                         shift_err=abs(t_ref - te) * sf, corrected=v + shift, corrected_err=math.hypot(e, abs(t_ref - te) * sf)))
    def chi2(sel, key, ekey, floor=None):
        X = [(r[key], r[ekey] if not (floor and r["label"].startswith("Martin")) else math.hypot(r[ekey], floor)) for r in rows if r["label"] in sel]
        w = [1 / e ** 2 for _, e in X]; mu = sum(x * wi for (x, _), wi in zip(X, w)) / sum(w)
        c = sum(((x - mu) / e) ** 2 for x, e in X); return dict(n=len(X), mean=mu, mean_err=sum(w) ** -0.5, chi2=c, dof=len(X) - 1,
                                                                    p=_chi2_sf(c, len(X) - 1))
    sets = {"independent literature (Trimble, Nugent, Martin fit)": ["Trimble 1968", "Nugent 1998", "Martin+2025 (fit)"],
            "all literature filament dates with errors": ["Trimble 1968", "Wyckoff & Murray 1977", "Nugent 1998", "Bietenholz & Nugent 2015", "Martin+2025 (fit)"],
            "all literature + ours (blind, extended)": ["Trimble 1968", "Wyckoff & Murray 1977", "Nugent 1998", "Bietenholz & Nugent 2015", "Martin+2025 (fit)", "this work, BLIND", "this work, EXTENDED"]}
    chis = {}
    for name, sel in sets.items():
        for fl, tag in ((None, "Martin's quoted error"), (17.5, "Martin with a 17.5 yr floor (half its two estimators' spread)")):
            chis[f"{name} | {tag}"] = dict(published=chi2(sel, "published", "err", fl), corrected=chi2(sel, "corrected", "corrected_err", fl))
    return dict(t_ref=t_ref, m=m, m_sd=sm, model="R ~ (t - 1054.5)^m with our extended m; the same m for every study (model-dependent)",
                rows=rows, chi2=chis)


def _chi2_sf(x, k):
    from scipy.stats import chi2 as C
    return float(C.sf(x, k)) if k > 0 else float("nan")


def ours(work):
    W = Path(work)
    rd = lambda n: json.loads((W / f"extended_{n}.json").read_text()) if (W / f"extended_{n}.json").exists() else None
    bu = json.loads((FIG / "crab_blind_age_results_unblinded.json").read_text())
    fa = json.loads((FIG / "crab_blind_age_followup_a_unblinded.json").read_text())
    ep = json.loads((FIG / "crab_epoch_reimaging.json").read_text()) if (FIG / "crab_epoch_reimaging.json").exists() else None
    G, Pl, Pu, Ac, Di = rd("global"), rd("plates"), rd("pulsar"), rd("accel"), rd("distance")
    e = bu["expansion"]; tb = bu["pulsar"]["trace_back"]["r0.35_gauss_sim"]
    out = {"convergence": [], "pulsar": [], "distance": [], "accel": []}
    te = math.hypot(e["primary"]["t_conv_sd"], e["t_conv_sys"])
    out["convergence"].append((e["primary"]["t_conv"], te, te, "this work, BLIND", "HST 2000 vs 2024 [S II], patches", "blind protocol", "blind"))
    out["convergence"].append((1127.1, 2.3, 2.3, "this work, model re-imaging (superseded)", "SITELLE model vs WFPC2, stat only", "4ad6277", "superseded"))
    if G:
        p = G["primary"]
        out["convergence"].append((p["t_conv"], p["t_conv_err"], p["t_conv_err"], "this work, EXTENDED", "warp fit, 3 lines, 1994-2024", "extended", "extended"))
    if Pl:
        p = Pl["primary"]
        out["convergence"].append((p["t_conv"], p["t_conv_err"], p["t_conv_err"], "this work, 1951 plate (fails consistency)", "POSS-I E 1951 vs HST 2024", "extended", "failed"))
    tbe = math.hypot(tb["t_birth_sd"], bu["pulsar"]["t_birth_sys"])
    out["pulsar"].append((tb["t_birth"], tbe, tbe, "this work, BLIND (failed its test)", "own motion, 2000 vs 2024", "blind protocol", "failed"))
    out["pulsar"].append((fa["t_birth"], fa["t_birth_sd"], fa["t_birth_sd"], "this work, Follow-up A", "own motion, 97 images 1994-2024", "Follow-up A", "blind"))
    if Pu:
        for name, lab in (("VLBI (Lin et al. 2023)", "this work, EXTENDED (VLBI motion)"), ("Gaia DR3", "this work, EXTENDED (Gaia motion)")):
            r = Pu["results"][name]; out["pulsar"].append((r["t_birth"], r["err"], r["err"], lab, "our centre + " + name, "extended", "extended"))
    D = bu["distance"]; Dp = D["primary"]["D_iso_pc"] / 1e3; De = math.hypot(D["D_sys"], 0) / 1e3
    out["distance"].append((Dp, De, De, "this work, BLIND", "expansion parallax, isotropic", "blind protocol", "blind"))
    if Di:
        p = Di["primary"]
        out["distance"].append((p["D_iso_pc"] / 1e3, Di["D_iso_err"] / 1e3, Di["D_iso_err"] / 1e3, "this work, EXTENDED (isotropic)", "trimmed moments", "extended", "extended"))
        if p.get("prolate"):
            out["distance"].append((p["prolate"]["D_pc"] / 1e3, Di["D_prolate_err"] / 1e3, Di["D_prolate_err"] / 1e3, "this work, EXTENDED (prolate)", "depth = sky minor axis", "extended", "extended"))
        out["distance"].append((p["oblate"]["D_pc"] / 1e3, Di["D_prolate_err"] / 1e3, Di["D_prolate_err"] / 1e3, "this work, EXTENDED (oblate)", "depth = sky major axis", "extended", "extended"))
    if Ac:
        out["accel"].append((Ac["m"], Ac["m_sd"], Ac["m_sd"], "this work, EXTENDED", "convergence date vs SN 1054", "extended", "extended"))
    k = fa["acceleration"]
    out["accel"].append((k["kappa"], k["kappa_sd"], k["kappa_sd"], "this work, Follow-up A (pulsar clock)", "pulsar age vs convergence date", "Follow-up A", "blind"))
    if Pu and G:
        r = Pu["results"]["VLBI (Lin et al. 2023)"]; tm = G["primary"]["t_mid"]; tc = G["primary"]["t_conv"]
        kap = (tm - r["t_birth"]) / (tm - tc)
        dk = math.hypot(r["err"] / (tm - tc), (tm - r["t_birth"]) / (tm - tc) ** 2 * G["primary"]["t_conv_err"])
        out["accel"].append((kap, dk, dk, "this work, EXTENDED (pulsar clock, VLBI motion)", "pulsar age vs convergence date", "extended", "extended"))
    return out


def plate(work):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    O = ours(work); EC = epoch_corrected(O, work)
    BG, FG, MUTE = "#07090d", "#e8e3d6", "#8b8f98"
    COL = {"lit": "#b9c0cc", "lit_other": "#6f7682", "model": "#6f7682", "blind": "#5fe3a1", "extended": "#f2c14e",
           "failed": "#ff6b6b", "superseded": "#6f7682", "ours": "#f2c14e"}
    plt.rcParams.update({"font.family": "DejaVu Sans", "text.color": FG, "axes.labelcolor": FG, "xtick.color": MUTE, "ytick.color": MUTE})
    fig = plt.figure(figsize=(17, 18), facecolor=BG)
    fig.text(0.03, 0.972, "The Crab against every published estimate we could find", fontsize=22, weight="bold", color=FG)
    fig.text(0.03, 0.954, "Green: our blind results (pre-registered, unblinded once). Gold: our extended results (designed after unblinding; "
             "not blind). Grey: literature (darker: other structures or models). Hollow: superseded or failed.", fontsize=10.5, color=MUTE)
    panels = [("convergence", "Convergence date (CE), as published", (1030, 1280), "date (CE)", 1054.5),
              ("pulsar", "Pulsar trace-back age (CE)", (880, 1300), "date (CE)", 1054.5),
              ("distance", "Distance (kpc)", (0.9, 4.6), "kpc", None),
              ("accel", "Acceleration m (R ~ t^m)", (0.80, 1.35), "m", 1.0)]
    pos = [(0.22, 0.665, 0.30, 0.265), (0.70, 0.665, 0.28, 0.265), (0.22, 0.355, 0.30, 0.25), (0.70, 0.355, 0.28, 0.25)]
    table = {}
    short = lambda t: t.replace("this work, ", "ours, ")

    def forest(ax, rows, xl, ref, key):
        n = len(rows)
        for i, (v, lo, hi, lab, kind) in enumerate(rows):
            y = n - 1 - i; c = COL[kind]; hollow = kind in ("failed", "superseded")
            if lo is not None:
                ax.plot([max(v - lo, xl[0]), min(v + hi, xl[1])], [y, y], color=c, lw=2.0 if kind in ("blind", "extended", "ours") else 1.4,
                        solid_capstyle="round")
            inside = xl[0] <= v <= xl[1]
            ax.plot([min(max(v, xl[0]), xl[1])], [y], "o" if inside else (">" if v > xl[1] else "<"),
                    ms=8 if kind in ("blind", "extended", "ours") else 6, mfc=BG if hollow else c, mec=c, mew=1.6)
            if not inside:
                ax.text(xl[1] if v > xl[1] else xl[0], y + 0.25, f"{v:g}", color=c, fontsize=8, ha="right" if v > xl[1] else "left")
            ax.text(xl[0] - 0.02 * (xl[1] - xl[0]), y, short(lab), ha="right", va="center", fontsize=9,
                    color=c if kind in ("blind", "extended", "failed", "ours") else (FG if kind == "lit" else MUTE))
        if ref is not None:
            ax.axvline(ref, color="#f0a35e", ls=":", lw=1.2)
            ax.text(ref, n - 0.45, "SN 1054" if key in ("convergence", "pulsar", "corrected") else "no acceleration",
                    color="#f0a35e", fontsize=9, ha="left", va="bottom")
        ax.set_xlim(*xl); ax.set_ylim(-0.8, n - 0.1); ax.set_yticks([])
        for s_ in ("top", "right", "left"): ax.spines[s_].set_visible(False)
        ax.spines["bottom"].set_color("#3a3f48"); ax.grid(axis="x", color="#20242b", lw=0.8)

    for (key, title, xl, xlab, ref), (x0, y0, w, h) in zip(panels, pos):
        ax = fig.add_axes([x0, y0, w, h], facecolor=BG)
        rows = [(v, lo, hi, lab, meth, refn, chk, kind) for (v, lo, hi, lab, meth, refn, chk, kind) in LIT[key]] + \
               [(v, lo, hi, lab, meth, refn, "this work", kind) for (v, lo, hi, lab, meth, refn, kind) in O[key]]
        table[key] = [dict(value=v, minus=lo, plus=hi, label=lab, method=meth, reference=refn, checked=chk, kind=kind)
                      for v, lo, hi, lab, meth, refn, chk, kind in rows]
        if key == "distance": ax.axvspan(1.90 - 0.18, 1.90 + 0.22, color="#b9c0cc", alpha=0.08)
        forest(ax, [(v, lo, hi, lab, kind) for v, lo, hi, lab, meth, refn, chk, kind in rows], xl, ref, key)
        ax.set_xlabel(xlab, fontsize=10); ax.set_title(title, fontsize=12.5, color=FG, loc="left", pad=10)
    # the epoch-corrected convergence dates (published value: the small tick at the end of each grey line)
    ax = fig.add_axes([0.22, 0.05, 0.30, 0.24], facecolor=BG)
    rows = [(r["corrected"], r["corrected_err"], r["corrected_err"], r["label"], r["kind"]) for r in EC["rows"]]
    forest(ax, rows, (1030, 1280), 1054.5, "corrected")
    for i, r in enumerate(EC["rows"]):
        y = len(EC["rows"]) - 1 - i
        ax.plot([r["published"], r["corrected"]], [y + 0.3, y + 0.3], color=MUTE, lw=0.8)
        ax.plot([r["published"]], [y + 0.3], "|", color=MUTE, ms=6)
    ax.set_xlabel("date (CE)", fontsize=10)
    ax.set_title(f"Moved to one epoch ({EC['t_ref']:.1f}) with m = {EC['m']:.3f}: MODEL-DEPENDENT", fontsize=12.5, color=FG, loc="left", pad=10)
    k1 = "independent literature (Trimble, Nugent, Martin fit) | Martin's quoted error"
    k2 = "all literature filament dates with errors | Martin's quoted error"
    k3 = "all literature filament dates with errors | Martin with a 17.5 yr floor (half its two estimators' spread)"
    c1, c2, c3 = EC["chi2"][k1], EC["chi2"][k2], EC["chi2"][k3]
    G = json.loads((Path(work) / "extended_global.json").read_text())["primary"]
    A = json.loads((Path(work) / "extended_accel.json").read_text())
    txt = [("Where we fall", FG, 13, "bold"),
           (f"Convergence: blind 1100 +- 8, extended {G['t_conv']:.0f} +- {G['t_conv_err']:.0f}: with Martin+2025 (1105.5)", MUTE, 10, "normal"),
           ("and Bietenholz & Nugent (1091 +- 34); earlier than the plate-era 1120-1140.", MUTE, 10, "normal"),
           ("Distance: blind 1.81 +- 0.24 kpc agrees with VLBI (1.90) and Gaia EDR3 (2.08);", MUTE, 10, "normal"),
           ("elongated shapes bracket 1.63-2.10 kpc, limited by the components' brightness.", MUTE, 10, "normal"),
           (f"Acceleration (SN 1054 taken as known): m = {A['m']:.3f} +- {A['m_sd']:.3f}, a {100 * (A['m'] - 1):.0f}% speed-up,", MUTE, 10, "normal"),
           ("with Martin+2025 (1.06) and Bietenholz & Nugent (1.040 +- 0.039).", MUTE, 10, "normal"),
           ("Pulsar: our ages are limited by the expansion centre (+-0.7\" ~ +-60 yr);", MUTE, 10, "normal"),
           ("they do not improve on Kaplan+2008.", MUTE, 10, "normal"),
           ("", MUTE, 6, "normal"),
           ("Epoch correction (power law, 1054 assumed, one m for every study):", FG, 10.5, "bold"),
           ("older studies move LATER by 2.5-5 yr, so the spread does not shrink:", MUTE, 10, "normal"),
           (f"  Trimble, Nugent, Martin:  chi2 {c1['published']['chi2']:.1f} -> {c1['corrected']['chi2']:.1f}  (dof {c1['published']['dof']})", MUTE, 10, "normal"),
           (f"  five literature dates:  chi2 {c2['published']['chi2']:.1f} -> {c2['corrected']['chi2']:.1f}  (dof {c2['published']['dof']})", MUTE, 10, "normal"),
           (f"  same, Martin's error floored at 17.5 yr:  {c3['published']['chi2']:.1f} -> {c3['corrected']['chi2']:.1f}", MUTE, 10, "normal"),
           ("Acceleration cannot explain why the plate-era dates are later.", MUTE, 10, "normal")]
    y = 0.285
    for t, c, fs, wt in txt:
        fig.text(0.585, y, t, color=c, fontsize=fs, weight=wt); y -= 0.0165 if fs >= 10 else 0.008
    fig.text(0.03, 0.012, "Literature values as published; 'checked' in crab_vs_literature.json says where each was read ('notes': our prior-art notes, "
             "not re-read). Effective epochs: each study's baseline mean, sources in the JSON.", fontsize=8.6, color=MUTE)
    out = FIG / "crab_vs_literature.png"
    fig.savefig(out, dpi=150, facecolor=BG); print("written", out)
    (FIG / "crab_vs_literature.json").write_text(json.dumps(dict(note="blind = pre-registered and unblinded once; extended = designed after unblinding (not blind)",
                                                                 table=table, epoch_correction=EC), indent=1))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--work", required=True); plate(ap.parse_args().work)
