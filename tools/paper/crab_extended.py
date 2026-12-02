"""The Crab EXTENDED analysis (NOT blind): designed after unblinding, using what the blind analysis taught.

docs/research/2026-12-01-crab-extended-analysis.md describes it. The blind results
(docs/research/2026-12-01-crab-blind-age-protocol.md, results/crab_blind_age.*) are not changed here.

    python -I tools/paper/crab_extended.py global  --work W --gaia CSV [--lines f673n,f502n,f631n]   # (1) image-to-image warp fit
    python -I tools/paper/crab_extended.py pulsar  --work W                  # (2) the pulsar age with external motions
    python -I tools/paper/crab_extended.py accel   --work W                  # (3) acceleration with SN 1054 as known
    python -I tools/paper/crab_extended.py distance --work W --sitelle NPZ   # (5) the expansion parallax, a spheroid
Everything writes <work>/extended_<step>.json.
"""
from __future__ import annotations

import argparse
import glob
import json
import math
import sys
import warnings
from pathlib import Path

import numpy as np

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
import crab_blind_age as cb  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
FIG = ROOT / "results"
T22 = cb.T22
SN1054 = 1054.5                                    # 4 July 1054 (the Song records), as a decimal year
YR_S, PC_KM = cb.YR_S, cb.PC_KM


def load(work, name):
    return json.loads((Path(work) / f"extended_{name}.json").read_text())


def save(work, name, obj):
    p = Path(work) / f"extended_{name}.json"; p.write_text(json.dumps(obj, indent=1)); print("written", p, flush=True)


def centre_sys(G):
    """The expansion centre's systematic error per axis (arcsec) from the warp-fit variants, the same terms as the
    date's: high-pass, synchrotron cut, Huber bracket, line spread (beyond statistics), same-sky epochs."""
    P, V = G["primary"], G["variants"]; c = np.array(P["centre"])
    ax = lambda k: np.array(V[k]["centre"]) if V.get(k) else c
    terms = {"high_pass": 0.5 * np.abs(ax("hp_1") - ax("hp_4")), "synchrotron_cut": 0.5 * np.abs(ax("rmin_0") - ax("rmin_80")),
             "loss": np.maximum(np.abs(ax("huber_2") - c), np.abs(ax("huber_5") - c)),
             "same_sky_epochs": 0.5 * np.abs(ax("same_sky_2000") - ax("same_sky_1994_95"))}
    L = [np.array(V[k]["centre"]) for k in ("line_f673n", "line_f502n", "line_f631n") if V.get(k)]
    Ls = [np.array(V[k]["centre_sd"]) for k in ("line_f673n", "line_f502n", "line_f631n") if V.get(k)]
    if len(L) > 1:
        terms["line_spread"] = np.sqrt(np.maximum(np.var(np.array(L), 0, ddof=1) - np.mean(np.square(Ls), 0), 0))
    # the centre depends on the method: the blind patch fit (gradient-weighted patch positions) against this warp fit
    try:
        cbl = np.array(json.loads((FIG / "crab_blind_age_results_unblinded.json").read_text())["expansion"]["primary"]["centre"])
        terms["method_vs_blind_patch_centre"] = 0.5 * np.abs(c - cbl)
    except Exception:
        pass
    tot = np.sqrt(sum(t ** 2 for t in terms.values()))
    return dict(terms={k: v.tolist() for k, v in terms.items()}, total=tot.tolist())


def best_expansion(work):
    """The extended convergence fit if it exists, else the blind primary (unblinded) as frozen."""
    p = Path(work) / "extended_global.json"
    if p.exists():
        G = json.loads(p.read_text()); g = G["primary"]
        cs = centre_sys(G)
        cov = (np.array(g["centre_cov"]) + np.diag(np.square(cs["total"]))).tolist()
        return dict(source="extended global fit", t_conv=g["t_conv"], t_err=g["t_conv_err"], centre=g["centre"],
                    centre_cov=cov, centre_cov_stat=g["centre_cov"], centre_sys=cs, t_mid=g["t_mid"])
    u = json.loads((FIG / "crab_blind_age_results_unblinded.json").read_text())["expansion"]
    P = u["primary"]
    return dict(source="blind primary (unblinded)", t_conv=P["t_conv"], t_err=math.hypot(P["t_conv_sd"], u["t_conv_sys"]),
                centre=P["centre"], centre_cov=np.diag(np.square(P["centre_sd"])).tolist(),
                t_mid=P["t1_mean"] + 0.5 * P["dt_mean"])


# ---------------------------------------------------------------- (2) the pulsar age
MOTIONS = {                                       # mas/yr, (mu_alpha*, mu_delta) and their 1-sigma errors
    "VLBI (Lin et al. 2023)": ((-11.34, 2.65), (0.06, 0.14)),
    "Gaia DR3": ((-11.51, 2.30), (0.10, 0.06)),
}


def pulsar(a):
    fa = json.loads((FIG / "crab_blind_age_followup_a_unblinded.json").read_text())
    E = best_expansion(a.work)
    t0 = fa["t0"]; p0 = np.array([fa["motion_similarity"]["X"]["pos"], fa["motion_similarity"]["Y"]["pos"]])
    p0_sd = np.array([fa["motion_similarity"]["X"]["pos_sd"], fa["motion_similarity"]["Y"]["pos_sd"]])
    c = np.array(E["centre"]); C = np.array(E["centre_cov"])
    own = ((fa["mu_mas_yr"][0], fa["mu_mas_yr"][1]),
           (math.hypot(fa["mu_stat"][0], fa["mu_sys"][0]), math.hypot(fa["mu_stat"][1], fa["mu_sys"][1])))
    motions = dict(MOTIONS); motions["ours (Follow-up A)"] = own
    rng = np.random.default_rng(17); n = 50000
    out = {}
    for name, (mu, mu_sd) in motions.items():
        def one(p, cc, m):
            m = np.asarray(m) / 1e3; mm = np.hypot(*m); u = m / mm; r = p - cc
            return t0 - (r @ u) / mm, abs(r[0] * u[1] - r[1] * u[0])
        t_b, b = one(p0, c, mu)
        cs = rng.multivariate_normal(c, C, n); ms = np.array(mu) + rng.normal(0, 1, (n, 2)) * np.array(mu_sd)
        ps = p0 + rng.normal(0, 1, (n, 2)) * p0_sd
        T = np.empty(n); B = np.empty(n)
        for i in range(n):
            T[i], B[i] = one(ps[i], cs[i], ms[i])
        # the systemic motion of the whole remnant moves the centre fitted at t_conv relative to the explosion site:
        # an assumed |mu_sys| <= 3 mas/yr (the blind protocol's bound) times |t_conv - t_birth|, over |mu|
        common = 3.0 * abs(E["t_conv"] - t_b) / math.hypot(*mu)
        # the frame: Gaia DR3 is tied to ICRF to ~0.02 mas/yr; the VLBI motion is absolute (ICRF)
        frame = 0.02 * 900 / math.hypot(*mu) * 1e0
        out[name] = dict(mu=list(mu), mu_sd=list(mu_sd), t_birth=float(t_b), stat=float(T.std()),
                         sys_common_motion=float(common), sys_frame=float(frame),
                         err=float(math.sqrt(T.std() ** 2 + common ** 2 + frame ** 2)),
                         closest_approach_arcsec=float(b), closest_approach_sd=float(B.std()),
                         vs_1054_sigma=float((t_b - SN1054) / math.sqrt(T.std() ** 2 + common ** 2 + frame ** 2)))
        print(f"{name:26s} t_birth {t_b:7.1f} +- {out[name]['err']:5.1f}  b {b:.3f}\" +- {B.std():.3f}", flush=True)
    save(a.work, "pulsar", dict(state="EXTENDED (not blind)", expansion=E, t0=t0, pulsar_position=p0.tolist(),
                                 pulsar_position_sd=p0_sd.tolist(), results=out, primary="VLBI (Lin et al. 2023)"))


# ---------------------------------------------------------------- (3) acceleration, SN 1054 as known
def accel(a):
    E = best_expansion(a.work)
    t = E["t_mid"]; rng = np.random.default_rng(23)
    tc = E["t_conv"] + rng.normal(0, E["t_err"], 200000)
    m = (t - SN1054) / (t - tc)
    m0 = (t - SN1054) / (t - E["t_conv"])
    out = dict(state="EXTENDED (not blind)", expansion=E, t_obs=t, t_explosion=SN1054,
               definition="R ~ (t - 1054)^m: the convergence date measured at t is t - (t - 1054)/m, so m = (t - 1054)/(t - T_conv); "
                          "m is also the filaments' present speed over their mean speed since 1054 (v / v_h)",
               m=float(m0), m_sd=float(m.std()), m_16_84=[float(np.percentile(m, 16)), float(np.percentile(m, 84))],
               velocity_gain_percent=float((m0 - 1) * 100), velocity_gain_sd_percent=float(m.std() * 100),
               compare=dict(bietenholz_nugent_2015_filaments=dict(m=1.040, sd=0.039), martin_2025_v_over_vh=dict(m=1.06),
                            theory_constant_wind_power=dict(m=1.2, note="Chevalier 1977: the PWN's swept-up shell, R ~ t^(6/5)")))
    print(f"m = {m0:.4f} +- {m.std():.4f}  (velocity gain {100 * (m0 - 1):.1f} +- {100 * m.std():.1f} %)", flush=True)
    save(a.work, "accel", out)


# ---------------------------------------------------------------- (5) distance: a spheroid instead of isotropy
def wcov(P, w):
    mu = (P * w[:, None]).sum(0) / w.sum(); Q = P - mu
    return (Q * w[:, None]).T @ Q / w.sum(), mu


def trimmed_cov(P, w, keep=0.95, it=5):
    """Light-weighted covariance of the inner `keep` fraction by Mahalanobis radius (iterated)."""
    m = np.ones(len(P), bool)
    for _ in range(it):
        S, mu = wcov(P[m], w[m]); Si = np.linalg.inv(S); Q = P - mu
        d2 = np.einsum("ij,jk,ik->i", Q, Si, Q)
        o = np.argsort(d2); c = np.cumsum(w[o]) / w.sum(); cut = d2[o][np.searchsorted(c, keep)]
        m = d2 <= cut
    S, mu = wcov(P[m], w[m]); return S, mu


def spheroid_D(S3):
    """S3: light-weighted covariance of (east", north", z pc) about the expansion centre. Closed-form distance (pc)
    for a spheroid of revolution, homologous: with r = 1"/206265, sky moments s (arcsec^2), the depth-sky covariance C
    (arcsec pc) and the depth variance Z (pc^2), and dS = s_maj - s_min:
      isotropic:  D = sqrt(Z / s_mean) / r
      prolate (symmetry axis projects on the sky MAJOR axis, inclination i to the sky):
                  b^2 = s_min D^2 r^2,  A cos^2 i = dS D^2 r^2,  C_maj D r = A cos i sin i,  Z = b^2 + A sin^2 i
                  => D = sqrt((Z - C_maj^2 / dS) / s_min) / r,  tan i = C_maj / (dS D r)
      oblate (the short symmetry axis projects on the sky MINOR axis):
                  D = sqrt((Z + C_min^2 / dS) / s_maj) / r,  tan i = -C_min / (dS D r)
    A prolate body puts the depth-sky covariance along the sky major axis, an oblate one along the minor axis: the
    data choose (model_test)."""
    r = 1 / 206265
    Ss = S3[:2, :2]; Cz = S3[:2, 2]; Z = float(S3[2, 2])
    ev, V = np.linalg.eigh(Ss); s_min, s_maj = (float(x) for x in ev); v_min, v_maj = V[:, 0], V[:, 1]
    pa_maj = math.degrees(math.atan2(v_maj[0], v_maj[1])) % 180       # east of north (x east, y north)
    C_maj, C_min = float(Cz @ v_maj), float(Cz @ v_min); dS = s_maj - s_min
    out = dict(sky_sd_major_arcsec=math.sqrt(s_maj), sky_sd_minor_arcsec=math.sqrt(s_min), z_sd_pc=math.sqrt(Z),
               pa_major_deg=pa_maj, cov_z_major=C_maj, cov_z_minor=C_min,
               corr_z_major=C_maj / math.sqrt(s_maj * Z), corr_z_minor=C_min / math.sqrt(s_min * Z),
               D_iso_pc=math.sqrt(Z / (0.5 * (s_maj + s_min))) / r, D_minor_axis_pc=math.sqrt(Z / s_min) / r,
               D_major_axis_pc=math.sqrt(Z / s_maj) / r)
    num = Z - C_maj ** 2 / dS
    if num > 0:
        D = math.sqrt(num / s_min) / r; ti = C_maj / (dS * D * r); i = math.degrees(math.atan(ti))
        b2 = s_min * (D * r) ** 2; A = dS * (D * r) ** 2 / math.cos(math.radians(i)) ** 2
        out["prolate"] = dict(D_pc=D, inclination_deg=i, b_pc=math.sqrt(b2), a_pc=math.sqrt(b2 + A), axis_ratio=math.sqrt((b2 + A) / b2))
    else:
        out["prolate"] = None
    num = Z + C_min ** 2 / dS
    D = math.sqrt(num / s_maj) / r; ti = -C_min / (dS * D * r); i = math.degrees(math.atan(ti))
    b2 = s_maj * (D * r) ** 2; A = -dS * (D * r) ** 2 / math.cos(math.radians(i)) ** 2
    out["oblate"] = dict(D_pc=D, inclination_deg=i, b_pc=math.sqrt(b2), a_pc=math.sqrt(max(b2 + A, 0.0)),
                         axis_ratio=math.sqrt(max(b2 + A, 0.0) / b2))
    return out


def distance(a):
    E = best_expansion(a.work)
    z = np.load(a.sitelle)
    L = (np.clip(z["flux_ha"], 0, None) + np.clip(z["flux_n2_6585"], 0, None) + np.clip(z["flux_s2_6718"], 0, None)
         + np.clip(z["flux_s2_6733"], 0, None)).astype(np.float64)
    v = z["v_kms"].astype(np.float64); ok = np.isfinite(v) & (L > 0)
    X, Y = cb.frame_std(z["ra"], z["dec"]); X, Y, v, L = X[ok], Y[ok], v[ok], L[ok]

    def run(tc, centre, weighting="light", keep=0.95, vc_mode="mid", sel=None):  # noqa: C901
        w = L if weighting == "light" else np.ones_like(L)
        vv, XX, YY = v, X, Y
        if sel is not None: vv, XX, YY, w = v[sel], X[sel], Y[sel], w[sel]
        vc = 0.5 * (cb.wq(vv, w, 0.1) + cb.wq(vv, w, 0.9)) if vc_mode == "mid" else cb.wq(vv, w, 0.5)
        Zpc = (vv - vc) * (T22 - tc) * YR_S / PC_KM
        P3 = np.c_[XX - centre[0], YY - centre[1], Zpc]
        S3, mu = trimmed_cov(P3, w, keep) if keep < 1 else wcov(P3, w)
        r = spheroid_D(S3); r["v_c"] = float(vc); r["mean"] = mu.tolist(); return r

    prim = run(E["t_conv"], E["centre"])
    # statistical error: block bootstrap over 15" sky cells
    cell = (np.floor((X - X.min()) / 15).astype(int) * 1000 + np.floor((Y - Y.min()) / 15).astype(int))
    uc, inv = np.unique(cell, return_inverse=True); members = [np.flatnonzero(inv == k) for k in range(len(uc))]
    rng = np.random.default_rng(31); boot = []
    for b in range(150):
        pick = rng.integers(0, len(uc), len(uc)); sel = np.concatenate([members[k] for k in pick])
        try:
            r = run(E["t_conv"], E["centre"], sel=sel)
            boot.append([r["D_iso_pc"], (r["prolate"] or {}).get("D_pc", np.nan), (r["prolate"] or {}).get("inclination_deg", np.nan),
                         r["oblate"]["D_pc"], r["corr_z_major"], r["corr_z_minor"], r["pa_major_deg"]])
        except Exception:
            pass
    B = np.array(boot)
    var = {"keep_0.90": run(E["t_conv"], E["centre"], keep=0.90), "keep_1.00": run(E["t_conv"], E["centre"], keep=1.0),
           "counts": run(E["t_conv"], E["centre"], weighting="count"), "vc_median": run(E["t_conv"], E["centre"], vc_mode="median"),
           "t_conv_plus": run(E["t_conv"] + E["t_err"], E["centre"]), "t_conv_minus": run(E["t_conv"] - E["t_err"], E["centre"])}
    pD = lambda r: (r["prolate"] or {}).get("D_pc", np.nan)
    sys_p = {"trim": 0.5 * abs(pD(var["keep_0.90"]) - pD(var["keep_1.00"])), "weighting": abs(pD(var["counts"]) - pD(prim)),
             "v_c": abs(pD(var["vc_median"]) - pD(prim)), "t_conv": 0.5 * abs(pD(var["t_conv_plus"]) - pD(var["t_conv_minus"]))}
    sys_i = {"trim": 0.5 * abs(var["keep_0.90"]["D_iso_pc"] - var["keep_1.00"]["D_iso_pc"]), "weighting": abs(var["counts"]["D_iso_pc"] - prim["D_iso_pc"]),
             "v_c": abs(var["vc_median"]["D_iso_pc"] - prim["D_iso_pc"]), "t_conv": 0.5 * abs(var["t_conv_plus"]["D_iso_pc"] - var["t_conv_minus"]["D_iso_pc"])}
    stat = dict(D_iso_sd=float(np.nanstd(B[:, 0])), D_prolate_sd=float(np.nanstd(B[:, 1])), incl_sd=float(np.nanstd(B[:, 2])),
                D_oblate_sd=float(np.nanstd(B[:, 3])), corr_major_sd=float(np.nanstd(B[:, 4])), corr_minor_sd=float(np.nanstd(B[:, 5])),
                pa_sd=float(np.nanstd(B[:, 6])))
    out = dict(state="EXTENDED (not blind)", expansion=E, primary=prim, variants=var, bootstrap=stat,
               systematics_prolate=sys_p, systematics_iso=sys_i,
               D_prolate_err=float(math.sqrt(stat["D_prolate_sd"] ** 2 + sum(v_ ** 2 for v_ in sys_p.values()))),
               D_iso_err=float(math.sqrt(stat["D_iso_sd"] ** 2 + sum(v_ ** 2 for v_ in sys_i.values()))),
               model_test=dict(note="prolate: the depth-sky covariance lies along the sky MAJOR axis; oblate: along the MINOR axis",
                               corr_major=prim["corr_z_major"], corr_major_sd=stat["corr_major_sd"],
                               corr_minor=prim["corr_z_minor"], corr_minor_sd=stat["corr_minor_sd"]))
    # what limits it: the distance against component brightness and signal-to-noise (count-weighted within each cut)
    snr = z["flux_ha"][ok] / np.maximum(np.asarray(z["ferr"], float)[ok][:, 0], 1e-30)
    study = {}
    for cut in (0, 5, 10, 20, 40):
        sel = snr > cut
        rl = run(E["t_conv"], E["centre"], sel=sel); rc = run(E["t_conv"], E["centre"], weighting="count", sel=sel)
        study[f"snr_gt_{cut}"] = dict(n=int(sel.sum()), light_iso=rl["D_iso_pc"], counts_iso=rc["D_iso_pc"],
                                      light_minor=rl["D_minor_axis_pc"], light_major=rl["D_major_axis_pc"])
    q = np.percentile(L, [25, 50, 75]); edges = [0, *q, np.inf]
    for i in range(4):
        sel = (L > edges[i]) & (L <= edges[i + 1])
        study[f"brightness_quartile_{i + 1}"] = dict(n=int(sel.sum()), counts_iso=run(E["t_conv"], E["centre"], weighting="count", sel=sel)["D_iso_pc"])
    out["brightness_study"] = study
    # with the VLBI distance as known: the line-of-sight extent against the two sky axes
    Dv = 1900.0; r = 1 / 206265
    out["with_vlbi_distance"] = dict(D_pc=Dv, depth_sd_pc=prim["z_sd_pc"], sky_major_sd_pc=prim["sky_sd_major_arcsec"] * Dv * r,
                                     sky_minor_sd_pc=prim["sky_sd_minor_arcsec"] * Dv * r,
                                     depth_over_minor=prim["z_sd_pc"] / (prim["sky_sd_minor_arcsec"] * Dv * r),
                                     major_over_minor=prim["sky_sd_major_arcsec"] / prim["sky_sd_minor_arcsec"])
    print(json.dumps({k: out[k] for k in ("D_prolate_err", "D_iso_err", "model_test")}, indent=1))
    print(json.dumps(study, indent=1)); print(json.dumps(out["with_vlbi_distance"], indent=1))
    print("primary:", json.dumps({k: prim[k] for k in prim if k not in ("mean",)}, indent=1))
    save(a.work, "distance", out)


# ---------------------------------------------------------------- (1) the image-to-image warp fit (no patches)
SCR = Path(__import__("os").environ.get("CRAB_SCRATCH", str(ROOT / "data")))   # the downloads (set CRAB_SCRATCH; see README)
EARLY = {   # line -> [(path glob, label)]: every whole-field narrow-band image of the [S II], [O III] and [O I] lines
    "f673n": [(str(SCR / "dl_hst8222" / "hst_08222_0*_wfpc2_f673n_wf_drz.fits"), "8222"),
              (str(SCR / "dl_fuA" / "hst_5206_04_wfpc2_pc_f673n_u24r04_drz.fits"), "5206"),
              (str(SCR / "dl_fuA" / "hst_5354_04_wfpc2_pc_f673n_u2bx04_drz.fits"), "5354")],
    "f502n": [(str(SCR / "dl_ext_8222" / "hst_8222_0*_wfpc2_pc_f502n_*_drz.fits"), "8222"),
              (str(SCR / "dl_fuA" / "hst_5206_02_wfpc2_pc_f502n_u24r02_drz.fits"), "5206"),
              (str(SCR / "dl_fuA" / "hst_5354_03_wfpc2_pc_f502n_u2bx03_drz.fits"), "5354")],
    "f631n": [(str(SCR / "dl_ext_8222" / "hst_8222_0*_wfpc2_pc_f631n_*_drz.fits"), "8222"),
              (str(SCR / "dl_fuA" / "hst_5206_03_wfpc2_pc_f631n_u24r03_drz.fits"), "5206")],
}
LATE = {"f673n": str(SCR / "dl_hst17500" / "if850?040_drc.fits"), "f502n": str(SCR / "dl_ext_17500" / "if850?030_drc.fits"),
        "f631n": str(SCR / "dl_ext_17500" / "if850?050_drc.fits")}


def _reg(path, gaia, cache):
    k = Path(path).name
    if k not in cache:
        cb.SCALE_FROM_DET = True                    # the pixel scale from det(CD) (the bug found in Follow-up A, fixed)
        r = cb.register(path, gaia)
        cache[k] = r if r else {"failed": True}
        print("registered", k, (r or {}).get("n"), round((r or {}).get("rms_arcsec", -1), 4), flush=True)
    r = cache[k]
    return None if r.get("failed") or r["n"] < 8 or r["rms_arcsec"] > 0.05 else r


def build_line(line, gaia, cache, work, hp_sig):
    """The early images and the 2024 mosaic of one line on the common frame, high-passed at hp_sig arcsec."""
    cb.SCALE_FROM_DET = True; cb.HP_SIG = hp_sig
    early = []
    for pat, lab in EARLY[line]:
        for p in sorted(glob.glob(pat)):
            r = _reg(p, gaia, cache)
            if r: early.append(r)
    late = [r for r in (_reg(p, gaia, cache) for p in sorted(glob.glob(LATE[line]))) if r]
    if not early or not late: return None
    sig = float(np.median([r["star_sigma_px"] * r["pix_arcsec"] for r in early]))
    mf = Path(work) / f"mos_{line}_hp{hp_sig:g}.npz"
    if mf.exists():
        z = np.load(mf); M = dict(box=tuple(int(x) for x in z["box"]), hp=z["hp"], ok=z["ok"], epoch=z["epoch"], mask=z["mask"])
    else:
        parts = [(cb.on_frame(r, smooth_to=sig), r["epoch"]) for r in late]
        i0 = min(p[0][0][0] for p in parts); i1 = max(p[0][0][1] for p in parts)
        j0 = min(p[0][0][2] for p in parts); j1 = max(p[0][0][3] for p in parts)
        acc = np.zeros((j1 - j0, i1 - i0)); cnt = np.zeros_like(acc); ep = np.zeros_like(acc)
        for (box, V, ok), e in parts:
            sl = (slice(box[2] - j0, box[3] - j0), slice(box[0] - i0, box[1] - i0))
            acc[sl] += np.where(ok, V, 0); cnt[sl] += ok; ep[sl] += np.where(ok, e, 0)
        ok = cnt > 0; V = np.where(ok, acc / np.maximum(cnt, 1), 0); E = np.where(ok, ep / np.maximum(cnt, 1), 0)
        box = (i0, i1, j0, j1)
        M = dict(box=box, hp=cb.hpass(V, ok), ok=ok, epoch=E.astype(np.float32),
                 mask=cb.star_mask_frame(gaia, [float(np.mean([r["epoch"] for r in late]))], box))
        np.savez_compressed(mf, box=np.array(box), hp=M["hp"], ok=M["ok"], epoch=M["epoch"], mask=M["mask"])
    E_ = []
    for r in early:
        ef = Path(work) / f"early_{Path(r['file']).stem}_hp{hp_sig:g}.npz"
        if ef.exists():
            z = np.load(ef); box = tuple(int(x) for x in z["box"]); hp, ok, mask = z["hp"], z["ok"], z["mask"]
        else:
            box, V, ok = cb.on_frame(r)
            hp = cb.hpass(V, ok)
            mask = cb.star_mask_frame(gaia, [r["epoch"], float(np.mean([q["epoch"] for q in late]))], box)
            np.savez_compressed(ef, box=np.array(box), hp=hp, ok=ok, mask=mask)
        prog = Path(r["file"]).name.split("_")[1].lstrip("0")
        E_.append(dict(name=Path(r["file"]).name, prog=prog, line=line, t1=r["epoch"], box=box, hp=hp, ok=ok & ~mask))
    return dict(line=line, early=E_, M=M, sig=sig)


def _pixels(e, rmin, stride, region=None):
    i0, i1, j0, j1 = e["box"]
    jj, ii = np.mgrid[j0:j1:stride, i0:i1:stride]
    sub = e["ok"][::stride, ::stride]; A = e["hp"][::stride, ::stride]
    X, Y = cb.frame_xy(ii + 0.0, jj + 0.0)
    PX, PY = cb.frame_std(*cb.PSR)
    m = sub & (np.hypot(X - PX, Y - PY) >= rmin) & (A != 0)
    if region is not None:
        m &= region[jj, ii]
    return X[m].astype(np.float64), Y[m].astype(np.float64), A[m].astype(np.float64)


def warp_fit(datasets, theta0=(1100.0, 10.27, -2.15, 0.0), rotation=True, rmin=40.0, stride=1, block=20.0, it=60, huber=3.0,
             select=None, region=None):
    """Fit early = g_k * late(warp(X)) + b_k over every valid pixel of every early image, jointly.
    warp(X) = c + (1 + k)(X - c) + rho dt J (X - c), k = dt / (t1 - t_conv), dt = t2 - t1, J = 90 deg rotation.
    Gauss-Newton with analytic derivatives (the late image's gradient); gains and offsets solved per image at each
    step; Huber-weighted residuals; the covariance cluster-robust over `block` arcsec sky blocks (per line)."""
    from scipy import ndimage as nd
    th = np.array(theta0 if rotation else theta0[:3], float)
    imgs = []
    for D in datasets:
        M = D["M"]; I0, I1, J0, J1 = M["box"]
        Mv = M["hp"].astype(np.float64); Mok = (M["ok"] & ~M["mask"]).astype(np.float32)
        Gy, Gx = np.gradient(Mv)                       # per frame pixel
        for e in D["early"]:
            if select and not select(e): continue
            X, Y, A = _pixels(e, rmin, stride, region)
            if len(A) < 1000: continue
            blk = (np.floor(X / block).astype(np.int64) * 100003 + np.floor(Y / block).astype(np.int64))
            ci = X / cb.PIX + cb.NG / 2 - I0; cj = Y / cb.PIX + cb.NG / 2 - J0
            t2 = nd.map_coordinates(M["epoch"], [cj, ci], order=0, cval=0)
            imgs.append(dict(e=e, X=X, Y=Y, A=A, blk=blk, Mv=Mv, Mok=Mok, Gx=Gx, Gy=Gy, t2=t2, I0=I0, J0=J0, line=D["line"]))
    if not imgs: return None
    npar = 4 if rotation else 3
    for itn in range(it):
        H = np.zeros((npar, npar)); s = np.zeros(npar); per = []
        scores = {}; nall = 0
        tc, cx, cy = th[:3]; rho = th[3] if rotation else 0.0
        for d in imgs:
            X, Y = d["X"], d["Y"]; t1 = d["e"]["t1"]
            dt = np.where(d["t2"] > 0, d["t2"] - t1, np.nan)
            k = dt / (t1 - tc); rx, ry = X - cx, Y - cy
            Xp = cx + (1 + k) * rx - rho * dt * ry; Yp = cy + (1 + k) * ry + rho * dt * rx
            ci = Xp / cb.PIX + cb.NG / 2 - d["I0"]; cj = Yp / cb.PIX + cb.NG / 2 - d["J0"]
            ci = np.nan_to_num(ci, nan=-10.0); cj = np.nan_to_num(cj, nan=-10.0)
            okm = (nd.map_coordinates(d["Mok"], [cj, ci], order=0, cval=0) > 0.5) & np.isfinite(dt)
            if okm.sum() < 500: continue
            Mv = nd.map_coordinates(d["Mv"], [cj, ci], order=1, cval=0)
            gx = nd.map_coordinates(d["Gx"], [cj, ci], order=1, cval=0) / cb.PIX
            gy = nd.map_coordinates(d["Gy"], [cj, ci], order=1, cval=0) / cb.PIX
            A = d["A"]
            G = np.c_[Mv[okm], np.ones(okm.sum())]
            g, b = np.linalg.lstsq(G, A[okm], rcond=None)[0]
            r = A - g * Mv - b
            sig = 1.4826 * np.median(np.abs(r[okm] - np.median(r[okm])))
            u = np.abs(r) / max(sig, 1e-12); w = np.where(u <= huber, 1.0, huber / np.maximum(u, 1e-12)) / sig ** 2
            w = np.where(okm, w, 0.0); dt0 = np.nan_to_num(dt)
            dk = dt0 / (t1 - tc) ** 2; k0 = np.nan_to_num(k)
            cols = [dk * (rx * gx + ry * gy), -k0 * gx - rho * dt0 * gy, rho * dt0 * gx - k0 * gy]
            if rotation: cols.append(dt0 * (-ry * gx + rx * gy))
            J = -g * np.stack(cols, 1)
            J[~okm] = 0.0; rr = np.where(okm, r, 0.0)
            Jw = J * w[:, None]
            H += Jw.T @ J; s += Jw.T @ rr
            sc = Jw[okm] * rr[okm, None]
            ub, inv = np.unique(d["blk"][okm], return_inverse=True)
            agg = np.zeros((len(ub), npar)); np.add.at(agg, inv, sc)
            for bk, v in zip(ub, agg):
                key = (d["line"], int(bk)); scores[key] = scores.get(key, 0) + v
            nall += int(okm.sum())
            per.append(dict(name=d["e"]["name"], line=d["line"], prog=d["e"]["prog"], t1=t1, n=int(okm.sum()), gain=float(g), sig=float(sig)))
        step = -np.linalg.solve(H, s)                         # Gauss-Newton: minimise sum w (r + J d)^2
        lim_ = np.array([3.0, 0.3, 0.3, 1e-5])[:npar]           # damped: the basin is ~+-30 yr, ~+-5" wide
        step = np.clip(step, -lim_, lim_)
        th = th + step
        if abs(step[0]) < 2e-3 and np.all(np.abs(step[1:3]) < 2e-4): break
    Hi = np.linalg.inv(H)
    Sc = np.array(list(scores.values())); meat = Sc.T @ Sc
    nb = len(Sc); cov_cl = Hi @ meat @ Hi * nb / max(nb - 1, 1)
    sd = np.sqrt(np.diag(cov_cl)); sd_formal = np.sqrt(np.diag(Hi))
    t1m = float(np.average([p["t1"] for p in per], weights=[p["n"] for p in per]))
    return dict(t_conv=float(th[0]), centre=[float(th[1]), float(th[2])], rho=float(th[3]) if rotation else 0.0,
                t_conv_sd=float(sd[0]), centre_sd=[float(sd[1]), float(sd[2])], rho_sd=float(sd[3]) if rotation else 0.0,
                centre_cov=cov_cl[1:3, 1:3].tolist(), t_conv_sd_formal=float(sd_formal[0]), n_pix=nall, n_blocks=nb,
                iterations=itn + 1, images=per, t1_mean=t1m)


def global_(a):
    work = Path(a.work); work.mkdir(parents=True, exist_ok=True)
    cf = work / "registrations_ext.json"; cache = json.loads(cf.read_text()) if cf.exists() else {}
    lines = a.lines.split(",")
    DS = {}
    for hp in (2.0, 1.0, 4.0):
        DS[hp] = [d for d in (build_line(L_, a.gaia, cache, work, hp) for L_ in lines) if d]
        cf.write_text(json.dumps(cache))
        print("built hp", hp, [(d["line"], len(d["early"])) for d in DS[hp]], flush=True)
    late_t = 2024.16
    P = warp_fit(DS[2.0])
    P["t_mid"] = float(P["t1_mean"] + 0.5 * (late_t - P["t1_mean"]))
    print("PRIMARY (all lines, all early epochs):", round(P["t_conv"], 2), "+-", round(P["t_conv_sd"], 2), "centre", np.round(P["centre"], 3), flush=True)
    V = {}
    V["hp_1"] = warp_fit(DS[1.0]); V["hp_4"] = warp_fit(DS[4.0])
    V["rmin_0"] = warp_fit(DS[2.0], rmin=0.0); V["rmin_80"] = warp_fit(DS[2.0], rmin=80.0)
    V["no_rotation"] = warp_fit(DS[2.0], rotation=False)
    V["l2_loss"] = warp_fit(DS[2.0], huber=1e9)
    V["block_40"] = warp_fit(DS[2.0], block=40.0)
    for L_ in lines: V["line_" + L_] = warp_fit(DS[2.0], select=lambda e, L_=L_: e["line"] == L_)
    V["epoch_2000"] = warp_fit(DS[2.0], select=lambda e: e["prog"] == "8222")
    V["epoch_1994_95"] = warp_fit(DS[2.0], select=lambda e: e["prog"] in ("5206", "5354"))
    for k_, v_ in V.items():
        if v_: print(f"{k_:16s} {v_['t_conv']:8.2f} +- {v_['t_conv_sd']:5.2f}  centre {np.round(v_['centre'], 3)}  n {v_['n_pix']}", flush=True)
    d = lambda k_: abs(V[k_]["t_conv"] - P["t_conv"]) if V.get(k_) else 0.0
    lt = [V["line_" + L_]["t_conv"] for L_ in lines if V.get("line_" + L_)]
    lt_sd = [V["line_" + L_]["t_conv_sd"] for L_ in lines if V.get("line_" + L_)]
    sysd = {"high_pass": 0.5 * abs(V["hp_1"]["t_conv"] - V["hp_4"]["t_conv"]),
            "synchrotron_cut": 0.5 * abs(V["rmin_0"]["t_conv"] - V["rmin_80"]["t_conv"]),
            "rotation_term": d("no_rotation"), "loss": d("l2_loss"),
            "line_spread": float(max(0.0, np.std(lt, ddof=1) ** 2 - np.mean(np.square(lt_sd)))) ** 0.5 if len(lt) > 1 else 0.0,
            "epoch_pair": 0.5 * abs(V["epoch_2000"]["t_conv"] - V["epoch_1994_95"]["t_conv"]) if V.get("epoch_1994_95") else 0.0,
            "registration_inherited": 1.65}
    t_sys = float(math.sqrt(sum(v_ ** 2 for v_ in sysd.values())))
    P["t_conv_sys"] = t_sys; P["systematics"] = sysd; P["t_conv_err"] = float(math.hypot(P["t_conv_sd"], t_sys))
    # curvature: a pair centred at t_mid gives t_mid - (t_mid - t_exp)/m; the two pairs' t_mid differ by ~3 yr, so for
    # m = 1.05 the expected difference is 3 (1 - 1/m) ~ 0.14 yr
    curv = None
    if V.get("epoch_1994_95"):
        tm94 = V["epoch_1994_95"]["t1_mean"] + 0.5 * (late_t - V["epoch_1994_95"]["t1_mean"])
        tm00 = V["epoch_2000"]["t1_mean"] + 0.5 * (late_t - V["epoch_2000"]["t1_mean"])
        curv = dict(t_mid_1994_95=tm94, t_mid_2000=tm00, measured_difference=V["epoch_2000"]["t_conv"] - V["epoch_1994_95"]["t_conv"],
                    difference_sd=math.hypot(V["epoch_2000"]["t_conv_sd"], V["epoch_1994_95"]["t_conv_sd"]),
                    expected_for_m_1_05=(tm00 - tm94) * (1 - 1 / 1.05))
    save(a.work, "global", dict(state="EXTENDED (not blind)", primary=P, variants=V, curvature=curv,
                                 registrations={k_: {q: v_[q] for q in ("epoch", "n", "rms_arcsec", "pix_arcsec")}
                                                for k_, v_ in cache.items() if not v_.get("failed")}))


# ---------------------------------------------------------------- (4) a photographic plate: POSS-I E (1951) against HST 2024
def plate_register(path, gaia_csv, epoch, order=3):
    """Stars on a DSS plate scan matched to Gaia at the plate's epoch; a cubic polynomial frame (X, Y arcsec) -> plate
    pixel, fitted with 3-sigma clipping. Returns the polynomial, the residual rms (arcsec) and the plate's star sigma."""
    from astropy.io import fits
    from astropy.wcs import WCS
    from scipy import ndimage as nd
    from scipy.spatial import cKDTree
    h = fits.open(path); im = h[0].data.astype(np.float64); w = WCS(h[0].header)
    ra, de, g, ruwe = cb.gaia(gaia_csv, epoch)
    sel = (g < 18.5) & (np.nan_to_num(ruwe, nan=9) < 1.4)
    ra, de = ra[sel], de[sel]
    X, Y = cb.frame_std(ra, de)
    px, py = w.all_world2pix(ra, de, 0)
    bg = im - nd.median_filter(im, size=15); sm = nd.gaussian_filter(bg, 1.0)
    H, W_ = im.shape
    rows = []
    for x0, y0, Xg, Yg in zip(px, py, X, Y):
        if not (8 < x0 < W_ - 8 and 8 < y0 < H - 8): continue
        xi, yi = int(round(x0)), int(round(y0))
        box = sm[yi - 4:yi + 5, xi - 4:xi + 5]
        if box.size != 81: continue
        jy, jx = np.unravel_index(np.argmax(box), box.shape)
        c = cb.centroid(bg, xi - 4 + jx, yi - 4 + jy, 3)
        if c is None: continue
        if np.hypot(c[0] - x0, c[1] - y0) > 4: continue
        rows.append((Xg, Yg, c[0], c[1], c[2]))
    R = np.array(rows)
    # exclude the nebula itself (stars on bright nebulosity centroid badly): > 200" from the centre
    far = np.hypot(R[:, 0] - 10, R[:, 1] + 2) > 200
    def design(x, y):
        s = 1 / 300.0; x = x * s; y = y * s
        cols = [np.ones_like(x), x, y, x * x, x * y, y * y, x ** 3, x * x * y, x * y * y, y ** 3]
        return np.stack(cols[:{1: 3, 2: 6, 3: 10}[order]], 1)
    keep = far.copy()
    for _ in range(8):
        A = design(R[keep, 0], R[keep, 1])
        qx = np.linalg.lstsq(A, R[keep, 2], rcond=None)[0]; qy = np.linalg.lstsq(A, R[keep, 3], rcond=None)[0]
        A_all = design(R[:, 0], R[:, 1]); ex = A_all @ qx - R[:, 2]; ey = A_all @ qy - R[:, 3]
        rr = np.hypot(ex, ey); s_ = 1.4826 * np.median(rr[keep])
        new = far & (rr < 3 * max(s_, 0.05))
        if (new == keep).all(): break
        keep = new
    scale = float(np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix)))) * 3600
    rms = float(np.sqrt(np.mean(ex[keep] ** 2 + ey[keep] ** 2) / 2)) * scale
    return dict(qx=qx.tolist(), qy=qy.tolist(), n=int(keep.sum()), rms_arcsec=rms, pix_arcsec=scale,
                star_sigma_arcsec=float(np.median(R[keep, 4])) * scale, im=im, design=design)


def plates(a):
    from astropy.io import fits
    from scipy import ndimage as nd
    work = Path(a.work)
    path = a.plate; hd = fits.open(path)[0].header
    from astropy.time import Time
    ep = Time(hd["DATE-OBS"].replace("T09:60:00", "T10:00:00")).decimalyear + float(hd.get("EXPOSURE", 0)) / 2 / 60 / 24 / 365.25
    reg = plate_register(path, a.gaia, ep)
    reg2 = plate_register(path, a.gaia, ep, order=2)
    print("plate", Path(path).name, "epoch", round(ep, 3), "stars", reg["n"], "rms", round(reg["rms_arcsec"], 3), "\"", "star sigma", round(reg["star_sigma_arcsec"], 2), flush=True)
    # the plate on a 0.5" frame grid (sub-grid of the 0.1" frame)
    step = 5; PIXP = cb.PIX * step
    lim = 300.0; n = int(2 * lim / PIXP)
    gX, gY = np.meshgrid((np.arange(n) + 0.5) * PIXP - lim, (np.arange(n) + 0.5) * PIXP - lim)
    def resample(rg):
        A = rg["design"](gX.ravel(), gY.ravel())
        ppx = (A @ np.array(rg["qx"])).reshape(gX.shape); ppy = (A @ np.array(rg["qy"])).reshape(gX.shape)
        P_ = nd.map_coordinates(rg["im"], [ppy, ppx], order=1, cval=np.nan); return np.nan_to_num(P_), np.isfinite(P_)
    P_, okp = resample(reg); P2_, okp2 = resample(reg2)
    # the modern image: HST 2024 F673N + F631N mosaics (raw, not high-passed) smoothed to the plate's resolution
    cb.SCALE_FROM_DET = True
    cf = work / "registrations_ext.json"; cache = json.loads(cf.read_text())
    late = [cache[Path(p).name] for L_ in ("f673n", "f631n") for p in sorted(glob.glob(LATE[L_])) if not cache.get(Path(p).name, {}).get("failed")]
    acc = np.zeros(gX.shape); cnt = np.zeros(gX.shape); epm = np.zeros(gX.shape)
    for r in late:
        box, V, ok = cb.on_frame(r, smooth_to=reg["star_sigma_arcsec"])
        i0, i1, j0, j1 = box
        # sample onto the 0.5" grid
        ci = gX / cb.PIX + cb.NG / 2 - i0; cj = gY / cb.PIX + cb.NG / 2 - j0
        v = nd.map_coordinates(V, [cj, ci], order=1, cval=0); o = nd.map_coordinates(ok.astype(np.float32), [cj, ci], order=0, cval=0) > 0.5
        sc = np.median(V[ok][V[ok] > 0]) if (V[ok] > 0).any() else 1.0
        acc += np.where(o, v, 0); cnt += o; epm += np.where(o, r["epoch"], 0)
    okm = cnt > 0; Mod = np.where(okm, acc / np.maximum(cnt, 1), 0); Mep = np.where(okm, epm / np.maximum(cnt, 1), 0)
    # star masks (Gaia at both epochs) and the pulsar; high-pass both at hp" (the plate resolves ~3")
    mask = np.zeros(gX.shape, bool)
    for e_ in (ep, 2024.16):
        ra, de, g, _ = cb.gaia(a.gaia, e_); X, Y = cb.frame_std(ra, de)
        rad = np.clip(2.0 + 0.8 * (18.5 - np.nan_to_num(g, nan=20)), 2.0, 12.0)
        for x_, y_, r_ in zip(X, Y, rad):
            if abs(x_) < lim and abs(y_) < lim:
                jj = int((y_ + lim) / PIXP); ii = int((x_ + lim) / PIXP); rr = int(r_ / PIXP) + 1
                ja, jb, ia, ib = max(0, jj - rr), min(n, jj + rr + 1), max(0, ii - rr), min(n, ii + rr + 1)
                if jb <= ja or ib <= ia: continue
                yy, xx = np.ogrid[ja:jb, ia:ib]; mask[ja:jb, ia:ib] |= (xx - ii) ** 2 + (yy - jj) ** 2 <= rr * rr
    PX, PY = cb.frame_std(*cb.PSR); mask |= np.hypot(gX - PX, gY - PY) < 8.0
    def hp(V, ok, s_arc):
        a_ = np.where(ok, V, 0.0); s = s_arc / PIXP
        lo = nd.gaussian_filter(a_, s) / np.maximum(nd.gaussian_filter(ok.astype(float), s), 1e-6); return np.where(ok, a_ - lo, 0.0)
    E = best_expansion(a.work); th0 = (1100.0, E["centre"][0], E["centre"][1])
    results = {}
    for hps in (4.0, 6.0, 10.0):
        Ph = hp(P_, okp, hps); Mh = hp(Mod, okm, hps)
        early = dict(name=Path(path).name, prog="POSS-I", line="E", t1=ep, box=None)
        # reuse warp_fit's machinery on the 0.5" grid: build a dataset whose frame pixel is PIXP
        res = plate_warp_fit(Ph, okp & ~mask, Mh, okm & ~mask, Mep, gX, gY, ep, PIXP, theta0=th0)
        results[f"hp_{hps:g}"] = res
        print(f"POSS-I E vs HST 2024, hp {hps}\": t_conv {res['t_conv']:.1f} +- {res['t_conv_sd']:.1f}  centre {np.round(res['centre'], 2)}  n {res['n_pix']}", flush=True)
    results["quadratic_plate_model"] = plate_warp_fit(hp(P2_, okp2, 6.0), okp2 & ~mask, hp(Mod, okm, 6.0), okm & ~mask, Mep, gX, gY, ep, PIXP, theta0=th0)
    results["free_centre"] = plate_warp_fit(hp(P_, okp, 6.0), okp & ~mask, hp(Mod, okm, 6.0), okm & ~mask, Mep, gX, gY, ep, PIXP, theta0=th0, free_centre=True)
    print("free centre:", round(results["free_centre"]["t_conv"], 1), np.round(results["free_centre"]["centre"], 2), flush=True)
    print("quadratic plate model:", round(results["quadratic_plate_model"]["t_conv"], 1), flush=True)
    prim = results["hp_6"]
    sysd = {"high_pass": 0.5 * abs(results["hp_4"]["t_conv"] - results["hp_10"]["t_conv"]),
            "plate_distortion_model": abs(results["quadratic_plate_model"]["t_conv"] - prim["t_conv"]),
            "centre": abs(results["free_centre"]["t_conv"] - prim["t_conv"])}
    prim["t_conv_sys"] = float(math.sqrt(sum(v ** 2 for v in sysd.values()))); prim["systematics"] = sysd
    prim["t_conv_err"] = float(math.hypot(prim["t_conv_sd"], prim["t_conv_sys"]))
    save(a.work, "plates", dict(state="EXTENDED (not blind)", plate=dict(file=Path(path).name, survey=hd.get("SURVEY"), plate_id=hd.get("PLATEID"),
                                                                          emulsion=hd.get("EMULSION"), epoch=ep, scan_pix_arcsec=reg["pix_arcsec"],
                                                                          stars=reg["n"], registration_rms_arcsec=reg["rms_arcsec"],
                                                                          star_sigma_arcsec=reg["star_sigma_arcsec"]),
                                 modern="HST WFC3 F673N + F631N 2024 (17500), smoothed to the plate", primary=prim, variants=results))


def plate_warp_fit(A_im, A_ok, M_im, M_ok, M_ep, gX, gY, t1, pixp, theta0=(1100.0, 10.27, -2.15), it=60, huber=3.0, block=40.0,
                   free_centre=False):
    """warp_fit for one early image on a regular grid of pixp arcsec (no rotation term). A coarse search over t_conv
    (normalised cross-correlation, centre held at theta0) starts damped Gauss-Newton steps (|d t_conv| <= 5 yr,
    |d centre| <= 0.5"); the centre is held at theta0 unless free_centre."""
    from scipy import ndimage as nd
    m = A_ok & (A_im != 0)
    X, Y, A = gX[m], gY[m], A_im[m]
    lim = -gX[0, 0] + 0.5 * pixp
    Gy, Gx = np.gradient(M_im)
    blk = np.floor(X / block).astype(np.int64) * 100003 + np.floor(Y / block).astype(np.int64)
    to_ij = lambda x, y: ((y + lim) / pixp - 0.5, (x + lim) / pixp - 0.5)
    jj0, ii0 = to_ij(X, Y); t2 = nd.map_coordinates(M_ep, [jj0, ii0], order=0, cval=0)
    dt = np.where(t2 > 0, t2 - t1, np.nan)
    Mok = M_ok.astype(np.float32)

    def sample(th):
        tc, cx, cy = th; k = dt / (t1 - tc); rx, ry = X - cx, Y - cy
        jj, ii = to_ij(np.nan_to_num(cx + (1 + k) * rx, nan=-1e4), np.nan_to_num(cy + (1 + k) * ry, nan=-1e4))
        okm = (nd.map_coordinates(Mok, [jj, ii], order=0, cval=0) > 0.5) & np.isfinite(dt)
        return k, rx, ry, jj, ii, okm

    def ncc(th):
        k, rx, ry, jj, ii, okm = sample(th)
        Mv = nd.map_coordinates(M_im, [jj, ii], order=1, cval=0)[okm]; a_ = A[okm]
        return float(np.corrcoef(a_, Mv)[0, 1])
    grid = np.arange(900.0, 1351.0, 10.0)
    cc = [ncc((tc, theta0[1], theta0[2])) for tc in grid]
    th = np.array([grid[int(np.argmax(cc))], theta0[1], theta0[2]], float)
    npar = 3 if free_centre else 1
    for itn in range(it):
        tc, cx, cy = th
        k, rx, ry, jj, ii, okm = sample(th)
        Mv = nd.map_coordinates(M_im, [jj, ii], order=1, cval=0)
        gx = nd.map_coordinates(Gx, [jj, ii], order=1, cval=0) / pixp; gy = nd.map_coordinates(Gy, [jj, ii], order=1, cval=0) / pixp
        g, b = np.linalg.lstsq(np.c_[Mv[okm], np.ones(okm.sum())], A[okm], rcond=None)[0]
        r = A - g * Mv - b; sig = 1.4826 * np.median(np.abs(r[okm] - np.median(r[okm])))
        u = np.abs(r) / sig; w = np.where(okm, np.where(u <= huber, 1.0, huber / np.maximum(u, 1e-12)) / sig ** 2, 0.0)
        dt0 = np.nan_to_num(dt); k0 = np.nan_to_num(k); dk = dt0 / (t1 - tc) ** 2
        cols = [dk * (rx * gx + ry * gy), -k0 * gx, -k0 * gy][:npar]
        J = -g * np.stack(cols, 1); J[~okm] = 0; rr = np.where(okm, r, 0.0)
        Jw = J * w[:, None]; H = Jw.T @ J; s = Jw.T @ rr
        step = -np.linalg.lstsq(H, s, rcond=None)[0]            # Gauss-Newton: minimise sum w (r + J d)^2
        step[0] = np.clip(step[0], -5, 5)
        if free_centre: step[1:] = np.clip(step[1:], -0.5, 0.5)
        th[:npar] = th[:npar] + step
        if abs(step[0]) < 1e-2 and (not free_centre or np.all(np.abs(step[1:]) < 1e-3)): break
    sc = Jw[okm] * rr[okm, None]; ub, inv = np.unique(blk[okm], return_inverse=True)
    agg = np.zeros((len(ub), npar)); np.add.at(agg, inv, sc)
    Hi = np.linalg.inv(H); cov = Hi @ (agg.T @ agg) @ Hi * len(ub) / max(len(ub) - 1, 1); sd = np.sqrt(np.diag(cov))
    return dict(t_conv=float(th[0]), centre=[float(th[1]), float(th[2])], t_conv_sd=float(sd[0]),
                centre_sd=[float(sd[1]), float(sd[2])] if free_centre else None, centre_fixed=not free_centre,
                t_conv_sd_formal=float(np.sqrt(Hi[0, 0])), n_pix=int(okm.sum()), n_blocks=int(len(ub)), iterations=itn + 1,
                gain=float(g), ncc_grid=dict(t=grid.tolist(), ncc=[float(c) for c in cc]), ncc_final=ncc(th),
                t1=float(t1), t_mid=float(t1 + 0.5 * (2024.16 - t1)))


def global_refine(a):
    """Post-hoc checks added after the first extended run (stated as such in the document): the two early epochs on
    the SAME sky (the 1994/95 footprint), and the Huber threshold bracket. Updates extended_global.json."""
    work = Path(a.work)
    cache = json.loads((work / "registrations_ext.json").read_text())
    DS = [d for d in (build_line(L_, a.gaia, cache, work, 2.0) for L_ in a.lines.split(",")) if d]
    G = json.loads((work / "extended_global.json").read_text()); P = G["primary"]; V = G["variants"]
    foot = np.zeros((cb.NG, cb.NG), bool)
    for D in DS:
        for e in D["early"]:
            if e["prog"] in ("5206", "5354"):
                i0, i1, j0, j1 = e["box"]; foot[j0:j1, i0:i1] |= e["ok"]
    from scipy import ndimage as nd
    foot = nd.binary_erosion(foot, iterations=20)
    th0 = (P["t_conv"], P["centre"][0], P["centre"][1], 0.0)
    V["same_sky_2000"] = warp_fit(DS, theta0=th0, select=lambda e: e["prog"] == "8222", region=foot)
    V["same_sky_1994_95"] = warp_fit(DS, theta0=th0, select=lambda e: e["prog"] in ("5206", "5354"), region=foot)
    V["huber_2"] = warp_fit(DS, theta0=th0, huber=2.0); V["huber_5"] = warp_fit(DS, theta0=th0, huber=5.0)
    for k_ in ("same_sky_2000", "same_sky_1994_95", "huber_2", "huber_5"):
        v_ = V[k_]; print(f"{k_:18s} {v_['t_conv']:8.2f} +- {v_['t_conv_sd']:5.2f}  centre {np.round(v_['centre'], 3)}  n {v_['n_pix']}", flush=True)
    s_ = P["systematics"]
    s_["loss"] = max(abs(V["huber_2"]["t_conv"] - P["t_conv"]), abs(V["huber_5"]["t_conv"] - P["t_conv"]))
    s_["l2_loss_reported_not_counted"] = abs(V["l2_loss"]["t_conv"] - P["t_conv"])
    s_.pop("epoch_pair", None)
    d_ss = V["same_sky_2000"]["t_conv"] - V["same_sky_1994_95"]["t_conv"]
    sd_ss = math.hypot(V["same_sky_2000"]["t_conv_sd"], V["same_sky_1994_95"]["t_conv_sd"])
    s_["epoch_pair_same_sky"] = 0.5 * abs(d_ss)
    s_["region_1994_field_vs_all"] = 0.0
    tot = math.sqrt(sum(v_ ** 2 for k_, v_ in s_.items() if k_ != "l2_loss_reported_not_counted"))
    P["t_conv_sys"] = tot; P["t_conv_err"] = math.hypot(P["t_conv_sd"], tot)
    tm94 = V["same_sky_1994_95"]["t1_mean"] + 0.5 * (2024.16 - V["same_sky_1994_95"]["t1_mean"])
    tm00 = V["same_sky_2000"]["t1_mean"] + 0.5 * (2024.16 - V["same_sky_2000"]["t1_mean"])
    G["curvature"] = dict(test="2000->2024 minus 1994/95->2024 on the same sky (the 1994/95 footprint)",
                          measured_difference=d_ss, difference_sd=sd_ss, t_mid_1994_95=tm94, t_mid_2000=tm00,
                          expected_for_m_1_05=(tm00 - tm94) * (1 - 1 / 1.05),
                          first_run_all_sky_difference=G.get("curvature", {}).get("measured_difference"))
    G["post_hoc"] = ["the same-sky epoch test replaced the all-sky epoch_pair term (spatial selection, not epoch)",
                     "the loss term is the Huber c = 2 / 5 bracket; the L2 fit is reported, not counted (outlier-driven)"]
    print("t_conv", round(P["t_conv"], 2), "stat", round(P["t_conv_sd"], 2), "sys", round(tot, 2), "->", round(P["t_conv_err"], 2), flush=True)
    print("same-sky epoch difference", round(d_ss, 2), "+-", round(sd_ss, 2), flush=True)
    save(a.work, "global", G)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); sp = ap.add_subparsers(dest="cmd")
    for name in ("global", "global_refine", "pulsar", "accel", "distance", "plates"):
        p = sp.add_parser(name); p.add_argument("--work", required=True)
        if name == "plates": p.add_argument("--gaia", required=True); p.add_argument("--plate", required=True)
        if name == "distance": p.add_argument("--sitelle", required=True)
        if name in ("global", "global_refine"): p.add_argument("--gaia", required=True); p.add_argument("--lines", default="f673n,f502n,f631n")
    a = ap.parse_args()
    {"pulsar": pulsar, "accel": accel, "distance": distance, "global": global_, "global_refine": global_refine, "plates": plates}[a.cmd](a)
