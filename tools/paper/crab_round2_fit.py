"""Crab Round 2 (EXTENDED, NOT BLIND): the convergence date from knots and from the blind patches, by three estimators.

Designed after unblinding; see docs/research/2026-12-02-crab-round2.md. Inputs: crab_round2_knots.py's knots_T*.json, the
blind analysis's unblinded patch rows and registrations (read-only), our 2022 SITELLE components (distance).

Estimators
  linear      crab_blind_age.fit_expansion: weighted least squares of displacement against position, d/dt = (x - c)/(t1 - t_c)
              + rotation, MAD clipping, an extra scatter tuned to chi2/dof = 1 (the blind primary's estimator).
  eiv         after Bietenholz & Nugent 2015 (MNRAS 454, 2416, Sect. 4): constant velocities from one point and date; the
              measured positions and displacements Gaussian about latent true values (errors in both), the true positions
              marginalised analytically (the model is linear in them). Added here: an intrinsic, non-homologous velocity
              scatter f_h |v| per axis (the f_h of the evidence cone), a floor s0 for errors the formal ones miss, and an
              outlier fraction q (a broad 1" component), because real matches include a few wrong ones. Priors as BN15
              where they overlap: t_c uniform 500-1500 CE; centre Gaussian, sigma 200", about the knots' mean position;
              plus rotation uniform +-1e-4 /yr, ln s0 uniform, f_h uniform 0-0.5, q uniform 0-0.5. Posterior by emcee.
  min_scatter crab_blind_age.min_scatter_date: the date at which positions moved back at their measured rates are least
              spread (the traditional estimator, which BN15 show is biased toward the present).
A simulation (knot positions and errors as measured, truth = the eiv fit) measures each estimator's bias.

Usage: python -I tools/paper/crab_round2_fit.py --work DIR --blindwork DIR --sitelle NPZ --out JSON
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

PRIMARY = dict(T=17, snr=8.0, ncc=0.7, rpsr=40.0)
SIG_POS = 0.02            # arcsec: a knot's position error at t1 (centroid ~0.01" plus registration 0.009-0.016")


def arrays(R):
    X = np.array([[r["X"], r["Y"]] for r in R]); D = np.array([[r["dx"], r["dy"]] for r in R])
    E = np.array([[r["ex"], r["ey"]] for r in R]); t1 = np.array([r["t1"] for r in R]); dt = np.array([r["t2"] for r in R]) - t1
    return X, D, E, t1, dt


# ---------------------------------------------------------------- errors-in-variables (BN15-style) likelihood
def eiv_loglike(p, X, D, E, t1, dt, c0, sig_pos=SIG_POS, flat=False):
    tc, cx, cy, rho, lns0, fh, q = p
    if not (500 < tc < 1500 and -1e-4 < rho < 1e-4 and -12 < lns0 < 1 and 0 <= fh < 0.5 and 0 <= q < 0.5): return -np.inf
    k = 1.0 / (t1 - tc)
    rx, ry = X[:, 0] - cx, X[:, 1] - cy
    mx = dt * (k * rx - rho * ry); my = dt * (k * ry + rho * rx)           # displacement of the latent position's model
    v2 = mx ** 2 + my ** 2
    s0 = math.exp(lns0)
    var_p = sig_pos ** 2 * dt ** 2 * (k ** 2 + rho ** 2)                    # the position error propagated (errors in x)
    vx = E[:, 0] ** 2 + s0 ** 2 + fh ** 2 * v2 + var_p
    vy = E[:, 1] ** 2 + s0 ** 2 + fh ** 2 * v2 + var_p
    rrx, rry = D[:, 0] - mx, D[:, 1] - my
    g = -0.5 * (rrx ** 2 / vx + np.log(2 * np.pi * vx) + rry ** 2 / vy + np.log(2 * np.pi * vy))
    bo = 1.0 ** 2
    b = -0.5 * ((rrx ** 2 + rry ** 2) / bo + 2 * np.log(2 * np.pi * bo))
    ll = np.logaddexp(np.log1p(-q) + g, np.log(q + 1e-300) + b).sum()
    if flat: return ll
    lp = -0.5 * ((cx - c0[0]) ** 2 + (cy - c0[1]) ** 2) / 200.0 ** 2
    return ll + lp


def eiv_fit(R, steps=12000, walkers=32, seed=3, mcmc=True, p0=None):
    import emcee
    from scipy.optimize import minimize
    X, D, E, t1, dt = arrays(R); c0 = X.mean(0)
    if p0 is None:
        lin = cb.fit_expansion(R, n_boot=2) if len(R) > 20 else None
        p0 = np.array([lin["t_conv"] if lin else 1100.0, *(lin["centre"] if lin else c0), 0.0, math.log(0.03), 0.02, 0.02])
    nll = lambda p: -eiv_loglike(p, X, D, E, t1, dt, c0)
    best = minimize(nll, p0, method="Nelder-Mead", options=dict(maxiter=20000, maxfev=20000, xatol=1e-6, fatol=1e-4))
    best = minimize(nll, best.x, method="Nelder-Mead", options=dict(maxiter=20000, maxfev=20000, xatol=1e-7, fatol=1e-5))
    out = dict(ml=best.x.tolist(), n=len(R))
    if not mcmc: return out
    rng = np.random.default_rng(seed)
    scale = np.array([2.0, 0.3, 0.3, 1e-6, 0.05, 0.003, 0.003])
    pos = best.x + scale * rng.standard_normal((walkers, 7))
    pos[:, 5] = np.abs(pos[:, 5]); pos[:, 6] = np.abs(pos[:, 6])
    s = emcee.EnsembleSampler(walkers, 7, lambda p: eiv_loglike(p, X, D, E, t1, dt, c0))
    s.run_mcmc(pos, steps, progress=False)
    ch = s.get_chain(discard=steps // 3, thin=10, flat=True)
    names = ["t_conv", "cx", "cy", "rho", "ln_s0", "f_h", "q"]
    out["post"] = {n: dict(median=float(np.median(ch[:, i])), sd=float(np.std(ch[:, i])),
                           p16=float(np.percentile(ch[:, i], 16)), p84=float(np.percentile(ch[:, i], 84))) for i, n in enumerate(names)}
    try: out["tau"] = s.get_autocorr_time(quiet=True).tolist()
    except Exception: out["tau"] = None
    out["acceptance"] = float(np.mean(s.acceptance_fraction))
    return out


# ---------------------------------------------------------------- registration variant (as the blind run's, re-implemented)
def reg_correction(rows, REG, kind):
    from astropy.wcs import WCS
    w2024 = [k for k in REG if k.startswith("if85") and REG[k]["n"] >= 8]
    Wc = {}; out = []
    def wcs(k):
        if k not in Wc:
            h, kk, *_ = cb.open_hst(REG[k]["file"]); Wc[k] = WCS(h[kk].header, h)
        return Wc[k]
    for r in rows:
        k1 = r["tag"]
        if "T_" + kind not in REG[k1]: continue
        p1 = cb.frame_to_pix(REG[k1], wcs(k1), np.array([r["X"]]), np.array([r["Y"]]))
        X1v = cb.pix_to_frame(REG[k1], wcs(k1), *p1, kind=kind)
        X2 = (r["X"] + r["dx"], r["Y"] + r["dy"]); best = None
        for k2 in w2024:
            if "T_" + kind not in REG[k2]: continue
            px, py = cb.frame_to_pix(REG[k2], wcs(k2), np.array([X2[0]]), np.array([X2[1]]))
            H_, W_ = wcs(k2).pixel_shape[1], wcs(k2).pixel_shape[0]
            edge = min(px[0], py[0], W_ - px[0], H_ - py[0])
            if best is None or edge > best[0]: best = (edge, k2, px, py)
        if best is None or best[0] < 0: continue
        X2v = cb.pix_to_frame(REG[best[1]], wcs(best[1]), best[2], best[3], kind=kind)
        d1 = (X1v[0][0] - r["X"], X1v[1][0] - r["Y"]); d2 = (X2v[0][0] - X2[0], X2v[1][0] - X2[1])
        q = dict(r); q["dx"] = r["dx"] + (d2[0] - d1[0]); q["dy"] = r["dy"] + (d2[1] - d1[1]); out.append(q)
    return out


# ---------------------------------------------------------------- bias simulation
def simulate(R, truth, n_sim=60, seed=11):
    from scipy.optimize import minimize_scalar
    X, D, E, t1, dt = arrays(R)
    tc, cx, cy, rho, lns0, fh, q = truth
    rng = np.random.default_rng(seed); res = dict(linear=[], eiv=[], min_scatter=[])
    for s in range(n_sim):
        k = 1 / (t1 - tc); rx, ry = X[:, 0] - cx, X[:, 1] - cy
        mx = dt * (k * rx - rho * ry); my = dt * (k * ry + rho * rx); v = np.hypot(mx, my)
        sx = np.sqrt(E[:, 0] ** 2 + math.exp(lns0) ** 2 + (fh * v) ** 2); sy = np.sqrt(E[:, 1] ** 2 + math.exp(lns0) ** 2 + (fh * v) ** 2)
        Dx = mx + sx * rng.standard_normal(len(X)); Dy = my + sy * rng.standard_normal(len(X))
        out = rng.random(len(X)) < q; Dx[out] += rng.standard_normal(out.sum()); Dy[out] += rng.standard_normal(out.sum())
        Xm = X + SIG_POS * rng.standard_normal(X.shape)                     # the measured positions
        Rs = [dict(r, X=float(Xm[i, 0]), Y=float(Xm[i, 1]), Xg=float(Xm[i, 0]), Yg=float(Xm[i, 1]), dx=float(Dx[i]), dy=float(Dy[i]))
              for i, r in enumerate(R)]
        res["linear"].append(cb.fit_expansion(Rs, n_boot=2)["t_conv"])
        res["eiv"].append(eiv_fit(Rs, mcmc=False, p0=np.array(truth))["ml"][0])
        V = np.c_[Dx, Dy] / dt[:, None]
        def spread(t):
            Q = Xm + (t - t1)[:, None] * V; return float(((Q - Q.mean(0)) ** 2).sum(1).mean())
        res["min_scatter"].append(float(minimize_scalar(spread, bounds=(500, 1950), method="bounded").x))
    return {k: dict(mean_bias=float(np.mean(v) - tc), sd=float(np.std(v)), n=len(v)) for k, v in res.items()}


def select(rows, T, snr, ncc, rpsr):
    return [r for r in rows if r["snr"] >= snr and r["ncc"] >= ncc and r["ncc_back"] >= ncc and r["rpsr"] >= rpsr]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", required=True); ap.add_argument("--blindwork", required=True)
    ap.add_argument("--sitelle", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--nsim", type=int, default=60)
    ap.add_argument("--fua", default=str(Path(__file__).resolve().parents[2] / "results/crab_blind_age_followup_a_unblinded.json"))
    a = ap.parse_args()
    work = Path(a.work)
    K = {int(p.stem.split("_T")[1]): json.loads(p.read_text()) for p in work.glob("knots_T*.json")}
    REG = json.loads((Path(a.blindwork) / "registrations.json").read_text())
    P = PRIMARY
    prim = select(K[P["T"]]["rows"], **P)
    print("primary knots", len(prim), "of", len(K[P["T"]]["rows"]), flush=True)
    out = dict(state="EXTENDED, NOT BLIND (Round 2, designed after unblinding)", primary_selection=P, prior=K[P["T"]]["prior"],
               n_knots_raw={str(t): K[t]["n_raw"] for t in K}, n_knots_kept={str(t): len(K[t]["rows"]) for t in K})
    lin = cb.fit_expansion(prim, n_boot=300)
    out["knots_linear"] = {k: lin[k] for k in ("n", "n_all", "t_conv", "t_conv_sd", "centre", "centre_sd", "rho", "rho_sd", "extra_scatter", "t1_mean", "dt_mean")}
    print("knots linear", round(lin["t_conv"], 2), "+-", round(lin["t_conv_sd"], 2), flush=True)
    eiv = eiv_fit(prim)
    out["knots_eiv"] = eiv
    print("knots eiv", eiv["post"]["t_conv"], "f_h", eiv["post"]["f_h"], flush=True)
    ms = cb.min_scatter_date(prim)
    out["knots_min_scatter"] = ms
    # variants (systematics), linear estimator, as the blind budget
    V = {}
    def lin_t(rows): f = cb.fit_expansion(rows, n_boot=100); return dict(t_conv=f["t_conv"], t_conv_sd=f["t_conv_sd"], n=f["n"], centre=f["centre"])
    for snr in (6.0, 12.0): V[f"snr_{snr:g}"] = lin_t(select(K[P["T"]]["rows"], P["T"], snr, P["ncc"], P["rpsr"]))
    for ncc in (0.6, 0.8): V[f"ncc_{ncc:g}"] = lin_t(select(K[P["T"]]["rows"], P["T"], P["snr"], ncc, P["rpsr"]))
    for T in sorted(K):
        if T != P["T"]: V[f"template_{T}"] = lin_t(select(K[T]["rows"], T, P["snr"], P["ncc"], P["rpsr"]))
    for rp in (0.0, 80.0): V[f"pulsar_cut_{rp:g}"] = lin_t(select(K[P["T"]]["rows"], P["T"], P["snr"], P["ncc"], rp))
    f = cb.fit_expansion(prim, weights="equal", n_boot=100); V["equal_weights"] = dict(t_conv=f["t_conv"], t_conv_sd=f["t_conv_sd"], n=f["n"])
    f = cb.fit_expansion(prim, rotation=False, n_boot=100); V["no_rotation"] = dict(t_conv=f["t_conv"], t_conv_sd=f["t_conv_sd"], n=f["n"])
    ra = reg_correction(prim, REG, "aff"); V["reg_affine"] = lin_t(ra)
    rp2 = reg_correction(prim, REG, "poly2")
    if len(rp2) > 50: V["reg_poly2"] = lin_t(rp2)
    out["knot_variants"] = V
    t0 = lin["t_conv"]; dd = lambda k: abs(V[k]["t_conv"] - t0)
    half = lambda ks: 0.5 * (max([t0] + [V[k]["t_conv"] for k in ks]) - min([t0] + [V[k]["t_conv"] for k in ks]))
    sysd = {"detection_threshold": half(["snr_6", "snr_12"]), "correlation_cut": half(["ncc_0.6", "ncc_0.8"]),
            "template_size": half([k for k in V if k.startswith("template_")]),
            "synchrotron_cut": half(["pulsar_cut_0", "pulsar_cut_80"]), "weighting": dd("equal_weights"),
            "rotation_term": dd("no_rotation"), "registration": max(dd(k) for k in ("reg_affine", "reg_poly2") if k in V),
            "estimator": 0.5 * abs(eiv["post"]["t_conv"]["median"] - t0)}
    # which knots: the date depends on the population measured (found here; not in the blind budget). Half the range
    # over S/N quartiles, and the equal-weight mean over six 60-degree position-angle sectors against the global fit
    base = [r for r in K[P["T"]]["rows"] if r["ncc"] >= P["ncc"] and r["ncc_back"] >= P["ncc"] and r["rpsr"] >= P["rpsr"]]
    snr = np.array([r["snr"] for r in base]); qs = np.percentile(snr, [0, 25, 50, 75, 100]); pop = []
    for i in range(4):
        f = cb.fit_expansion([r for r, v in zip(base, snr) if qs[i] <= v <= qs[i + 1]], n_boot=100)
        pop.append(dict(snr=[float(qs[i]), float(qs[i + 1])], t_conv=f["t_conv"], t_conv_sd=f["t_conv_sd"], n=f["n"]))
    c = np.array(lin["centre"]); sec = []
    PA = np.degrees(np.arctan2([r["X"] - c[0] for r in prim], [r["Y"] - c[1] for r in prim])) % 360
    for a0 in range(0, 360, 60):
        f = cb.fit_expansion([r for r, p in zip(prim, PA) if a0 <= p < a0 + 60], n_boot=100)
        sec.append(dict(pa=[a0, a0 + 60], t_conv=f["t_conv"], t_conv_sd=f["t_conv_sd"], n=f["n"]))
    R = np.array([math.hypot(r["X"] - c[0], r["Y"] - c[1]) for r in prim]); qr = np.percentile(R, [0, 25, 50, 75, 100]); rad = []
    for i in range(4):
        f = cb.fit_expansion([r for r, v in zip(prim, R) if qr[i] <= v <= qr[i + 1]], n_boot=100)
        rad.append(dict(r=[float(qr[i]), float(qr[i + 1])], t_conv=f["t_conv"], t_conv_sd=f["t_conv_sd"], n=f["n"]))
    out["knot_population"] = dict(snr_quartiles=pop, pa_sectors=sec, radius_quartiles=rad)
    sysd["knot_population_snr"] = 0.5 * (max(p["t_conv"] for p in pop) - min(p["t_conv"] for p in pop))
    sysd["sector_weighting"] = abs(float(np.mean([q["t_conv"] for q in sec])) - t0)
    out["knot_systematics"] = sysd; out["knot_t_conv_sys"] = float(math.sqrt(sum(v ** 2 for v in sysd.values())))
    print("knot systematics", {k: round(v, 2) for k, v in sysd.items()}, "total", round(out["knot_t_conv_sys"], 2), flush=True)
    # the blind patches by the same three estimators
    prow = json.loads((Path(a.blindwork) / "patch_rows_unblinded.json").read_text())
    PX, PY = cb.frame_std(*cb.PSR)
    pr = [r for r in prow["20.0"] if math.hypot(r["X"] - PX, r["Y"] - PY) >= 40.0]
    pl = cb.fit_expansion(pr, n_boot=300)
    out["patches_linear"] = {k: pl[k] for k in ("n", "t_conv", "t_conv_sd", "centre", "centre_sd", "extra_scatter")}
    out["patches_eiv"] = eiv_fit(pr)
    out["patches_min_scatter"] = cb.min_scatter_date([r for r, k in zip(pr, pl["kept"]) if k])
    print("patches: linear", round(pl["t_conv"], 2), "eiv", out["patches_eiv"]["post"]["t_conv"], "min", out["patches_min_scatter"], flush=True)
    # bias simulation (truth = the knots' eiv fit)
    truth = [eiv["post"][n]["median"] for n in ("t_conv", "cx", "cy", "rho", "ln_s0", "f_h", "q")]
    out["bias_simulation"] = dict(truth=truth, results=simulate(prim, truth, n_sim=a.nsim))
    print("bias", out["bias_simulation"]["results"], flush=True)
    # distance with the knots' date and centre (expansion parallax, as the blind's)
    for nm, tc, c in (("knots_linear", lin["t_conv"], lin["centre"]),
                      ("knots_eiv", eiv["post"]["t_conv"]["median"], [eiv["post"]["cx"]["median"], eiv["post"]["cy"]["median"]])):
        dist = cb.distance(a.sitelle, c, tc, 1.0)
        out.setdefault("distance", {})[nm] = {k: dist[k] for k in ("D_iso_pc", "D_minor_pc", "D_major_pc", "shape_test_pass", "ks_z_min", "ks_sky_max")}
    # aside: the pulsar traced back to the knots' centre (centre error: statistical plus the variants' spread)
    FA = json.loads(Path(a.fua).read_text())
    t0p = FA["t0"]; P0 = np.array([FA["motion_similarity"]["X"]["pos"], FA["motion_similarity"]["Y"]["pos"]])
    P0sd = np.array([FA["motion_similarity"]["X"]["pos_sd"], FA["motion_similarity"]["Y"]["pos_sd"]])
    cv = np.array([v["centre"] for v in V.values() if "centre" in v] + [[eiv["post"]["cx"]["median"], eiv["post"]["cy"]["median"]]])
    csd = np.hypot(np.array(lin["centre_sd"]), cv.std(0)); cl = np.array(lin["centre"])
    mot = {"VLBI (Lin et al. 2023)": ([-11.34, 2.65], [0.06, 0.14]), "Gaia DR3": ([-11.51, 2.30], [0.10, 0.06]),
           "ours, Follow-up A (stat+sys)": (FA["mu_mas_yr"], list(np.hypot(FA["mu_stat"], FA["mu_sys"])))}
    rng = np.random.default_rng(5); N = 200000; tb = {}
    for k, (mu, sd) in mot.items():
        M = (np.array(mu) + np.array(sd) * rng.standard_normal((N, 2))) / 1000
        C = cl + csd * rng.standard_normal((N, 2)); Pp = P0 + P0sd * rng.standard_normal((N, 2))
        d = Pp - C; tt = t0p - (d * M).sum(1) / (M * M).sum(1); mn = np.hypot(*(d + M * (tt - t0p)[:, None]).T)
        tb[k] = dict(t_birth=float(np.median(tt)), sd=float(np.std(tt)), closest_arcsec=float(np.median(mn)), closest_sd=float(np.std(mn)),
                     sigma_from_1054=float((np.median(tt) - 1054) / np.std(tt)))
    out["pulsar_traceback_to_knot_centre"] = dict(centre=cl.tolist(), centre_sd=csd.tolist(), results=tb,
        caveat="A homologous fit's centre is where the ejecta's centre of mass was at the convergence date: a systemic proper motion V of the nebula moves it by V (t_conv - 1054) from the explosion site, and direction-dependent acceleration can shift it too. Not a clean age.")
    print("pulsar to knot centre", {k: (round(v["t_birth"], 1), round(v["sd"], 1)) for k, v in tb.items()}, flush=True)
    Path(a.out).write_text(json.dumps(out, indent=1))
    print("written", a.out)


if __name__ == "__main__":
    main()
