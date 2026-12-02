"""POST-UNBLINDING robustness checks on the blind Crab convergence date (NOT BLIND; requested by a referee, Dec 2 2026).

Everything here was designed after the blind result (1099.6 +- 2.3 +- 7.9 CE) was known. It changes nothing in the frozen
analysis (crab_blind_age.py, imported unmodified) or in the archived blind results; it only adds checks.

    python -I tools/paper/crab_robustness.py --work <blind work dir> --gaia <gaia.csv> [--cache DIR] [--jobs 8]

Checks (all on the frozen measurement unless said otherwise):
  1. sectors   t_conv in 8 position-angle sectors (45 deg, centred on PA 0, 45, ..) and 3 radius bins, from the accepted
               20" patches. The centre is FIXED at the primary fit's centre (and the rotation and extra scatter at the
               primary's values): a 45-deg sector cannot fit its own centre. Patch bootstrap errors. Compared with
               Martin et al. 2025 (MNRAS 544, 1; arXiv:2502.19632) Fig. 8, which publishes its 20 wedge dates only as
               a figure: we digitised it (marker colour against the colour bar, and marker radius against the date
               rings; the two readouts agree to 0.3 yr). A centre error makes a dipole in t_conv(PA), so the sectors
               are also refitted about Martin's published centre, and both sets are reduced to m = 0, 1, 2 harmonics.
  2. clipping  the 20" eligible sample (168 patches, >= 40" from the pulsar) with no clip, 3, 4 (primary) and 5 sigma,
               and a Huber loss (c = 1.345 and 3) without clipping.
  3. position  regression dilution from the patch position (errors in X):
               (a) the classical-error bias (t1 - t_conv) * sigma_u^2 / var(X) for sigma_u = size/sqrt(12) (the naive
                   value for a geometric centre) and for the largest sigma_u the fit's own residual scatter allows
                   (sigma_u <= s / k: position noise sigma_u adds k * sigma_u of displacement scatter);
               (b) errors-in-variables refits of the 20" sample: orthogonal distance regression (scipy.odr) and SIMEX;
               (c) t_conv against patch size (10/20/40") extrapolated to zero size (in size and in size^2);
               (d) an injection-recovery test: the 2024 mosaic is warped back to each WFPC2 epoch with a KNOWN
                   homologous expansion (t_conv = 1100, the primary centre), WFPC2-like noise is added, and the frozen
                   measurement and fit are run on the real patch grid. This measures the method's total bias, including
                   (4) the in-patch magnification;
               (e) a magnification-matched remeasurement of the REAL data: the 2024 mosaic is first de-magnified by the
                   current homologous model, the residual shifts are measured with the frozen NCC code, and the model
                   is added back (iterated). Inside a patch the field is then nearly uniform, so neither the in-patch
                   magnification nor the patch's assigned position matters to first order.
  4. magnif.   the frozen refine() fits a shift, a gain and an offset, no scale: the in-patch magnification over the
               24-yr baseline (k ~ 2.7%) is ignored. Its effect is measured by (d) and (e).
Writes results/crab_robustness.json and crab_robustness.{png,pdf}.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
import warnings
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import crab_blind_age as cb  # noqa: E402  (frozen; imported, never modified)
from crab_blind_age import PSR, fit_expansion, frame_std  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
FIG = ROOT / "results"
OUT = FIG / "crab_robustness.json"
LABEL = "POST-UNBLINDING, NOT BLIND"
MARTIN_CENTRE_RADEC = ((5 + 34 / 60 + 32.67 / 3600) * 15, 22 + 0 / 60 + 46.7 / 3600)   # their centre: 5h34m32.67s +22d00'46.7" (+-1.2")
# Martin et al. 2025 Fig. 8 (arXiv:2502.19632v1, file estimated_outburst_date_circle_mod.png), digitised Dec 2 2026:
# (PA of the marker about the plot centre, deg E of N; date from the marker colour against the colour-bar ticks 1090-1120;
#  date from the marker radius against the 1115/1125/1135 rings (2.25 px/yr); half-length of the black error bar in yr,
#  None where the bar lies on the dark nebula and cannot be read). Plot centre (238.3, 222.1) px from the rings.
MARTIN_FIG8 = [
    (0.0, 1103.7, 1104.0, 6.6), (18.0, 1109.0, 1109.4, 6.7), (36.0, 1104.7, 1104.9, 7.9), (53.9, 1117.8, 1117.9, 7.8),
    (72.0, 1105.5, 1105.8, 6.7), (89.9, 1089.1, 1089.2, 8.3), (107.9, 1106.7, 1106.7, 5.8), (125.9, 1111.1, 1111.2, 6.3),
    (144.0, 1093.2, 1093.3, None), (161.9, 1099.1, 1099.1, 7.1), (180.0, 1108.9, 1108.8, 7.7), (198.0, 1116.5, 1116.6, 7.4),
    (216.0, 1113.8, 1113.9, 9.3), (234.0, 1107.2, 1107.2, 10.7), (252.0, 1102.5, 1102.7, 6.7), (270.1, 1090.8, 1091.0, None),
    (288.1, 1095.0, 1095.3, None), (306.1, 1107.3, 1107.4, None), (324.1, 1124.7, 1124.9, None), (342.0, 1112.7, 1112.7, None)]
TC_INJ = 1100.0
SIZES = (10.0, 20.0, 40.0)

# ------------------------------------------------------------------ shared state for worker processes
_M = None
_REG = None
_GAIA = None


def _init(work, gaia):
    global _M, _REG, _GAIA
    warnings.filterwarnings("ignore")
    z = np.load(Path(work) / "mosaic2024.npz")
    _M = dict(box=tuple(int(v) for v in z["box"]), hp=z["hp"], ok=z["ok"], epoch=z["epoch"], mask=z["mask"])
    _REG = json.loads((Path(work) / "registrations.json").read_text())
    _GAIA = gaia


def _usable():
    u = {k: r for k, r in _REG.items() if r["n"] >= 8 and r["rms_arcsec"] <= 0.05}
    return sorted(k for k in u if "wfpc2" in k and "_wf_drz" in k), [k for k in u if k.startswith("if85")]


def _pointing(k):
    """The frozen pipeline's early image dict for pointing k (crab_blind_age.run's pointing())."""
    _, w24 = _usable()
    box, V, ok = cb.on_frame(_REG[k])
    return dict(box=box, hp=cb.hpass(V, ok), ok=ok, epoch=_REG[k]["epoch"],
                mask=cb.star_mask_frame(_GAIA, [_REG[k]["epoch"], float(np.mean([_REG[q]["epoch"] for q in w24]))], box))


def _warp_mosaic(box, t1, tc, c):
    """The 2024 mosaic seen through a homologous warp on frame box `box`: value at y = M(c + (1 + k)(y - c)),
    k = (E(y) - t1) / (t1 - tc), E the mosaic's own epoch map. With tc = the true date this is the early sky
    (injection); with tc = the current estimate it is the de-magnified late image (magnification-matched NCC)."""
    from scipy import ndimage as nd
    i0, i1, j0, j1 = box; I0, I1, J0, J1 = _M["box"]
    jj, ii = np.mgrid[j0:j1, i0:i1]
    X, Y = cb.frame_xy(ii + 0.0, jj + 0.0)
    jn = np.clip(jj - J0, 0, J1 - J0 - 1); in_ = np.clip(ii - I0, 0, I1 - I0 - 1)
    inside = (jj >= J0) & (jj < J1) & (ii >= I0) & (ii < I1)
    E = np.where(inside, _M["epoch"][jn, in_], 0.0).astype(np.float64)
    k = np.where(E > 0, (E - t1) / (t1 - tc), 0.0)
    Xs = c[0] + (1 + k) * (X - c[0]); Ys = c[1] + (1 + k) * (Y - c[1])
    si, sj = cb.frame_ij(Xs, Ys)
    coords = [sj.ravel() - J0, si.ravel() - I0]
    hp = nd.map_coordinates(_M["hp"], coords, order=3, cval=0.0).reshape(X.shape).astype(np.float32)
    ok = nd.map_coordinates(_M["ok"].astype(np.float32), coords, order=1, cval=0.0).reshape(X.shape) > 0.999
    mk = nd.map_coordinates(_M["mask"].astype(np.float32), coords, order=1, cval=1.0).reshape(X.shape) > 0.01
    ok &= E > 0
    return dict(box=box, hp=np.where(ok, hp, 0.0).astype(np.float32), ok=ok, mask=mk, epoch=E.astype(np.float32))


def _noise_model(A):
    """WFPC2-like noise for the injection: the real early image's sky noise and its signal scale against the mosaic."""
    from scipy import ndimage as nd
    i0, i1, j0, j1 = A["box"]; I0, I1, J0, J1 = _M["box"]
    a0, a1, b0, b1 = max(i0, I0), min(i1, I1), max(j0, J0), min(j1, J1)
    Ah = A["hp"][b0 - j0:b1 - j0, a0 - i0:a1 - i0]; Aok = (A["ok"] & ~A["mask"])[b0 - j0:b1 - j0, a0 - i0:a1 - i0]
    Mh = _M["hp"][b0 - J0:b1 - J0, a0 - I0:a1 - I0]; Mok = (_M["ok"] & ~_M["mask"])[b0 - J0:b1 - J0, a0 - I0:a1 - I0]
    v = Aok & Mok
    en = nd.gaussian_filter(np.where(Mok, Mh.astype(np.float64) ** 2, 0.0), 20)
    lo, hi = np.percentile(en[v], [15, 75])
    sky, br = v & (en <= lo), v & (en >= hi)
    mad = lambda x: 1.4826 * np.median(np.abs(x - np.median(x)))
    sA, sM = mad(Ah[sky]), mad(Mh[sky])
    s2 = (np.var(Ah[br]) - sA ** 2) / max(np.var(Mh[br]) - sM ** 2, 1e-30)
    s = math.sqrt(max(s2, 1e-12))
    return dict(scale=s, sigma_early=float(sA), sigma_mosaic=float(sM),
                sigma_add=float(math.sqrt(max(sA ** 2 - (s * sM) ** 2, 0.0))))


def job(spec):
    """One pointing, one patch size, one variant. Returns the frozen measure_pairs rows (plus model terms)."""
    kind, k, ps, p = spec["kind"], spec["k"], spec["ps"], spec
    A = _pointing(k)
    t1 = A["epoch"]
    info = {}
    if kind.startswith("inj"):                               # synthetic early image with a known expansion
        nm = _noise_model(A); info = nm
        S = _warp_mosaic(A["box"], t1, TC_INJ, p["c_true"])
        hp = nm["scale"] * S["hp"]
        if p.get("seed") is not None:
            rng = np.random.default_rng(p["seed"])
            hp = hp + rng.normal(0.0, nm["sigma_add"], hp.shape).astype(np.float32)
        ok = A["ok"] & S["ok"]
        A = dict(box=A["box"], hp=np.where(ok, hp, 0.0).astype(np.float32), ok=ok, mask=S["mask"], epoch=t1)
    if kind.endswith("prewarp"):                             # de-magnify the late image by the current model
        i0, i1, j0, j1 = A["box"]; mg = int(round((cb.SEARCH + ps) / cb.PIX)) + 20
        B = _warp_mosaic((i0 - mg, i1 + mg, j0 - mg, j1 + mg), t1, p["tc0"], p["c0"])
    else:
        B = _M
    rows = cb.measure_pairs(A, B, 1.0, ps, k)
    if kind.endswith("prewarp"):
        c0 = p["c0"]
        for r in rows:
            k0 = (r["t2"] - r["t1"]) / (r["t1"] - p["tc0"])
            rx, ry = r["dx"], r["dy"]
            r["dx_res"], r["dy_res"] = rx, ry
            r["dx"] = k0 * (r["X"] - c0[0]) + (1 + k0) * rx; r["dy"] = k0 * (r["Y"] - c0[1]) + (1 + k0) * ry
            r["dxg"] = k0 * (r["Xg"] - c0[0]) + (1 + k0) * rx; r["dyg"] = k0 * (r["Yg"] - c0[1]) + (1 + k0) * ry
            r["ex"] *= (1 + k0); r["ey"] *= (1 + k0)
    return dict(spec=spec, rows=rows, info=info)


# ------------------------------------------------------------------ fitting helpers (the frozen model and weights)
PX, PY = frame_std(*PSR)


def cut40(rows):
    return [r for r in rows if math.hypot(r["X"] - PX, r["Y"] - PY) >= 40.0]


def geometric(rows):
    """Rows with the geometric patch centre as the position (prewarped rows carry their own dxg, dyg)."""
    out = []
    for r in rows:
        q = dict(r); q["X"], q["Y"] = r["Xg"], r["Yg"]
        if "dxg" in r: q["dx"], q["dy"] = r["dxg"], r["dyg"]
        out.append(q)
    return out


def arr(rows):
    X = np.array([[r["X"], r["Y"]] for r in rows]); D = np.array([[r["dx"], r["dy"]] for r in rows])
    E = np.array([[r["ex"], r["ey"]] for r in rows]); t1 = np.array([r["t1"] for r in rows])
    dt = np.array([r["t2"] for r in rows]) - t1
    return X, D, E, t1, dt


def model(p, X, t1, dt):
    tc, cx, cy, rho = p
    rx, ry = X[:, 0] - cx, X[:, 1] - cy; k = dt / (t1 - tc)
    return np.c_[k * rx - dt * rho * ry, k * ry + dt * rho * rx]


def fit_fixed_centre(rows, c, rho, s, n_boot=1000, seed=11):
    """t_conv alone, with the centre, rotation and extra scatter fixed: the frozen model, residuals and weights."""
    from scipy.optimize import least_squares
    X, D, E, t1, dt = arr(rows)

    def one(ix):
        sx = np.sqrt(E[ix] ** 2 + s ** 2)
        f = lambda q: ((D[ix] - model([q[0], c[0], c[1], rho], X[ix], t1[ix], dt[ix])) / sx).ravel()
        return least_squares(f, [1100.0]).x[0]
    allix = np.arange(len(rows)); tc = one(allix)
    rng = np.random.default_rng(seed)
    B = np.array([one(rng.choice(allix, len(allix))) for _ in range(n_boot)])
    return dict(n=len(rows), t_conv=float(tc), sd=float(np.std(B)), p16=float(np.percentile(B, 16)), p84=float(np.percentile(B, 84)))


def fit_huber(rows, c_h, n_boot=300, seed=13, loss="huber"):
    """The frozen model with a robust loss (Huber, or Cauchy for a redescending comparison; threshold c_h in units of
    the robust residual scale), no clipping. The extra scatter s is set so the normalised residuals' MAD-scale is 1
    (the robust analogue of chi2/dof = 1)."""
    from scipy.optimize import least_squares
    X, D, E, t1, dt = arr(rows)

    def fit(ix, s, p0):
        sx = np.sqrt(E[ix] ** 2 + s ** 2)
        f = lambda q: ((D[ix] - model(q, X[ix], t1[ix], dt[ix])) / sx).ravel()
        q = least_squares(f, p0, loss=loss, f_scale=c_h, x_scale=[10.0, 0.3, 0.3, 1e-6])
        return q.x, q.fun
    allix = np.arange(len(rows)); p = np.array([1100.0, 10.3, -2.15, 0.0]); s = 0.09
    for _ in range(8):
        lo, hi = 0.0, 3.0
        for _ in range(30):
            mid = 0.5 * (lo + hi); pp, res = fit(allix, mid, p)
            if 1.4826 * np.median(np.abs(res)) > 1: lo = mid
            else: hi = mid
        s_new = mid; p, res = fit(allix, s_new, p)
        if abs(s_new - s) < 1e-4: s = s_new; break
        s = s_new
    rx, ry = res[0::2], res[1::2]                       # ravel of an (n, 2) array interleaves x and y
    full = int(np.sum((np.abs(rx) <= c_h) & (np.abs(ry) <= c_h)))
    rng = np.random.default_rng(seed)
    B = np.array([fit(rng.choice(allix, len(allix)), s, p)[0][0] for _ in range(n_boot)])
    return dict(t_conv=float(p[0]), sd=float(np.std(B)), centre=[float(p[1]), float(p[2])], extra_scatter=float(s),
                n_used=len(rows), n_full_weight=full, n_downweighted=len(rows) - full, loss=loss, c=c_h)


def harmonics(pa_deg, t, sd=None, mmax=2):
    """Weighted least squares t(PA) = a0 + sum_m [a_m cos(m PA) + b_m sin(m PA)]; amplitudes and phases (PA of the
    LATEST date for each m), with errors from the covariance (scaled by the reduced chi2 when > 1)."""
    pa = np.radians(np.asarray(pa_deg)); t = np.asarray(t, float)
    w = np.ones_like(t) if sd is None else 1 / np.asarray(sd, float) ** 2
    cols = [np.ones_like(pa)]
    for m in range(1, mmax + 1): cols += [np.cos(m * pa), np.sin(m * pa)]
    A = np.array(cols).T; sw = np.sqrt(w)
    coef, *_ = np.linalg.lstsq(A * sw[:, None], t * sw, rcond=None)
    res = t - A @ coef; dof = max(len(t) - A.shape[1], 1)
    cov = np.linalg.pinv((A * w[:, None]).T @ A)
    chi2 = float(np.sum(w * res ** 2))
    if sd is None: cov *= chi2 / dof
    else: cov *= max(1.0, chi2 / dof)
    out = dict(mean=float(coef[0]), mean_sd=float(math.sqrt(cov[0, 0])), chi2=chi2, dof=dof)
    for m in range(1, mmax + 1):
        a, b = coef[2 * m - 1], coef[2 * m]; amp = math.hypot(a, b)
        J = np.array([a, b]) / max(amp, 1e-12); C = cov[2 * m - 1:2 * m + 1, 2 * m - 1:2 * m + 1]
        out[f"m{m}"] = dict(amplitude=float(amp), amplitude_sd=float(math.sqrt(J @ C @ J)),
                            pa_of_latest_deg=float(np.degrees(math.atan2(b, a)) / m % (360 / m)))
    return out


# ------------------------------------------------------------------ the measurements (cached)
def run_jobs(specs, work, gaia, n_jobs):
    from multiprocessing import Pool
    with Pool(n_jobs, initializer=_init, initargs=(str(work), gaia)) as pool:
        return pool.map(job, specs, chunksize=1)


def measure(work, gaia, cache, n_jobs, prim):
    cache.mkdir(parents=True, exist_ok=True)
    _init(work, gaia); w2000, _ = _usable()
    c_prim = list(prim["centre"])
    res = {}
    # (d) injection: noise-free and two noise seeds, frozen method
    f = cache / "inj_frozen.json"
    if f.exists(): res["inj_frozen"] = json.loads(f.read_text())
    else:
        t = time.time()
        specs = [dict(kind="inj", k=k, ps=ps, c_true=c_prim, seed=sd) for sd in (None, 1, 2) for ps in SIZES for k in w2000]
        out = run_jobs(specs, work, gaia, n_jobs)
        R = {}
        for o in out:
            key = f"seed{o['spec']['seed']}|{o['spec']['ps']}"
            R.setdefault(key, dict(rows=[], noise={}))["rows"].extend(o["rows"]); R[key]["noise"][o["spec"]["k"]] = o["info"]
        f.write_text(json.dumps(R)); res["inj_frozen"] = R; print("injection (frozen method)", round(time.time() - t), "s", flush=True)
    # (e) magnification-matched remeasurement, real data and injection (seed 1), iterated from a deliberately offset start
    for tag, kind, start in (("real_prewarp", "prewarp", (prim["t_conv"], c_prim)),
                             ("inj_prewarp", "inj_prewarp", (1090.0, [c_prim[0] + 0.5, c_prim[1] - 0.5]))):
        f = cache / f"{tag}.json"
        if f.exists(): res[tag] = json.loads(f.read_text()); continue
        t = time.time(); R = {}
        for ps in SIZES:
            tc0, c0 = start; hist = []
            for it in range(4):
                specs = [dict(kind=kind, k=k, ps=ps, tc0=tc0, c0=list(c0), c_true=c_prim, seed=1) for k in w2000]
                rows = [r for o in run_jobs(specs, work, gaia, n_jobs) for r in o["rows"]]
                F = fit_expansion(cut40(rows), n_boot=2)
                hist.append(dict(tc0=tc0, c0=list(c0), t_conv=F["t_conv"], centre=F["centre"], n=F["n"], n_all=F["n_all"]))
                print(tag, ps, "iter", it, "tc0", round(tc0, 2), "->", round(F["t_conv"], 2), "n", F["n"], flush=True)
                done = abs(F["t_conv"] - tc0) < 0.3 and math.hypot(F["centre"][0] - c0[0], F["centre"][1] - c0[1]) < 0.1
                tc0, c0 = F["t_conv"], F["centre"]
                if done: break
            R[str(ps)] = dict(rows=rows, iterations=hist)
        f.write_text(json.dumps(R)); res[tag] = R; print(tag, round(time.time() - t), "s", flush=True)
    return res


# ------------------------------------------------------------------ the analyses
def rowfit(rows, n_boot=300, **kw):
    F = fit_expansion(rows, n_boot=n_boot, **kw)
    return dict(t_conv=F["t_conv"], sd=F["t_conv_sd"], n=F["n"], n_all=F["n_all"], centre=F["centre"],
                extra_scatter=F["extra_scatter"], t1_mean=F["t1_mean"], kept=F["kept"])


def strip(d):
    return {k: v for k, v in d.items() if k != "kept"}


def sectors(kept, prim, n_boot, centre=None, label=""):
    c = prim["centre"] if centre is None else centre
    rho, s = prim["rho"], prim["extra_scatter"]
    X = np.array([[r["X"], r["Y"]] for r in kept])
    pa = np.degrees(np.arctan2(X[:, 0] - c[0], X[:, 1] - c[1])) % 360       # PA east of north (X is east, Y north)
    rad = np.hypot(X[:, 0] - c[0], X[:, 1] - c[1])
    S = []
    for j in range(8):
        lo = (45 * j - 22.5) % 360
        sel = ((pa - lo) % 360) < 45
        rr = [r for r, m in zip(kept, sel) if m]
        F = fit_fixed_centre(rr, c, rho, s, n_boot=n_boot, seed=100 + j) if len(rr) >= 3 else dict(n=len(rr))
        F.update(pa_centre_deg=45 * j, mean_radius_arcsec=float(rad[sel].mean()) if sel.any() else None)
        S.append(F)
    q = np.percentile(rad, [0, 100 / 3, 200 / 3, 100])
    Rb = []
    for j in range(3):
        sel = (rad >= q[j]) & ((rad < q[j + 1]) if j < 2 else (rad <= q[j + 1]))
        rr = [r for r, m in zip(kept, sel) if m]
        F = fit_fixed_centre(rr, c, rho, s, n_boot=n_boot, seed=200 + j)
        F.update(r_min=float(q[j]), r_max=float(q[j + 1]), mean_radius_arcsec=float(rad[sel].mean()))
        Rb.append(F)
    allf = fit_fixed_centre(kept, c, rho, s, n_boot=n_boot, seed=300)
    ok = [x for x in S if "t_conv" in x]
    H = harmonics([x["pa_centre_deg"] for x in ok], [x["t_conv"] for x in ok], [x["sd"] for x in ok])
    return dict(label=label, centre=list(c), fixed=dict(rho=rho, extra_scatter=s), all_patches=allf, pa_sectors=S,
                radius_bins=Rb, harmonics=H)


def martin_sectors(points):
    """Martin's 20 wedges (18 deg each, centred on multiples of 18 deg) averaged into our 45-deg sectors by angular
    overlap (equal weights per wedge: their per-wedge error bars are only readable for some wedges)."""
    pa = np.array([p["pa_deg"] for p in points]); t = np.array([0.5 * (p["date_colour"] + p["date_radius"]) for p in points])
    out = []
    for j in range(8):
        lo = 45 * j - 22.5; hi = lo + 45
        w = []
        for a in pa:
            a0 = a - 9
            ov = 0.0
            for sh in (-360, 0, 360):
                ov += max(0.0, min(hi, a0 + 18 + sh) - max(lo, a0 + sh))
            w.append(ov)
        w = np.array(w)
        out.append(dict(pa_centre_deg=45 * j, t_conv=float(np.sum(w * t) / np.sum(w)), n_wedges_overlapping=int(np.sum(w > 0))))
    return out


def eiv(kept, prim, sig_u, n_boot=200, seed=21):
    """Orthogonal distance regression of the frozen model with errors sig_u (arcsec, each axis) in the patch position.
    The displacement errors are sqrt(E^2 + s_eiv^2), with s_eiv^2 = s^2 - (k sig_u)^2 (floored at 0): the part of the
    residual scatter not already explained by the position errors."""
    from scipy import odr
    X, D, E, t1, dt = arr(kept)
    kk = float(np.mean(dt / (t1 - prim["t_conv"])))
    s_e = math.sqrt(max(prim["extra_scatter"] ** 2 - (kk * sig_u) ** 2, 0.0))

    def one(ix):
        x = np.vstack([X[ix, 0], X[ix, 1], t1[ix], dt[ix]])
        y = np.vstack([D[ix, 0], D[ix, 1]])
        sx = np.vstack([np.full(len(ix), max(sig_u, 1e-6)), np.full(len(ix), max(sig_u, 1e-6)), np.full(len(ix), 1e-9), np.full(len(ix), 1e-9)])
        sy = np.vstack([np.sqrt(E[ix, 0] ** 2 + s_e ** 2), np.sqrt(E[ix, 1] ** 2 + s_e ** 2)])
        f = lambda b, x_: model(b, x_[:2].T, x_[2], x_[3]).T
        dat = odr.RealData(x, y, sx=sx, sy=sy)
        o = odr.ODR(dat, odr.Model(f), beta0=[prim["t_conv"], prim["centre"][0], prim["centre"][1], prim["rho"]],
                    ifixx=np.vstack([np.ones(len(ix)), np.ones(len(ix)), np.zeros(len(ix)), np.zeros(len(ix))]).astype(int),
                    maxit=200)
        return o.run().beta
    allix = np.arange(len(kept)); b = one(allix)
    rng = np.random.default_rng(seed)
    B = np.array([one(rng.choice(allix, len(allix)))[0] for _ in range(n_boot)])
    return dict(sigma_u=sig_u, s_eiv=s_e, t_conv=float(b[0]), sd=float(np.std(B)), centre=[float(b[1]), float(b[2])])


def fit_free(X, D, E, t1, dt, s, p0):
    """The frozen model and weights with the extra scatter s fixed; centre, rotation and t_conv free."""
    from scipy.optimize import least_squares
    sx = np.sqrt(E ** 2 + s ** 2)
    f = lambda q: ((D - model(q, X, t1, dt)) / sx).ravel()
    return least_squares(f, p0, x_scale=[10.0, 0.3, 0.3, 1e-6]).x


def simex(kept, prim, sig_u, n_rep=100, seed=31, zetas=(0.5, 1.0, 1.5, 2.0)):
    """SIMEX: add N(0, zeta sig_u^2) to the positions, refit (frozen model and weights, extra scatter fixed at the
    primary's, the accepted set fixed), extrapolate the mean t_conv(zeta) to zeta = -1. Assumes CLASSICAL position
    errors of size sig_u."""
    rng = np.random.default_rng(seed)
    X, D, E, t1, dt = arr(kept); p0 = np.array([prim["t_conv"], *prim["centre"], prim["rho"]]); s = prim["extra_scatter"]
    base = fit_free(X, D, E, t1, dt, s, p0)[0]
    Z, T = [0.0], [float(base)]
    for z in zetas:
        tt = [fit_free(X + rng.normal(0, sig_u * math.sqrt(z), X.shape), D, E, t1, dt, s, p0)[0] for _ in range(n_rep)]
        Z.append(z); T.append(float(np.mean(tt)))
    c2 = np.polyfit(Z, T, 2); c1 = np.polyfit(Z, T, 1)
    return dict(sigma_u=sig_u, zeta=Z, t_conv_mean=T, extrap_quadratic=float(np.polyval(c2, -1)), extrap_linear=float(np.polyval(c1, -1)))


def dilution_from_injection(rows_fit, c_true):
    """In the injection the truth is known, so each patch's EFFECTIVE position (the point whose true displacement the
    measured shift equals) is c + d / k, per axis. Compares it with the assigned weighted and geometric centres:
    the spread of the difference, and the attenuation lambda = cov(x_eff, X) / var(X) that drives regression
    dilution (classical errors give lambda < 1; Berkson errors give lambda = 1)."""
    X = np.array([[r["X"], r["Y"]] for r in rows_fit]); G = np.array([[r["Xg"], r["Yg"]] for r in rows_fit])
    D = np.array([[r["dx"], r["dy"]] for r in rows_fit]); t1 = np.array([r["t1"] for r in rows_fit]); t2 = np.array([r["t2"] for r in rows_fit])
    k = (t2 - t1) / (t1 - TC_INJ)
    Xe = np.asarray(c_true) + D / k[:, None]
    out = {}
    for name, P in (("weighted", X), ("geometric", G)):
        du = P - Xe
        lam = [float(np.cov(Xe[:, a], P[:, a])[0, 1] / np.var(P[:, a], ddof=1)) for a in (0, 1)]
        out[name] = dict(sigma_u_axis=[float(np.std(du[:, 0])), float(np.std(du[:, 1]))],
                         sigma_u_robust=[float(1.4826 * np.median(np.abs(du[:, a] - np.median(du[:, a])))) for a in (0, 1)],
                         lambda_axis=lam,
                         implied_bias_yr=float(-(np.mean(t1) - TC_INJ) * (1 / np.mean(lam) - 1)))
    return out


def analyse(work, cache, n_jobs, gaia, n_boot):
    import crab_blind_age_blocks as blk
    rows_all = json.loads((work / "patch_rows_unblinded.json").read_text())
    Rres = json.loads((work / "results_unblinded.json").read_text())["expansion"]
    rows20, elig, kept, rejected, inner, P = blk.accepted_rows(work)
    prim = dict(t_conv=P["t_conv"], centre=P["centre"], rho=P["rho"], extra_scatter=P["extra_scatter"],
                sd=Rres["primary"]["t_conv_sd"], sys=Rres["t_conv_sys"], n=P["n"], n_all=P["n_all"], t1_mean=P["t1_mean"])
    out = dict(label=LABEL, source="tools/paper/crab_robustness.py", note=(
        "Post-unblinding robustness checks requested by a referee. Not blind: designed after the blind result was known. "
        "The frozen analysis (crab_blind_age.py) is imported unmodified; the blind results are not changed."), primary=prim)
    t0 = time.time()

    # ---- 1. sectors
    mc = frame_std(*MARTIN_CENTRE_RADEC); mc = [float(mc[0]), float(mc[1])]
    MJ = dict(points=[dict(pa_deg=a, date_colour=b, date_radius=c, err_yr=e) for a, b, c, e in MARTIN_FIG8])
    S1 = sectors(kept, prim, n_boot, label="primary centre (fixed)")
    S2 = sectors(kept, prim, n_boot, centre=mc, label="Martin et al. 2025 centre (fixed)")
    m_pts = MJ["points"]
    m_t = [0.5 * (p["date_colour"] + p["date_radius"]) for p in m_pts]
    m_err = [p.get("err_yr") for p in m_pts]
    out["sectors"] = dict(
        method=("Fixed centre (the primary fit's), rotation and extra scatter fixed at the primary values; t_conv alone "
                "refitted in each 45-deg PA sector (PA east of north) and in radius terciles; accepted 20\" patches; "
                f"{n_boot} patch-bootstrap resamples."),
        primary_centre=S1, martin_centre=S2,
        martin_centre_in_our_frame_arcsec=mc,
        martin2025=dict(
            source=("Martin et al. 2025, MNRAS 544, 1 (arXiv:2502.19632v1) Fig. 8, digitised here (colour against the colour "
                    "bar ticks 1090-1120 and radius against the 1115/1125/1135 rings; mean |difference| 0.15 yr). 20 wedges "
                    "of 18 deg centred on PA 0, 18, ..; N up, E left (the E/W bays at PA 90/270 are the earliest, as the "
                    "text says). Their text quotes only 'the maximum age of 1115 C.E. ... in the northwest'; the figure's "
                    "NW wedge (PA 324) reads 1124.8. Error bars read from bar lengths where on a light background."),
            wedges=[dict(pa_deg=round(p["pa_deg"], 1), t_conv=round(t, 1), err_yr=(round(e, 1) if e else None)) for p, t, e in zip(m_pts, m_t, m_err)],
            in_our_sectors=martin_sectors(m_pts),
            harmonics=harmonics([p["pa_deg"] for p in m_pts], m_t)))
    ours = [x["t_conv"] for x in S1["pa_sectors"]]; theirs = [x["t_conv"] for x in out["sectors"]["martin2025"]["in_our_sectors"]]
    out["sectors"]["correlation_ours_vs_martin_sectors"] = float(np.corrcoef(ours, theirs)[0, 1])
    ours2 = [x["t_conv"] for x in S2["pa_sectors"]]
    out["sectors"]["correlation_ours_martin_centre_vs_martin_sectors"] = float(np.corrcoef(ours2, theirs)[0, 1])
    # the 10" sample (more patches per sector), as a check
    F10 = fit_expansion(cut40(rows_all["10.0"]), n_boot=2)
    kept10 = [r for r, k in zip(cut40(rows_all["10.0"]), F10["kept"]) if k]
    p10 = dict(prim); p10.update(centre=F10["centre"], rho=F10["rho"], extra_scatter=F10["extra_scatter"])
    out["sectors"]["patch10_check"] = sectors(kept10, p10, max(200, n_boot // 5), label="10\" patches, their own fit's centre (fixed)")
    print("sectors", round(time.time() - t0), "s", flush=True)

    # ---- 2. clipping / loss on the 20" eligible sample
    C = {}
    for name, cl in (("no_clip", np.inf), ("clip_3sigma", 3.0), ("clip_4sigma_primary", 4.0), ("clip_5sigma", 5.0)):
        C[name] = strip(rowfit(elig, n_boot=n_boot, clip=cl))
    C["huber_c1.345_no_clip"] = fit_huber(elig, 1.345, n_boot=max(200, n_boot // 3))
    C["huber_c3_no_clip"] = fit_huber(elig, 3.0, n_boot=max(200, n_boot // 3))
    C["cauchy_c2.385_no_clip"] = fit_huber(elig, 2.385, n_boot=max(200, n_boot // 3), loss="cauchy")
    Xr, Dr, Er, t1r, dtr = arr(rejected)
    rres = np.hypot(*(Dr - model([prim["t_conv"], *prim["centre"], prim["rho"]], Xr, t1r, dtr)).T)
    C["rejected_by_primary_clip"] = dict(n=len(rejected), residual_arcsec_median=float(np.median(rres)),
                                         residual_arcsec_min=float(np.min(rres)), residual_arcsec_max=float(np.max(rres)),
                                         note="gross mismatches (residuals of arcseconds against a fit scatter of 0.09\")")
    out["clipping"] = dict(sample=f"20\" patches >= 40\" from the pulsar: {len(elig)} eligible", variants=C)
    print("clipping", round(time.time() - t0), "s", flush=True)

    # ---- 3a. analytic dilution
    kk = prim["t1_mean"] - prim["t_conv"]
    A3 = {}
    size_fits = {}
    for ps in SIZES:
        rr = cut40(rows_all[str(ps)])
        Fw = rowfit(rr, n_boot=n_boot if ps != 20.0 else 2); Fg = rowfit(rr, n_boot=n_boot if ps != 20.0 else 2, centre="geometric")
        if ps == 20.0: Fw["sd"] = prim["sd"]; Fg["sd"] = Rres["variants"]["geometric_centre"]["t_conv_sd"]
        size_fits[str(ps)] = dict(weighted=strip(Fw), geometric=strip(Fg))
        kw = [r for r, k in zip(rr, Fw["kept"]) if k]
        Xk = np.array([[r["X"], r["Y"]] for r in kw])
        var = float(np.mean(np.var(Xk, axis=0, ddof=1)))
        kbar = float(np.mean([(r["t2"] - r["t1"]) / (r["t1"] - Fw["t_conv"]) for r in kw]))
        su_naive = ps / math.sqrt(12); su_max = Fw["extra_scatter"] / kbar
        bias = lambda su: -kk * su ** 2 / max(var - su ** 2, 1e-9)
        A3[str(ps)] = dict(n_kept=len(kw), sd_position_arcsec=math.sqrt(var), k_mean=kbar, extra_scatter_arcsec=Fw["extra_scatter"],
                           sigma_u_naive=su_naive, bias_naive_yr=bias(su_naive),
                           sigma_u_max_from_scatter=su_max, bias_max_from_scatter_yr=bias(su_max))
    out["dilution_analytic"] = dict(
        formula=("classical errors-in-X: lambda = 1 - sigma_u^2/var(X), bias = -(t1 - t_conv)(1/lambda - 1) "
                 "~ -(t1 - t_conv) sigma_u^2/var(X). sigma_u_naive = size/sqrt(12) per axis (a geometric centre with features "
                 "spread uniformly over the patch; an upper bound for a gradient-weighted centre). sigma_u_max: position noise "
                 "sigma_u adds k sigma_u (k ~ 0.027) of displacement scatter, so the fit's extra scatter s bounds sigma_u <= s/k "
                 "(all of s attributed to positions)."),
        by_size=A3)
    print("analytic", round(time.time() - t0), "s", flush=True)

    # ---- measurements for 3d/3e
    M = measure(work, gaia, cache, n_jobs, prim)

    # ---- 3b. EIV on the 20" accepted sample
    inj20 = M["inj_frozen"]["seed1|20.0"]["rows"]
    Finj20 = fit_expansion(cut40(inj20), n_boot=2)
    inj_kept20 = [r for r, k in zip(cut40(inj20), Finj20["kept"]) if k]
    dil_inj = {}
    for key, R in M["inj_frozen"].items():
        F = fit_expansion(cut40(R["rows"]), n_boot=2)
        kr = [r for r, k in zip(cut40(R["rows"]), F["kept"]) if k]
        dil_inj[key] = dilution_from_injection(kr, prim["centre"])
    su_inj = float(np.mean(dil_inj["seed1|20.0"]["weighted"]["sigma_u_robust"]))
    su_max20 = A3["20.0"]["sigma_u_max_from_scatter"]
    E3 = dict(note=("ODR and SIMEX both assume CLASSICAL position errors (assigned = true + noise). They are run for three "
                    "sigma_u: the injection's measured effective-position error for the weighted centre, the largest the "
                    "residual scatter allows, and the naive size/sqrt(12) (which the residual scatter rules out)."))
    for name, su in (("sigma_u_injection", su_inj), ("sigma_u_max_from_scatter", su_max20), ("sigma_u_naive", 20 / math.sqrt(12))):
        E3[name] = dict(odr=eiv(kept, prim, su, n_boot=max(100, n_boot // 5)), simex=simex(kept, prim, su))
    out["eiv_20arcsec"] = E3
    print("eiv", round(time.time() - t0), "s", flush=True)

    # ---- 3c. zero-size extrapolation
    def extrap(xs, ts, ss, power):
        x = np.asarray(xs) ** power; w = 1 / np.asarray(ss) ** 2
        A = np.c_[np.ones_like(x), x]; cov = np.linalg.inv((A * w[:, None]).T @ A); c = cov @ (A * w[:, None]).T @ np.asarray(ts)
        chi2 = float(np.sum(w * (np.asarray(ts) - A @ c) ** 2))
        return dict(power=power, t0=float(c[0]), t0_sd=float(math.sqrt(cov[0, 0])), slope=float(c[1]), chi2=chi2, dof=len(xs) - 2)
    xs = list(SIZES)
    tw = [size_fits[str(s)]["weighted"]["t_conv"] for s in SIZES]; sw = [size_fits[str(s)]["weighted"]["sd"] for s in SIZES]
    out["size_extrapolation"] = dict(
        note="Frozen-method t_conv for 10/20/40\" patches (weighted centres, >= 40\" from the pulsar, 4-sigma clip). The "
             "three samples share sky and so are correlated; the extrapolation errors treat them as independent.",
        by_size=size_fits, linear_in_size=extrap(xs, tw, sw, 1), linear_in_size2=extrap(xs, tw, sw, 2))

    # ---- 3d. injection-recovery
    INJ = {}
    for key, R in M["inj_frozen"].items():
        rr = cut40(R["rows"])
        Fw = rowfit(rr, n_boot=200); Fg = rowfit(rr, n_boot=200, centre="geometric")
        INJ[key] = dict(weighted=strip(Fw), geometric=strip(Fg), bias_weighted=Fw["t_conv"] - TC_INJ,
                        bias_geometric=Fg["t_conv"] - TC_INJ, dilution=dil_inj[key])
    noise = M["inj_frozen"]["seed1|20.0"]["noise"]
    out["injection"] = dict(
        truth=dict(t_conv=TC_INJ, centre=prim["centre"], rho=0.0),
        method=("The 2024 mosaic (high-passed, smoothed to the WFPC2 PSF) warped back to each WFPC2 pointing's epoch with a "
                "known homologous expansion (per-pixel 2024 epoch), scaled to the WFPC2 image's signal level, with white "
                "noise added so its sky noise matches the real WFPC2 image (seeds 1, 2; seed None = noise-free). The real "
                "pointing footprints and the frozen measure_pairs / fit_expansion are used. Limitations: one line, the same "
                "texture in both epochs (no brightness evolution), white noise."),
        noise_model=noise, results=INJ)
    # ---- 3e. magnification-matched remeasurement
    PW = {}
    for tag in ("real_prewarp", "inj_prewarp"):
        PW[tag] = {}
        for ps in SIZES:
            R = M[tag][str(ps)]; rr = cut40(R["rows"])
            Fw = rowfit(rr, n_boot=n_boot if tag == "real_prewarp" else 200)
            Fg = rowfit(geometric(rr), n_boot=200)
            PW[tag][str(ps)] = dict(weighted=strip(Fw), geometric=strip(Fg), iterations=R["iterations"])
    # paired: the frozen and the magnification-matched fits on the same patches (kept by both), resampled together
    def key(r): return f"{r['tag']}|{r['Xg']:.2f}|{r['Yg']:.2f}"
    pair = {}
    for ps in SIZES:
        rf = cut40(rows_all[str(ps)]); Ff = fit_expansion(rf, n_boot=2)
        rp = cut40(M["real_prewarp"][str(ps)]["rows"]); Fp = fit_expansion(rp, n_boot=2)
        a_ = {key(r): r for r, k in zip(rf, Ff["kept"]) if k}; b_ = {key(r): r for r, k in zip(rp, Fp["kept"]) if k}
        com = sorted(set(a_) & set(b_))
        A_ = arr([a_[q] for q in com]); B_ = arr([b_[q] for q in com])
        pa0 = np.array([Ff["t_conv"], *Ff["centre"], Ff["rho"]]); pb0 = np.array([Fp["t_conv"], *Fp["centre"], Fp["rho"]])
        ta = fit_free(*A_, Ff["extra_scatter"], pa0)[0]; tb = fit_free(*B_, Fp["extra_scatter"], pb0)[0]
        rng = np.random.default_rng(41); dd = []
        for _ in range(500):
            ix = rng.choice(len(com), len(com))
            dd.append(fit_free(*[v[ix] for v in B_], Fp["extra_scatter"], pb0)[0] - fit_free(*[v[ix] for v in A_], Ff["extra_scatter"], pa0)[0])
        pair[str(ps)] = dict(n_common=len(com), frozen=float(ta), matched=float(tb), difference=float(tb - ta), difference_sd=float(np.std(dd)))
    # PA sectors of the magnification-matched 20" fit (its own centre, fixed)
    rp = cut40(M["real_prewarp"]["20.0"]["rows"]); Fp = fit_expansion(rp, n_boot=2)
    pp = dict(prim); pp.update(t_conv=Fp["t_conv"], centre=Fp["centre"], rho=Fp["rho"], extra_scatter=Fp["extra_scatter"])
    out["sectors"]["magnification_matched_20"] = sectors([r for r, k in zip(rp, Fp["kept"]) if k], pp, n_boot,
                                                         label="magnification-matched 20\" patches, its own centre (fixed)")
    tm = [x["t_conv"] for x in out["sectors"]["magnification_matched_20"]["pa_sectors"]]
    out["sectors"]["correlation_matched_vs_martin_sectors"] = float(np.corrcoef(tm, theirs)[0, 1])
    out["magnification_matched"] = dict(paired_with_frozen=pair,
        method=("The 2024 mosaic is de-magnified by the current homologous model (t_conv, centre) before the frozen NCC "
                "measures the residual shift r; the displacement is k0 (X - c0) + (1 + k0) r. Iterated to convergence. "
                "Inside a patch the remaining field is ~(k - k0)(x - c), so in-patch magnification and position assignment "
                "drop to second order. 'inj_prewarp' runs it on the injection (truth 1100) from an offset start (1090, "
                "centre +0.5\"/-0.5\") as a test."),
        results=PW)
    # ---- 4. magnification note
    out["in_patch_magnification"] = dict(
        claim_verified=("Yes. crab_blind_age.refine() fits x/y shift, gain and offset only (least_squares over p = [dx, dy, "
                        "gain, offset] with ndimage.shift), and ncc_fft() is a pure translation search. No scale term."),
        k_over_baseline=float(np.mean([(r["t2"] - r["t1"]) / (r["t1"] - prim["t_conv"]) for r in kept])),
        differential_shift_edge_to_edge_arcsec={str(s): float(s * np.mean([(r["t2"] - r["t1"]) / (r["t1"] - prim["t_conv"]) for r in kept])) for s in SIZES},
        effect_on_real_data_yr={str(s): PW["real_prewarp"][str(s)]["weighted"]["t_conv"] - size_fits[str(s)]["weighted"]["t_conv"] for s in SIZES},
        effect_in_injection_yr={str(s): INJ[f"seed1|{s}"]["bias_weighted"] for s in SIZES})
    return out


# ------------------------------------------------------------------ figure
def figure(out, png, pdf):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7.5, "axes.labelsize": 7.5, "xtick.labelsize": 7,
                         "ytick.labelsize": 7, "legend.fontsize": 7, "pdf.fonttype": 42, "ps.fonttype": 42,
                         "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
    INK, MUTE, OURS, LIT, ALT, WARP = "#1d1d1f", "#6e6e73", "#0b5cad", "#b8860b", "#8e3b9a", "#2a8a57"
    fig, (a, b) = plt.subplots(1, 2, figsize=(6.5, 2.45), gridspec_kw=dict(width_ratios=[1.12, 1], wspace=0.3))
    S = out["sectors"]
    # (a) PA sectors
    mw = S["martin2025"]["wedges"]
    pa_m = np.array([w["pa_deg"] for w in mw]); t_m = np.array([w["t_conv"] for w in mw])
    o = np.argsort(pa_m); pa_m, t_m = pa_m[o], t_m[o]
    a.plot(np.r_[pa_m, pa_m[0] + 360], np.r_[t_m, t_m[0]], "-", color=LIT, lw=0.9, alpha=0.9, zorder=1)
    a.plot(pa_m, t_m, "o", ms=2.6, color=LIT, zorder=2)
    a.plot([], [], "-o", ms=2.6, lw=0.9, color=LIT, label="Martin+2025 (digitised)")
    for key, col, mk, dx, lab in (("primary_centre", OURS, "o", -4, "blind, 20″ sectors"),
                                  ("magnification_matched_20", ALT, "s", 4, "magnification-matched")):
        sec = S[key]["pa_sectors"]
        pa = np.array([x["pa_centre_deg"] for x in sec]) + dx
        t = np.array([x["t_conv"] for x in sec]); e = np.array([x["sd"] for x in sec])
        a.errorbar(pa, t, yerr=e, fmt=mk, ms=3.6 if mk == "o" else 3.0, color=col, mfc=col if mk == "o" else "white",
                   mew=0.9, elinewidth=0.8, capsize=0, zorder=4, label=lab)
    P = out["primary"]
    a.axhline(P["t_conv"], color=OURS, lw=0.6, ls="--", zorder=0, label=f"blind, all patches {P['t_conv']:.1f}")
    a.set_xlim(-20, 365); a.set_xticks(range(0, 361, 45))
    a.set_xticklabels(["N 0", "45", "E 90", "135", "S 180", "225", "W 270", "315", "N"])
    a.set_xlabel("position angle about the expansion centre (°, E of N)")
    a.set_ylabel("convergence date (CE)")
    lo = min(np.min(t_m), min(x["t_conv"] - x["sd"] for k in ("primary_centre", "magnification_matched_20") for x in S[k]["pa_sectors"]))
    hi = max(np.max(t_m), max(x["t_conv"] + x["sd"] for k in ("primary_centre", "magnification_matched_20") for x in S[k]["pa_sectors"]))
    a.set_ylim(lo - 4, hi + 15)
    a.legend(loc="upper left", frameon=False, handlelength=1.3, borderaxespad=0.1, ncol=2, columnspacing=0.9, handletextpad=0.4)
    a.set_title("(a) date by position angle", loc="left", fontsize=8, color=INK, pad=3)
    # (b) patch size
    Z = out["size_extrapolation"]; sizes = np.array(SIZES)
    tw = np.array([Z["by_size"][str(s)]["weighted"]["t_conv"] for s in SIZES]); sw = np.array([Z["by_size"][str(s)]["weighted"]["sd"] for s in SIZES])
    b.axhspan(1108.26 - 5.14, 1108.26 + 5.14, color=WARP, alpha=0.12, lw=0, zorder=0)
    b.axhline(1108.26, color=WARP, lw=0.8, zorder=0)
    b.text(47.5, 1108.26 + 5.14 + 0.5, "whole-image warp fit 1108.3 ± 5.1", color=WARP, ha="right", va="bottom", fontsize=7)
    b.errorbar(sizes, tw, yerr=sw, fmt="o", ms=3.6, color=OURS, elinewidth=0.8, capsize=0, zorder=4, label="blind method (patch fit)")
    L = Z["linear_in_size2"]; xx = np.linspace(0, 42, 100)
    b.plot(xx, L["t0"] + L["slope"] * xx ** 2, "-", color=OURS, lw=0.7, alpha=0.7, zorder=2)
    L1 = Z["linear_in_size"]
    b.plot(xx, L1["t0"] + L1["slope"] * xx, ":", color=OURS, lw=0.8, alpha=0.7, zorder=2)
    b.errorbar([0], [L["t0"]], yerr=[L["t0_sd"]], fmt="D", ms=3.4, color=OURS, mfc="white", mew=0.9, elinewidth=0.8, capsize=0, zorder=5,
               label="zero-size extrapolation (∝ size²; dotted ∝ size)")
    MM = out["magnification_matched"]["results"]["real_prewarp"]
    tp = np.array([MM[str(s)]["weighted"]["t_conv"] for s in SIZES]); sp = np.array([MM[str(s)]["weighted"]["sd"] for s in SIZES])
    b.errorbar(sizes + 1.2, tp, yerr=sp, fmt="s", ms=3.0, color=ALT, mfc="white", mew=0.9, elinewidth=0.8, capsize=0, zorder=4,
               label="magnification-matched remeasurement")
    E = out["eiv_20arcsec"]["sigma_u_max_from_scatter"]["odr"]
    b.errorbar([21.8 + 1.2], [E["t_conv"]], yerr=[E["sd"]], fmt="^", ms=3.4, color=INK, mfc="white", mew=0.9, elinewidth=0.8, capsize=0,
               zorder=4, label="errors-in-variables (ODR), 20″")
    b.set_xlim(-3, 48); b.set_xticks([0, 10, 20, 40])
    b.set_xlabel("patch size (arcsec)")
    allv = np.r_[tw - sw, tw + sw, tp - sp, tp + sp, L["t0"] - L["t0_sd"], L["t0"] + L["t0_sd"], 1108.26 + 5.14, 1108.26 - 5.14]
    b.set_ylim(np.min(allv) - 20, np.max(allv) + 3)
    b.legend(loc="lower left", frameon=False, handlelength=1.4, borderaxespad=0.2, ncol=1)
    b.set_title("(b) date against patch size", loc="left", fontsize=8, color=INK, pad=3)
    for ax in (a, b):
        ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
        ax.tick_params(length=2.5, color=MUTE)
    a.set_title("post-unblinding, not blind", loc="right", fontsize=7, color=MUTE, style="italic", pad=3)
    fig.subplots_adjust(left=0.075, right=0.99, top=0.91, bottom=0.17)
    fig.savefig(png, dpi=300); fig.savefig(pdf)


def main():
    warnings.filterwarnings("ignore")
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", required=True); ap.add_argument("--gaia", required=True)
    ap.add_argument("--cache", default=None); ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--n-boot", type=int, default=1000); ap.add_argument("--figure-only", action="store_true")
    a = ap.parse_args(); work = Path(a.work); cache = Path(a.cache) if a.cache else work.parent / "robustness"
    if a.figure_only: out = json.loads(OUT.read_text())
    else:
        out = analyse(work, cache, a.jobs, a.gaia, a.n_boot)
        OUT.write_text(json.dumps(out, indent=1))
    figure(out, FIG / "crab_robustness.png", FIG / "crab_robustness.pdf")
    print("wrote", OUT)


if __name__ == "__main__":
    main()
