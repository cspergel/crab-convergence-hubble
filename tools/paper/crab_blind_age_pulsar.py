"""Follow-up A of the Crab blind age protocol: the pulsar's proper motion from every usable HST image.

Pre-registered in docs/research/2026-12-01-crab-blind-age-protocol.md ("Follow-up A", commit 37f03c7), designed after
the original measurement (2) failed. It does not replace (2). Steps:

    python -I tools/paper/crab_blind_age_pulsar.py manifest --out <manifest.json>
    python -I tools/paper/crab_blind_age_pulsar.py download --manifest <manifest.json> --dir <new empty dir>
    python -I tools/paper/crab_blind_age_pulsar.py measure --manifest M --dir D --gaia CSV --sealed SEALED_A --work W [--jobs 6]
    python -I tools/paper/crab_blind_age_pulsar.py fit --work W --sealed SEALED_A --centre-json <results_unblinded.json of the frozen run>

SELECTION (the protocol's rule): HST imaging in MAST within 5" of the pulsar, WFPC2 / ACS (WFC, HRC) / WFC3-UVIS, public,
calibration level 3, one standard-pipeline association drizzled product per association (drc preferred to drz; the
HAP per-visit and sky-cell products duplicate those exposures or span many visits), total exposure >= 30 s, then per
image: the pulsar inside with no zero-weight pixel in its +-1" box, >= 8 Gaia registration stars with rms <= 0.05",
the pulsar not saturated / not a failed fit (crab_blind_age.pulsar_fit's tests).
METHOD per image: crab_blind_age.register (Gaia stars, the pulsar excluded) and crab_blind_age.pulsar_fit (Gaussian,
r = 0.35"), similarity and affine. BLINDING: delta_mu (sealed, uniform +-1.5 mas/yr per axis) times (t - 2016.0) is
added to every position as it is measured. CRAB_UNBLIND=1 sets it to zero.
FIT: weighted linear fit of position against epoch per axis with an extra scatter (chi2/dof = 1); systematics from
the jackknife over visit dates and over instruments (standard jackknife) and |affine - similarity|. TRACE-BACK and TEST
against the centre of the frozen convergence fit (not refitted): closest approach < 3 sigma (Monte Carlo) or FAIL.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import warnings
from pathlib import Path

import numpy as np

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
INSTR = ("WFPC2", "ACS/WFC", "ACS/HRC", "WFC3/UVIS")
PSR = (83.633083, 22.014500)


def sealed_a(path):
    if os.environ.get("CRAB_UNBLIND") == "1": return {"dmux": 0.0, "dmuy": 0.0}, False
    return json.loads(Path(path).read_text()), True


def manifest(a):
    from astroquery.mast import Observations
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    obs = Observations.query_criteria(coordinates=SkyCoord(*PSR, unit="deg"), radius=5 * u.arcsec, obs_collection="HST",
                                      dataproduct_type="image", intentType="science")
    def svm(oid):                                # a HAP single-visit, single-filter product (not a sky cell, not total)
        return oid.startswith("hst_") and not oid.startswith("hst_skycell") and "_total_" not in oid
    base = [(str(o["instrument_name"]).startswith(INSTR)) and str(o["dataRights"]).upper() == "PUBLIC" and int(o["calib_level"]) == 3
            and float(o["t_exptime"]) >= 30 and str(o["filters"]) != "detection" for o in obs]
    std = {(str(o["obs_id"]).lower()[:6], str(o["filters"])) for o, b in zip(obs, base) if b and not str(o["obs_id"]).startswith("hst_")}
    keep = []
    for o, b in zip(obs, base):
        oid = str(o["obs_id"]).lower()
        if not b: keep.append(False)
        elif not oid.startswith("hst_"): keep.append(True)
        else: keep.append(svm(oid) and (oid.split("_")[-1][:6], str(o["filters"])) not in std)   # no duplicate of a standard product
    sel = obs[keep]
    prods = Observations.get_product_list(sel)
    out = []
    for o in sel:
        oid = str(o["obs_id"]).lower()
        p = prods[[str(q["obs_id"]).lower() == oid and str(q["productSubGroupDescription"]).upper() in ("DRC", "DRZ")
                   and str(q["productType"]).upper() == "SCIENCE" and "_total_" not in str(q["productFilename"]).lower() for q in prods]]
        if len(p) == 0: continue
        drc = [q for q in p if str(q["productSubGroupDescription"]).upper() == "DRC"]
        q = drc[0] if drc else p[0]
        out.append(dict(obs_id=oid, instrument=str(o["instrument_name"]), filter=str(o["filters"]), t_min=float(o["t_min"]),
                        exptime=float(o["t_exptime"]), proposal=str(o["proposal_id"]), file=str(q["productFilename"]),
                        uri=str(q["dataURI"]), size=int(q["size"]) if q["size"] is not None else -1))
    Path(a.out).write_text(json.dumps(out, indent=1))
    print(len(obs), "observations;", len(sel), "pass the archive rule;", len(out), "with a drizzled association product;",
          round(sum(max(0, o["size"]) for o in out) / 1e9, 2), "GB")


def download(a):
    from astroquery.mast import Observations
    M = json.loads(Path(a.manifest).read_text()); d = Path(a.dir); d.mkdir(parents=True, exist_ok=True)
    for i, m in enumerate(M):
        f = d / m["file"]
        if f.exists() and f.stat().st_size > 0: continue
        Observations.download_file(m["uri"], local_path=str(f))
        print(i + 1, "/", len(M), m["file"], flush=True)


def _one(args):
    path, gaia_csv, dmux, dmuy = args
    import crab_blind_age as cb
    cb.SCALE_FROM_DET = True                       # Follow-up A: the pixel scale from the CD determinant
    try:
        reg = cb.register(path, gaia_csv)
    except Exception as e:
        return dict(file=Path(path).name, status=f"registration error: {e!r}"[:200])
    if reg is None: return dict(file=Path(path).name, status="registration failed")
    base = dict(file=Path(path).name, epoch=reg["epoch"], n_stars=reg["n"], rms=reg["rms_arcsec"], pix=reg["pix_arcsec"])
    if reg["n"] < 8 or reg["rms_arcsec"] > 0.05: return dict(base, status="registration below the rule")
    out = dict(base, status="ok")
    for kind in ("sim", "aff"):
        try: f = cb.pulsar_fit(path, reg, 0.35, "gauss", kind)
        except Exception as e: f = None; out["err_" + kind] = repr(e)[:200]
        if f is None: return dict(base, status=f"pulsar not measurable ({kind})")
        dt = reg["epoch"] - 2016.0
        out[kind] = dict(X=f["X"] + dmux * dt / 1e3, Y=f["Y"] + dmuy * dt / 1e3, sd=[math.hypot(f["cen_sd"][0], f["reg_sd"][0]), math.hypot(f["cen_sd"][1], f["reg_sd"][1])],
                         saturated=f["saturated"], sigma_px=f["sigma_px"], star_sigma_px=f["star_sigma_px"])
    return out


def measure(a):
    from concurrent.futures import ProcessPoolExecutor
    S, blinded = sealed_a(a.sealed)
    M = json.loads(Path(a.manifest).read_text()); d = Path(a.dir); work = Path(a.work); work.mkdir(parents=True, exist_ok=True)
    tag = "blinded" if blinded else "unblinded"
    jobs = [(str(d / m["file"]), a.gaia, S["dmux"], S["dmuy"]) for m in M if (d / m["file"]).exists()]
    res = []
    with ProcessPoolExecutor(max_workers=int(a.jobs)) as ex:
        for r in ex.map(_one, jobs):
            res.append(r); print(r["file"], r["status"], flush=True)
    meta = {m["file"]: m for m in M}
    for r in res: r.update({k: meta[r["file"]][k] for k in ("instrument", "filter", "proposal", "obs_id")})
    (work / f"pulsar_images_{tag}.json").write_text(json.dumps(res, indent=1))


def linfit(t, x, s, t0):
    """Weighted linear fit x = a + b (t - t0) with an extra scatter so chi2/dof = 1; returns a, b, cov, extra."""
    def solve(ex):
        w = 1 / (s ** 2 + ex ** 2); A = np.c_[np.ones_like(t), t - t0]
        C = np.linalg.inv(A.T @ (A * w[:, None])); p = C @ (A.T @ (w * x)); chi2 = float(np.sum(w * (x - A @ p) ** 2))
        return p, C, chi2
    lo, hi = 0.0, 0.5
    p, C, chi2 = solve(0.0)
    if chi2 / max(1, len(t) - 2) > 1:
        for _ in range(50):
            mid = 0.5 * (lo + hi); p, C, chi2 = solve(mid)
            if chi2 / max(1, len(t) - 2) > 1: lo = mid
            else: hi = mid
        ex = hi; p, C, chi2 = solve(ex)
    else: ex = 0.0
    return p, C, ex


def motion(rows, kind, t0):
    t = np.array([r["epoch"] for r in rows])
    out = {}
    for ax, k in ((0, "X"), (1, "Y")):
        x = np.array([r[kind][k] for r in rows]); s = np.array([r[kind]["sd"][ax] for r in rows])
        p, C, ex = linfit(t, x, s, t0)
        out[k] = dict(pos=float(p[0]), mu=float(p[1] * 1e3), pos_sd=float(math.sqrt(C[0, 0])), mu_sd=float(math.sqrt(C[1, 1]) * 1e3), extra=float(ex))
    return out


def jackknife(rows, kind, t0, key):
    groups = sorted({key(r) for r in rows})
    if len(groups) < 3: return None
    th = np.array([[motion([r for r in rows if key(r) != g], kind, t0)[k]["mu"] for k in ("X", "Y")] for g in groups])
    n = len(groups)
    return dict(groups=[str(g) for g in groups], sd=[float(math.sqrt((n - 1) / n * np.sum((th[:, i] - th[:, i].mean()) ** 2))) for i in (0, 1)])


def fit(a):
    S, blinded = sealed_a(a.sealed); tag = "blinded" if blinded else "unblinded"
    work = Path(a.work)
    R = json.loads((work / f"pulsar_images_{tag}.json").read_text())
    ok = [r for r in R if r["status"] == "ok"]          # a saturated pulsar measured by its wings counts (the protocol's rule)
    epochs = sorted({round(r["epoch"], 2) for r in ok})
    C0 = json.loads(Path(a.centre_json).read_text())["expansion"]["primary"]
    c = np.array(C0["centre"]); c_sd = np.array(C0["centre_sd"]); t_conv = C0["t_conv"]
    t_conv_err = math.hypot(C0["t_conv_sd"], json.loads(Path(a.centre_json).read_text())["expansion"]["t_conv_sys"])
    t1 = C0["t1_mean"]
    out = dict(state=tag, n_images=len(R), n_used=len(ok), epochs=epochs, n_epochs=len(epochs),
               baseline_yr=float(max(r["epoch"] for r in ok) - min(r["epoch"] for r in ok)) if ok else 0.0,
               status_counts={s: sum(1 for r in R if r["status"] == s) for s in sorted({r["status"] for r in R})})
    if len(epochs) < 4 or out["baseline_yr"] < 15:
        out["failed"] = True; out["reason"] = "too few epochs or too short a baseline"
        (work / f"followup_a_{tag}.json").write_text(json.dumps(out, indent=1)); print(json.dumps(out, indent=1)); return
    t0 = float(np.mean([r["epoch"] for r in ok]))
    m_sim = motion(ok, "sim", t0); m_aff = motion(ok, "aff", t0)
    jk_e = jackknife(ok, "sim", t0, lambda r: round(r["epoch"], 2))
    jk_i = jackknife(ok, "sim", t0, lambda r: r["instrument"].split("/")[0])
    mu = np.array([m_sim["X"]["mu"], m_sim["Y"]["mu"]]); mu_stat = np.array([m_sim["X"]["mu_sd"], m_sim["Y"]["mu_sd"]])
    # added while blinded (a deviation): wings-fit (saturated) positions sit ~11 mas from unsaturated ones, which neither
    # jackknife sees, so |unsaturated only - all| enters the systematic budget (the primary keeps every image, as the rule says)
    uns = [r for r in ok if not r["sim"]["saturated"]]
    m_uns = motion(uns, "sim", t0) if len({round(r["epoch"], 2) for r in uns}) >= 4 else None
    d_uns = np.array([m_uns["X"]["mu"] - m_sim["X"]["mu"], m_uns["Y"]["mu"] - m_sim["Y"]["mu"]]) if m_uns else np.zeros(2)
    sys_ = np.sqrt(np.array(jk_e["sd"] if jk_e else [0, 0]) ** 2 + np.array(jk_i["sd"] if jk_i else [0, 0]) ** 2
                   + np.array([m_aff["X"]["mu"] - m_sim["X"]["mu"], m_aff["Y"]["mu"] - m_sim["Y"]["mu"]]) ** 2 + d_uns ** 2)
    P0 = np.array([m_sim["X"]["pos"], m_sim["Y"]["pos"]]); P0_sd = np.array([m_sim["X"]["pos_sd"], m_sim["Y"]["pos_sd"]])

    def trace(mu_, P_, c_):
        m = np.hypot(*mu_) / 1e3; u = mu_ / 1e3 / m; r = P_ - c_
        return t0 - (r @ u) / m, r[0] * u[1] - r[1] * u[0]
    tb, b = trace(mu, P0, c)
    rng = np.random.default_rng(17); n = 40000
    MU = mu + rng.normal(0, 1, (n, 2)) * np.hypot(mu_stat, sys_); PP = P0 + rng.normal(0, 1, (n, 2)) * P0_sd
    CC = c + rng.normal(0, 1, (n, 2)) * c_sd
    TB = np.empty(n); BB = np.empty(n)
    for i in range(n): TB[i], BB[i] = trace(MU[i], PP[i], CC[i])
    common = 3.0 * abs(t_conv - tb) / max(np.hypot(*mu), 1e-9)
    tb_sd = float(math.hypot(TB.std(), common)); b_sd = float(BB.std())
    passed = abs(b) < 3 * b_sd
    out.update(t0=t0, motion_similarity=m_sim, motion_affine=m_aff, motion_unsaturated_only=m_uns, n_unsaturated=len(uns),
               unsaturated_epochs=len({round(r["epoch"], 2) for r in uns}), jackknife_epoch=jk_e, jackknife_instrument=jk_i,
               mu_mas_yr=mu.tolist(), mu_stat=mu_stat.tolist(), mu_sys=sys_.tolist(), mu_total=float(np.hypot(*mu)),
               pa_deg=float(math.degrees(math.atan2(mu[0], mu[1])) % 360), closest_approach_arcsec=float(b), closest_approach_sd=b_sd,
               test_passed=bool(passed), failed=not passed, t_birth=float(tb), t_birth_sd=tb_sd, t_birth_mc_sd=float(TB.std()), common_motion_sys=float(common),
               centre=c.tolist(), centre_sd=c_sd.tolist(), frozen_t_conv=t_conv, frozen_t_conv_err=t_conv_err,
               per_instrument={k: sum(1 for r in ok if r["instrument"].startswith(k)) for k in ("WFPC2", "ACS", "WFC3")})
    if passed:
        rng2 = np.random.default_rng(3)
        tc = t_conv + rng2.normal(0, t_conv_err, n); tbr = tb + rng2.normal(0, tb_sd, n)
        kap = (t1 - tbr) / (t1 - tc); x = 2 * (kap - 1) / (2 - kap); k0 = (t1 - tb) / (t1 - t_conv)
        out["acceleration"] = dict(kappa=float(k0), kappa_sd=float(kap.std()), x=float(2 * (k0 - 1) / (2 - k0)), x_sd=float(x.std()),
                                   x_16_84=[float(np.percentile(x, 16)), float(np.percentile(x, 84))],
                                   constrained=bool(abs(k0 - 1) > 2 * kap.std()))
    (work / f"followup_a_{tag}.json").write_text(json.dumps(out, indent=1))
    print(json.dumps({k: v for k, v in out.items() if k not in ("jackknife_epoch",)}, indent=1))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); sp = ap.add_subparsers(dest="cmd")
    p = sp.add_parser("manifest"); p.add_argument("--out", required=True)
    p = sp.add_parser("download"); p.add_argument("--manifest", required=True); p.add_argument("--dir", required=True)
    p = sp.add_parser("measure")
    for k in ("manifest", "dir", "gaia", "sealed", "work"): p.add_argument("--" + k, required=True)
    p.add_argument("--jobs", default="6")
    p = sp.add_parser("fit")
    for k in ("work", "sealed", "centre-json"): p.add_argument("--" + k, required=True)
    a = ap.parse_args()
    {"manifest": manifest, "download": download, "measure": measure, "fit": fit}[a.cmd](a)
