"""POST-UNBLINDING, NOT BLIND: convergence checks of the magnification-matched Crab remeasurement.

Requested by an outside review on 2 Dec 2026, after the blind result and the robustness checks were known. Nothing here
changes the frozen analysis (crab_blind_age.py) or crab_robustness.py: both are imported unmodified, and their archived
results are not touched. Only new runs of crab_robustness's magnification-matched measurement ("prewarp": the 2024
mosaic is de-magnified by the current homologous model (t_conv, centre), the residual shift r is measured with the frozen
NCC, and the displacement is k0 (X - c0) + (1 + k0) r) and of the frozen fit_expansion are made.

    python -I tools/paper/crab_convergence_checks.py --work <blind work dir> --gaia <gaia.csv> [--cache DIR] [--jobs 8]

Checks:
  1. start points (20"): the matched iteration from t_conv = 1054, 1090, 1105, 1130 and 1150 CE about the archived 20"
     matched centre, and from 1090 and 1130 with that centre moved by (+-0.5", +-0.5") (all four corners), plus the
     archived start (1099.57 CE, the blinded centre) as a reproduction. Up to 10 iterations.
  2. fixed sample (20"): from the archived start, the patches fixed to the 143 accepted by both the frozen and the
     archived matched fits (key = tag|Xg|Yg, as in crab_final_checks.py), fitted with clipping disabled, so numerical
     convergence is separated from selection changes.
  3. WFC3 pixel scale: crab_blind_age.SCALE_FROM_DET = True (set at import; the frozen file is not edited). Only the six
     rotated WFC3 images change (the WFPC2 drizzles are north-up, CD1_2 = 0, where both conventions give 0.1"). They
     are re-registered on Gaia, the 2024 mosaic is rebuilt exactly as crab_blind_age.run() builds it (checked by
     rebuilding it with the frozen convention and comparing to the archived mosaic), and the frozen measurement and the
     matched iteration (from the archived start) are rerun.
  4. 40": the matched iteration from the archived start and from the archived 20" result (1108.29 CE, its centre),
     up to 10 iterations.

Stopping: the archived rule (|dt| < 0.3 yr and centre change < 0.1") is recorded as `converged`; each run then continues
until a tighter rule (|dt| < 0.05 yr and centre change < 0.02") or 10 iterations, to show where the iteration settles.
Raw per-iteration measurements are cached under <cache> (default <work>/../convergence).
Writes results/crab_convergence_checks.json.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import shutil
import sys
import time
import warnings
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import crab_blind_age as cb  # noqa: E402  (frozen; imported, never modified)
import crab_robustness as cr  # noqa: E402  (imported, never modified)
from crab_blind_age import fit_expansion  # noqa: E402

OUT = cr.FIG / "crab_convergence_checks.json"
LABEL = "POST-UNBLINDING, NOT BLIND"
MAX_IT = 10
RULE_ARCHIVED = (0.3, 0.1)      # |dt| yr, centre change arcsec (crab_robustness.measure)
RULE_TIGHT = (0.05, 0.02)
N_BOOT = 1000
WFC3 = "if85"


def key(r):
    return f"{r['tag']}|{r['Xg']:.2f}|{r['Yg']:.2f}"


# ------------------------------------------------------------------ workers
def _init_worker(work, gaia, det):
    cb.SCALE_FROM_DET = bool(det)          # not used on the measurement path (registrations are cached); set for clarity
    cr._init(work, gaia)


def _job(spec):
    return cr.job(spec)


# ------------------------------------------------------------------ the SCALE_FROM_DET work dir
def build_det_workdir(work, gaia, cache):
    """Registrations with the pixel scale from det(CD), and the 2024 mosaic rebuilt from them as crab_blind_age.run()."""
    wd = cache / "work_det"; wd.mkdir(parents=True, exist_ok=True)
    regf, mosf, chk = wd / "registrations.json", wd / "mosaic2024.npz", wd / "mosaic_rebuild_check.json"
    REG0 = json.loads((work / "registrations.json").read_text())
    if not chk.exists():                               # the mosaic recipe reproduces the archived mosaic
        t = time.time()
        M0 = _mosaic(REG0, gaia)
        z = np.load(work / "mosaic2024.npz")
        res = dict(box_equal=bool(tuple(int(v) for v in z["box"]) == tuple(M0["box"])))
        if res["box_equal"]:
            res.update(hp_max_abs_diff=float(np.max(np.abs(z["hp"] - M0["hp"]))), hp_rms=float(np.std(z["hp"][z["ok"]])),
                       ok_equal=bool((z["ok"] == M0["ok"]).all()), mask_equal=bool((z["mask"] == M0["mask"]).all()),
                       epoch_max_abs_diff=float(np.max(np.abs(z["epoch"] - M0["epoch"]))))
        chk.write_text(json.dumps(res, indent=1)); print("mosaic rebuild check", res, round(time.time() - t), "s", flush=True)
    if not regf.exists():
        cb.SCALE_FROM_DET = True
        REG = {}
        for k, r0 in REG0.items():                     # same keys, same order (run() takes w2000[:1] for the star mask)
            if k.startswith(WFC3):
                r = cb.register(r0["file"], gaia)
                REG[k] = r; print("re-registered", k, "scale", round(r["pix_arcsec"], 5), "n", r["n"], "rms", round(r["rms_arcsec"], 4), flush=True)
            else:
                REG[k] = r0                            # CD1_2 = 0: the scale is the same either way
        cb.SCALE_FROM_DET = False
        regf.write_text(json.dumps(REG))
    REG = json.loads(regf.read_text())
    if not mosf.exists():
        t = time.time(); M = _mosaic(REG, gaia)
        np.savez_compressed(mosf, box=np.array(M["box"]), hp=M["hp"], ok=M["ok"], epoch=M["epoch"], mask=M["mask"])
        print("det-scale mosaic", M["box"], round(time.time() - t), "s", flush=True)
    return wd, REG, json.loads(chk.read_text())


def _mosaic(REG, gaia):
    """crab_blind_age.run()'s 2024 mosaic, line for line."""
    usable = {k: r for k, r in REG.items() if r["n"] >= 8 and r["rms_arcsec"] <= 0.05}
    w2000 = [k for k in usable if "wfpc2" in k and "_wf_drz" in k]; w2024 = [k for k in usable if k.startswith(WFC3)]
    sig2000 = float(np.median([usable[k]["star_sigma_px"] * usable[k]["pix_arcsec"] for k in w2000]))
    parts = [(cb.on_frame(usable[k], smooth_to=sig2000), usable[k]["epoch"]) for k in w2024]
    i0 = min(p[0][0][0] for p in parts); i1 = max(p[0][0][1] for p in parts)
    j0 = min(p[0][0][2] for p in parts); j1 = max(p[0][0][3] for p in parts)
    acc = np.zeros((j1 - j0, i1 - i0)); cnt = np.zeros_like(acc); ep = np.zeros_like(acc)
    for (box, V, ok), e in parts:
        sl = (slice(box[2] - j0, box[3] - j0), slice(box[0] - i0, box[1] - i0))
        acc[sl] += np.where(ok, V, 0); cnt[sl] += ok; ep[sl] += np.where(ok, e, 0)
    ok = cnt > 0; V = np.where(ok, acc / np.maximum(cnt, 1), 0); E = np.where(ok, ep / np.maximum(cnt, 1), 0)
    box = (i0, i1, j0, j1)
    return dict(box=box, hp=cb.hpass(V, ok), ok=ok, epoch=E.astype(np.float32),
                mask=cb.star_mask_frame(gaia, [float(np.mean([usable[k]["epoch"] for k in w2024]))] + [usable[k]["epoch"] for k in w2000[:1]], box))


# ------------------------------------------------------------------ cached measurements
class Measurer:
    """One pool per work dir; every (variant, kind, size, tc0, c0) measurement cached as a file."""

    def __init__(self, variants, gaia, cache, n_jobs):
        self.variants, self.gaia, self.cache, self.n_jobs = variants, gaia, cache, n_jobs
        self.pools = {}
        (cache / "raw").mkdir(parents=True, exist_ok=True)

    def _file(self, variant, kind, ps, tc0, c0):
        ident = f"{variant}|{kind}|{ps:g}|{tc0:.6f}|{c0[0]:.6f}|{c0[1]:.6f}" if kind == "prewarp" else f"{variant}|{kind}|{ps:g}"
        return self.cache / "raw" / f"{variant}_{kind}_{ps:g}_{hashlib.sha1(ident.encode()).hexdigest()[:12]}.json", ident

    def pool(self, variant):
        if variant not in self.pools:
            from multiprocessing import Pool
            work, det = self.variants[variant]
            self.pools[variant] = Pool(self.n_jobs, initializer=_init_worker, initargs=(str(work), self.gaia, det))
        return self.pools[variant]

    def close(self):
        for p in self.pools.values(): p.close(); p.join()
        self.pools = {}

    def many(self, reqs):
        """reqs: list of (variant, kind, ps, tc0, c0). Returns {ident: rows}."""
        out, todo = {}, {}
        for v, kind, ps, tc0, c0 in reqs:
            f, ident = self._file(v, kind, ps, tc0, c0)
            if ident in out or ident in todo: continue
            if f.exists():
                d = json.loads(f.read_text()); assert d["ident"] == ident; out[ident] = d["rows"]
            else: todo[ident] = (f, v, kind, ps, tc0, c0)
        by_v = {}
        for ident, (f, v, kind, ps, tc0, c0) in todo.items(): by_v.setdefault(v, []).append(ident)
        for v, idents in by_v.items():
            work, _ = self.variants[v]
            reg = json.loads((Path(work) / "registrations.json").read_text())
            usable = {k: r for k, r in reg.items() if r["n"] >= 8 and r["rms_arcsec"] <= 0.05}
            w2000 = sorted(k for k in usable if "wfpc2" in k and "_wf_drz" in k)
            specs = []
            for ident in idents:
                f, _, kind, ps, tc0, c0 = todo[ident]
                for k in w2000:
                    specs.append(dict(kind=kind, k=k, ps=ps, tc0=float(tc0) if tc0 is not None else None,
                                      c0=[float(c0[0]), float(c0[1])] if c0 is not None else None, ident=ident))
            t = time.time()
            res = self.pool(v).map(_job, specs, chunksize=1)
            print(f"  measured {len(idents)} x {len(w2000)} pointings ({v}) in {round(time.time() - t)} s", flush=True)
            got = {i: [] for i in idents}
            for o in res: got[o["spec"]["ident"]].extend(o["rows"])
            for ident, rows in got.items():
                f = todo[ident][0]
                f.write_text(json.dumps(dict(ident=ident, rows=rows))); out[ident] = rows
        return out


# ------------------------------------------------------------------ the iterated runs
class Run:
    def __init__(self, name, ps, tc0, c0, variant="frozen_scale", fixed=None, test=""):
        self.name, self.ps, self.variant, self.fixed, self.test = name, ps, variant, fixed, test
        self.start = dict(t_conv=float(tc0), centre=[float(c0[0]), float(c0[1])])
        self.tc0, self.c0 = float(tc0), [float(c0[0]), float(c0[1])]
        self.hist, self.rows = [], []
        self.conv_it, self.tight_it, self.active = None, None, True

    def req(self):
        return (self.variant, "prewarp", self.ps, self.tc0, self.c0)

    def step(self, rows, archived_keys):
        rr = cr.cut40(rows)
        n_missing = None
        if self.fixed is not None:
            have = {key(r) for r in rr}; n_missing = len(self.fixed - have)
            rr = [r for r in rr if key(r) in self.fixed]
            F = fit_expansion(rr, n_boot=2, clip=np.inf)
        else:
            F = fit_expansion(rr, n_boot=2)
        acc = sorted(key(r) for r, k in zip(rr, F["kept"]) if k)
        prev = set(self.hist[-1]["accepted"]) if self.hist else None
        dt = F["t_conv"] - self.tc0; dc = math.hypot(F["centre"][0] - self.c0[0], F["centre"][1] - self.c0[1])
        it = len(self.hist)
        h = dict(iteration=it, tc0=self.tc0, c0=list(self.c0), t_conv=F["t_conv"], centre=F["centre"], rho=F["rho"],
                 extra_scatter=F["extra_scatter"], n_accepted=F["n"], n_eligible=F["n_all"], dt=dt, dcentre=dc,
                 added_vs_previous=(len(set(acc) - prev) if prev is not None else None),
                 removed_vs_previous=(len(prev - set(acc)) if prev is not None else None),
                 vs_archived=_overlap(acc, archived_keys), accepted=acc)
        if n_missing is not None: h["fixed_keys_missing"] = n_missing
        self.hist.append(h); self.rows.append(rr)
        print(f"  {self.name:24s} it {it} tc0 {self.tc0:8.2f} -> {F['t_conv']:8.2f}  c ({F['centre'][0]:.3f}, {F['centre'][1]:.3f})"
              f"  n {F['n']}/{F['n_all']}  dt {dt:+.2f} dc {dc:.3f}", flush=True)
        if self.conv_it is None and abs(dt) < RULE_ARCHIVED[0] and dc < RULE_ARCHIVED[1]: self.conv_it = it
        if abs(dt) < RULE_TIGHT[0] and dc < RULE_TIGHT[1]: self.tight_it = it
        self.tc0, self.c0 = F["t_conv"], list(F["centre"])
        if self.tight_it is not None or len(self.hist) >= MAX_IT: self.active = False

    def summary(self, n_boot):
        def final(i):
            rr = self.rows[i]
            F = fit_expansion(rr, n_boot=n_boot, clip=np.inf) if self.fixed is not None else fit_expansion(rr, n_boot=n_boot)
            h = self.hist[i]
            return dict(iteration=i, t_conv=F["t_conv"], t_conv_sd=F["t_conv_sd"], centre=F["centre"], centre_sd=F["centre_sd"],
                        rho=F["rho"], extra_scatter=F["extra_scatter"], n_accepted=F["n"], n_eligible=F["n_all"],
                        vs_archived=h["vs_archived"])
        last = len(self.hist) - 1
        ts = [h["t_conv"] for h in self.hist]
        tail = ts[2:] if len(ts) > 3 else ts
        return dict(name=self.name, test=self.test, patch_arcsec=self.ps, variant=self.variant, start=self.start,
                    fixed_sample=(len(self.fixed) if self.fixed is not None else None),
                    converged=self.conv_it is not None, converged_at_iteration=self.conv_it,
                    settled_tight=self.tight_it is not None, settled_at_iteration=self.tight_it, n_iterations=len(self.hist),
                    at_archived_rule=(final(self.conv_it) if self.conv_it is not None else None),
                    final=final(last),
                    t_conv_after_iteration_2=dict(mean=float(np.mean(tail)), sd=float(np.std(tail)), min=float(np.min(tail)),
                                                  max=float(np.max(tail)), n=len(tail)),
                    iterations=self.hist)


def _overlap(acc, ref):
    a = set(acc)
    return dict(n_common=len(a & ref), added=len(a - ref), removed=len(ref - a), jaccard=len(a & ref) / max(len(a | ref), 1))


def drive(runs, M, archived):
    step = 0
    while any(r.active for r in runs):
        act = [r for r in runs if r.active]
        print(f"step {step}: {len(act)} active runs", flush=True)
        got = M.many([r.req() for r in act])
        for r in act:
            ident = M._file(*r.req())[1]
            r.step(got[ident], archived[r.ps])
        step += 1


# ------------------------------------------------------------------ main
def main():
    warnings.filterwarnings("ignore")
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", required=True); ap.add_argument("--gaia", required=True)
    ap.add_argument("--cache", default=None); ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--n-boot", type=int, default=N_BOOT)
    ap.add_argument("--robustness-cache", default=None, help="crab_robustness cache (default <work>/../robustness)")
    a = ap.parse_args()
    work = Path(a.work); cache = Path(a.cache) if a.cache else work.parent / "convergence"
    rcache = Path(a.robustness_cache) if a.robustness_cache else work.parent / "robustness"
    cache.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    # the archived results this is compared with
    RP = json.loads((rcache / "real_prewarp.json").read_text())
    rows_frozen = json.loads((work / "patch_rows_unblinded.json").read_text())
    Rres = json.loads((work / "results_unblinded.json").read_text())["expansion"]["primary"]
    blind_start = (Rres["t_conv"], Rres["centre"])
    archived, arch_fit = {}, {}
    for ps in ("20.0", "40.0"):
        rp = cr.cut40(RP[ps]["rows"]); F = fit_expansion(rp, n_boot=2)
        archived[float(ps)] = {key(r) for r, k in zip(rp, F["kept"]) if k}
        arch_fit[ps] = dict(t_conv=F["t_conv"], centre=F["centre"], n=F["n"], n_all=F["n_all"], iterations=RP[ps]["iterations"])
    rf = cr.cut40(rows_frozen["20.0"]); Ff = fit_expansion(rf, n_boot=2)
    frozen_keys = {key(r) for r, k in zip(rf, Ff["kept"]) if k}
    common = frozen_keys & archived[20.0]
    print("archived 20\" matched", round(arch_fit["20.0"]["t_conv"], 2), len(archived[20.0]), "accepted; frozen", len(frozen_keys),
          "; common", len(common), flush=True)
    c20 = arch_fit["20.0"]["centre"]; t20 = arch_fit["20.0"]["t_conv"]

    # the SCALE_FROM_DET work dir (registrations + mosaic)
    wd, REGd, mos_check = build_det_workdir(work, a.gaia, cache)
    REG0 = json.loads((work / "registrations.json").read_text())
    det_regs = {k: dict(pix_arcsec_frozen=REG0[k]["pix_arcsec"], pix_arcsec_det=REGd[k]["pix_arcsec"], n_frozen=REG0[k]["n"],
                        n_det=REGd[k]["n"], rms_frozen=REG0[k]["rms_arcsec"], rms_det=REGd[k]["rms_arcsec"],
                        star_sigma_arcsec_frozen=REG0[k]["star_sigma_px"] * REG0[k]["pix_arcsec"],
                        star_sigma_arcsec_det=REGd[k]["star_sigma_px"] * REGd[k]["pix_arcsec"],
                        T_sim_frozen=REG0[k]["T_sim"], T_sim_det=REGd[k]["T_sim"]) for k in REG0 if k.startswith(WFC3)}

    M = Measurer({"frozen_scale": (work, False), "det_scale": (wd, True)}, a.gaia, cache, a.jobs)
    runs = []
    # 1. start points
    runs.append(Run("20_start1099.57_blindc", 20.0, *blind_start, test="1_start_points (archived start: reproduction)"))
    for t in (1054.0, 1090.0, 1105.0, 1130.0, 1150.0):
        runs.append(Run(f"20_start{t:g}", 20.0, t, c20, test="1_start_points"))
    for t in (1090.0, 1130.0):
        for sx in (+0.5, -0.5):
            for sy in (+0.5, -0.5):
                runs.append(Run(f"20_start{t:g}_c{sx:+g}{sy:+g}", 20.0, t, [c20[0] + sx, c20[1] + sy], test="1_start_points_perturbed_centre"))
    # 2. fixed sample
    runs.append(Run("20_fixed143_start1099.57", 20.0, *blind_start, fixed=common, test="2_fixed_sample"))
    # 4. 40"
    runs.append(Run("40_start1099.57_blindc", 40.0, *blind_start, test="4_patch40"))
    runs.append(Run("40_start1108.29_c20", 40.0, t20, c20, test="4_patch40"))
    # 3. SCALE_FROM_DET
    runs.append(Run("20_det_start1099.57_blindc", 20.0, *blind_start, variant="det_scale", test="3_scale_from_det"))
    try:
        drive(runs, M, archived)
        # the frozen (unmatched) measurement with the det-scale registrations, for reference
        fr = M.many([("det_scale", "frozen", 20.0, None, None)])
        rows_det_frozen = list(fr.values())[0]
    finally:
        M.close()
    print("iterations done", round(time.time() - t0), "s", flush=True)

    S = {r.name: r.summary(a.n_boot) for r in runs}
    Fd = fit_expansion(cr.cut40(rows_det_frozen), n_boot=a.n_boot)
    Ff_full = Rres

    # summaries
    def fv(s): return s["at_archived_rule"] if s["at_archived_rule"] else s["final"]
    sp = [s for s in S.values() if s["test"].startswith("1_")]
    t_rule = [fv(s)["t_conv"] for s in sp]; t_fin = [s["final"]["t_conv"] for s in sp]
    det = S["20_det_start1099.57_blindc"]; rep = S["20_start1099.57_blindc"]
    pool = [h["t_conv"] for s in sp for h in s["iterations"][2:]]
    ksets = [set(h["accepted"]) for s in sp for h in s["iterations"][1:]]
    tail = lambda s: [h["t_conv"] for h in s["iterations"][2:]]
    pooled = dict(
        note=("Iterations 2..9 of every start-point run (the first two iterations are the approach from the start). The "
              "iteration does not settle to a point: it moves within this band (iteration jitter), far smaller than the "
              "bootstrap sd."),
        n=len(pool), mean=float(np.mean(pool)), sd=float(np.std(pool)), min=float(np.min(pool)), max=float(np.max(pool)),
        run_means=dict(min=float(min(np.mean(tail(s)) for s in sp)), max=float(max(np.mean(tail(s)) for s in sp))),
        accepted_keys_iterations_1_on=dict(union=len(set.union(*ksets)), intersection=len(set.intersection(*ksets)),
                                           archived=len(archived[20.0])))
    out = dict(
        label=LABEL, source="tools/paper/crab_convergence_checks.py",
        note=("Post-unblinding convergence checks requested by an outside review on 2 Dec 2026. Not blind. The frozen "
              "analysis (crab_blind_age.py) and crab_robustness.py are imported unmodified; archived results unchanged."),
        method=dict(
            measurement=("crab_robustness.job kind 'prewarp': the 2024 WFC3 mosaic is warped by the current homologous "
                         "model (t_conv, centre c0) to the WFPC2 epoch, the residual shift r of each 2000 template is "
                         "measured with the frozen translation-only NCC (crab_blind_age.measure_pairs), and the "
                         "displacement is k0 (X - c0) + (1 + k0) r with k0 = (t2 - t1)/(t1 - t_conv,0)."),
            fit=("crab_blind_age.fit_expansion (homologous expansion + rotation, inverse-variance weights with fitted extra "
                 "scatter, 4-sigma robust clip) on patches >= 40\" from the pulsar; bootstrap sd from "
                 f"{a.n_boot} patch resamples of the stated iteration's rows. Fixed-sample run: clip disabled (clip = inf) on "
                 "the fixed patch set."),
            iteration=(f"Next start = this fit's (t_conv, centre). 'converged' = the archived rule |dt| < {RULE_ARCHIVED[0]} yr "
                       f"and centre change < {RULE_ARCHIVED[1]}\" (the value reported there is 'at_archived_rule'); each run "
                       f"continues to |dt| < {RULE_TIGHT[0]} yr and < {RULE_TIGHT[1]}\" ('settled') or {MAX_IT} iterations ('final')."),
            patch_key="tag|Xg|Yg (WFPC2 pointing and geometric patch centre, 0.01\")",
            membership="vs_archived compares the accepted keys with the archived matched run's accepted set at the same patch size",
            perturbed_centres="(+-0.5\", +-0.5\") about the archived 20\" matched centre, all four corners, for starts 1090 and 1130"),
        archived=dict(blind_primary=dict(t_conv=Rres["t_conv"], centre=Rres["centre"], t_conv_sd=Rres["t_conv_sd"], n=Rres["n"]),
                      matched_20=arch_fit["20.0"], matched_40=arch_fit["40.0"], n_accepted_20=len(archived[20.0]),
                      n_frozen_accepted_20=len(frozen_keys), n_common_frozen_matched_20=len(common)),
        start_points=dict(
            runs=[s["name"] for s in sp],
            at_archived_rule_t_conv=dict(min=float(min(t_rule)), max=float(max(t_rule)), spread=float(max(t_rule) - min(t_rule)),
                                         mean=float(np.mean(t_rule))),
            final_t_conv=dict(min=float(min(t_fin)), max=float(max(t_fin)), spread=float(max(t_fin) - min(t_fin)), mean=float(np.mean(t_fin))),
            all_converged=bool(all(s["converged"] for s in sp)),
            n_converged=int(sum(s["converged"] for s in sp)), n_runs=len(sp),
            pooled_iterations_from_2=pooled,
            reproduces_archive=dict(archived_t_conv=arch_fit["20.0"]["t_conv"],
                                    this_run_at_archived_rule=(rep["at_archived_rule"] or {}).get("t_conv"),
                                    same_first_iterations=[h["t_conv"] for h in rep["iterations"][:len(arch_fit["20.0"]["iterations"])]])),
        scale_from_det=dict(
            registrations=det_regs, mosaic_rebuild_check=mos_check,
            note=("WFPC2 drizzles are north-up (CD1_2 = 0): their scale is 0.1\" either way and their registrations are reused. "
                  "The six WFC3 images were re-registered with SCALE_FROM_DET = True and the mosaic rebuilt with run()'s recipe."),
            frozen_method=dict(t_conv=Fd["t_conv"], t_conv_sd=Fd["t_conv_sd"], centre=Fd["centre"], n=Fd["n"], n_all=Fd["n_all"],
                               shift_vs_archived_frozen=Fd["t_conv"] - Ff_full["t_conv"]),
            matched=dict(at_archived_rule=det["at_archived_rule"], final=det["final"],
                         shift_vs_archived_matched=(fv(det)["t_conv"] - arch_fit["20.0"]["t_conv"]),
                         shift_vs_this_reproduction_same_rule=(fv(det)["t_conv"] - fv(rep)["t_conv"]),
                         shift_final_vs_reproduction_final=det["final"]["t_conv"] - rep["final"]["t_conv"],
                         iterations_from_2_mean=float(np.mean(tail(det))), iterations_from_2_sd=float(np.std(tail(det))),
                         shift_iterations_from_2_mean_vs_reproduction=float(np.mean(tail(det)) - np.mean(tail(rep))),
                         shift_iterations_from_2_mean_vs_pooled_start_runs=float(np.mean(tail(det)) - np.mean(pool))),
            registration_change_max_arcsec=float(max(abs(a - b) for v in det_regs.values()
                                                     for a, b in zip(v["T_sim_det"][2:], v["T_sim_frozen"][2:]))),
            mechanism=("The Gaia registration barely moves (translation terms change by < 1e-5\"); the change enters through "
                       "the 2024 mosaic's PSF matching, smooth_to^2 - (star_sigma_px * pix_arcsec)^2, where the WFC3 star "
                       "width rises from ~0.026\" to ~0.039\" with the correct scale, so the mosaic is smoothed less.")),
        patch40=dict(runs={n: dict(converged=S[n]["converged"], at_archived_rule=S[n]["at_archived_rule"], final=S[n]["final"],
                                   iterations_from_2=S[n]["t_conv_after_iteration_2"])
                           for n in ("40_start1099.57_blindc", "40_start1108.29_c20")}),
        fixed_sample=dict(n_patches=len(common), at_archived_rule=S["20_fixed143_start1099.57"]["at_archived_rule"],
                          final=S["20_fixed143_start1099.57"]["final"],
                          iterations_from_2=S["20_fixed143_start1099.57"]["t_conv_after_iteration_2"]),
        runs=S)
    OUT.write_text(json.dumps(out, indent=1))
    print("wrote", OUT, round(time.time() - t0), "s")
    for s in S.values():
        f = s["final"]; c = s["at_archived_rule"]
        print(f"{s['name']:28s} conv {str(s['converged']):5s} at {s['converged_at_iteration']}  "
              f"rule {('%.2f +- %.2f' % (c['t_conv'], c['t_conv_sd'])) if c else '   -   '}  "
              f"final(it {f['iteration']}) {f['t_conv']:.2f} +- {f['t_conv_sd']:.2f}  n {f['n_accepted']}/{f['n_eligible']}  "
              f"vs arch {f['vs_archived']}")
    print("det frozen", round(Fd["t_conv"], 2), "vs", round(Ff_full["t_conv"], 2))


if __name__ == "__main__":
    main()
