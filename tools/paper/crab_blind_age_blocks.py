"""Post-unblinding robustness check for the blind Crab convergence date (not blind; suggested in the Dec 2 2026 review).

    python -I tools/paper/crab_blind_age_blocks.py --work <work dir of crab_blind_age.py, after unblinding>

The primary fit's statistical error resamples the accepted 20" patches one at a time. Neighbouring patches share a
WFPC2 pointing (registration, PSF, exposure) and a patch of sky, so their errors may be correlated. This script refits
the frozen primary sample (20" patches, 40" or more from the pulsar, 4-sigma clipping) and then resamples whole blocks:
  - patch:    the accepted patches one at a time (the same scheme as the primary, refitted the same way here)
  - pointing: the eight WFPC2 pointings of program 8222
  - sky_Ns:   square sky cells N arcsec across
Every refit uses the frozen fit_expansion() with clipping off (the accepted set is already fixed). Writes
results/crab_blind_age_blocks.json and the accepted patch keys used by crab_blind_age_figure.py.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from crab_blind_age import PSR, fit_expansion, frame_std  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "crab_blind_age_blocks.json"


def patch_key(r):
    return f"{r['tag']}|{r['X']:.4f}|{r['Y']:.4f}"


def accepted_rows(work):
    """The frozen primary sample and the fit's own accepted mask; checks it reproduces the archived result."""
    rows = json.loads((work / "patch_rows_unblinded.json").read_text())["20.0"]
    R = json.loads((work / "results_unblinded.json").read_text())["expansion"]["primary"]
    PX, PY = frame_std(*PSR)
    elig = [r for r in rows if math.hypot(r["X"] - PX, r["Y"] - PY) >= 40.0]
    P = fit_expansion(elig, n_boot=2)
    assert P["n"] == R["n"] and P["n_all"] == R["n_all"], (P["n"], P["n_all"], R["n"], R["n_all"])
    assert abs(P["t_conv"] - R["t_conv"]) < 1e-6, (P["t_conv"], R["t_conv"])
    kept = [r for r, k in zip(elig, P["kept"]) if k]
    rejected = [r for r, k in zip(elig, P["kept"]) if not k]
    inner = [r for r in rows if math.hypot(r["X"] - PX, r["Y"] - PY) < 40.0]
    P["t_conv_sd"] = R["t_conv_sd"]                          # the archived 1,000-resample value, not this 2-resample check
    return rows, elig, kept, rejected, inner, P


def block_boot(kept, labels, n, seed):
    rng = np.random.default_rng(seed)
    groups = {}
    for r, g in zip(kept, labels): groups.setdefault(g, []).append(r)
    keys = sorted(groups)
    T = []
    for _ in range(n):
        pick = rng.choice(len(keys), len(keys))
        sample = [r for i in pick for r in groups[keys[i]]]
        try:
            T.append(fit_expansion(sample, clip=np.inf, n_boot=1)["t_conv"])
        except Exception:
            T.append(np.nan)
    T = np.array(T, float)
    return dict(n_blocks=len(keys), n_resamples=int(np.isfinite(T).sum()), sd=float(np.nanstd(T)),
                p16=float(np.nanpercentile(T, 16)), p50=float(np.nanpercentile(T, 50)), p84=float(np.nanpercentile(T, 84)))


def main():
    import warnings
    warnings.filterwarnings("ignore")
    ap = argparse.ArgumentParser(); ap.add_argument("--work", required=True); ap.add_argument("--n", type=int, default=300)
    a = ap.parse_args(); work = Path(a.work)
    rows, elig, kept, rejected, inner, P = accepted_rows(work)
    base = fit_expansion(kept, clip=np.inf, n_boot=1)["t_conv"]
    out = dict(source="tools/paper/crab_blind_age_blocks.py (post-unblinding, not blind)",
               primary=dict(t_conv=P["t_conv"], t_conv_sd_patch_bootstrap=P["t_conv_sd"], n_accepted=P["n"], n_eligible=P["n_all"],
                            n_rejected_by_clipping=len(rejected), n_inside_40arcsec=len(inner), refit_no_clip=base),
               accepted_keys=[patch_key(r) for r in kept], schemes={})
    out["schemes"]["patch"] = block_boot(kept, list(range(len(kept))), a.n, 1)
    out["schemes"]["pointing"] = block_boot(kept, [r["tag"] for r in kept], a.n, 2)
    for cell in (40.0, 60.0, 90.0):
        lab = [f"{math.floor(r['X'] / cell)},{math.floor(r['Y'] / cell)}" for r in kept]
        out["schemes"][f"sky_{int(cell)}s"] = block_boot(kept, lab, a.n, 3 + int(cell))
    OUT.write_text(json.dumps(out, indent=1))
    for k, v in out["schemes"].items(): print(f"{k:10s} blocks {v['n_blocks']:4d}  sd {v['sd']:.2f} yr  16-84% {v['p16']:.1f}-{v['p84']:.1f}")
    print("primary", P["t_conv"], "+-", P["t_conv_sd"], "accepted", P["n"], "of", P["n_all"], "; wrote", OUT)


if __name__ == "__main__":
    main()
