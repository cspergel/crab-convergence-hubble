"""POST-UNBLINDING checks added after the final outside review (Dec 2 2026). NOT BLIND.

Runs from the cached patch measurements written by crab_robustness.py (no image processing):
  1. centre sensitivity of the magnification-matched PA sectors: the same accepted 20" patches and the same fixed-centre
     sector fit, with the sectors assigned and fitted about (a) the matched fit's own centre and (b) Martin et al.
     2025's published centre; each correlated with Martin's digitised wedges rebinned to our 45-deg sectors.
  2. the paired frozen-vs-matched date shift (20" patches accepted by both fits), resampled by whole WFPC2 pointing
     (8 pointings) as well as by patch: patches in one pointing share a registration and a noise realisation.

    python -I tools/paper/crab_final_checks.py --work <blind work dir> --cache <robustness cache dir>

Writes results/crab_final_checks.json.
"""
from __future__ import annotations

import argparse
import json
import warnings
from pathlib import Path

import numpy as np

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import crab_robustness as cr  # noqa: E402
from crab_blind_age import fit_expansion  # noqa: E402

OUT = cr.FIG / "crab_final_checks.json"


def main():
    warnings.filterwarnings("ignore")
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", required=True); ap.add_argument("--cache", required=True)
    ap.add_argument("--n-boot", type=int, default=1000)
    a = ap.parse_args(); work, cache = Path(a.work), Path(a.cache)
    R = json.loads(cr.OUT.read_text())
    theirs = [x["t_conv"] for x in R["sectors"]["martin2025"]["in_our_sectors"]]
    mc = R["sectors"]["martin_centre_in_our_frame_arcsec"]

    # 1. centre sensitivity of the matched sectors
    rp = cr.cut40(json.loads((cache / "real_prewarp.json").read_text())["20.0"]["rows"])
    Fp = fit_expansion(rp, n_boot=2)
    kept = [r for r, k in zip(rp, Fp["kept"]) if k]
    pp = dict(t_conv=Fp["t_conv"], centre=Fp["centre"], rho=Fp["rho"], extra_scatter=Fp["extra_scatter"])
    out = dict(label=cr.LABEL, source="tools/paper/crab_final_checks.py", n_accepted=len(kept))
    sec = {}
    for name, c in (("own_centre", None), ("martin_centre", mc)):
        S = cr.sectors(kept, pp, a.n_boot, centre=c, label=name)
        t = [x["t_conv"] for x in S["pa_sectors"]]
        sec[name] = dict(centre=S["centre"], correlation_with_martin=float(np.corrcoef(t, theirs)[0, 1]),
                         pa_sectors=[dict(pa_centre_deg=x["pa_centre_deg"], n=x["n"], t_conv=x["t_conv"], sd=x["sd"])
                                     for x in S["pa_sectors"]])
    out["matched_sector_centre_sensitivity"] = sec
    print({k: round(v["correlation_with_martin"], 3) for k, v in sec.items()})

    # 2. paired shift, patch and pointing bootstrap
    rows_all = json.loads((work / "patch_rows_unblinded.json").read_text())
    rf = cr.cut40(rows_all["20.0"]); Ff = fit_expansion(rf, n_boot=2)
    key = lambda r: f"{r['tag']}|{r['Xg']:.2f}|{r['Yg']:.2f}"
    A = {key(r): r for r, k in zip(rf, Ff["kept"]) if k}; B = {key(r): r for r, k in zip(rp, Fp["kept"]) if k}
    com = sorted(set(A) & set(B))
    pa0 = np.array([Ff["t_conv"], *Ff["centre"], Ff["rho"]]); pb0 = np.array([Fp["t_conv"], *Fp["centre"], Fp["rho"]])
    XA = cr.arr([A[q] for q in com]); XB = cr.arr([B[q] for q in com])

    def diff(ix):
        return (cr.fit_free(*[v[ix] for v in XB], Fp["extra_scatter"], pb0)[0]
                - cr.fit_free(*[v[ix] for v in XA], Ff["extra_scatter"], pa0)[0])
    allix = np.arange(len(com)); d0 = float(diff(allix))
    tags = np.array([q.split("|")[0] for q in com]); ut = sorted(set(tags))
    rng = np.random.default_rng(51); dp = []
    for _ in range(a.n_boot):
        pick = rng.choice(len(ut), len(ut))
        ix = np.concatenate([np.where(tags == ut[j])[0] for j in pick])
        dp.append(diff(ix))
    rng = np.random.default_rng(41); dq = [diff(rng.choice(len(com), len(com))) for _ in range(500)]
    out["paired_shift_20arcsec"] = dict(
        n_common=len(com), n_pointings=len(ut), difference=d0,
        patch_bootstrap_sd=float(np.std(dq)),
        pointing_bootstrap_sd=float(np.std(dp)),
        pointing_bootstrap_95=[float(np.percentile(dp, 2.5)), float(np.percentile(dp, 97.5))],
        note=("Difference = matched minus frozen convergence date on the patches both fits accept. It measures the "
              "change between methods; the sky has no known date, so it is not an absolute bias."))
    print(json.dumps(out["paired_shift_20arcsec"], indent=1))
    OUT.write_text(json.dumps(out, indent=1))
    print("wrote", OUT)


if __name__ == "__main__":
    main()
