"""Crab Round 2 (EXTENDED, NOT BLIND): exposure-split null for the knot matcher.

Two WFPC2 exposures of pointing 04 (same epoch): knots matched with crab_round2_knots.match_one, the radial scale
(dr = s r about the knot centre) fitted overall and per S/N quartile. Expected 0; an 11-yr date shift needs ~3.2e-4.
Usage: python -I tools/paper/crab_round2_null.py <tools/paper dir> <scratchpad dir>   (writes <scratchpad>/r2/work/null_split.json)
"""
import sys, json, math, numpy as np
sys.path.insert(0, sys.argv[1]); import crab_blind_age as cb, crab_round2_knots as kn
P = sys.argv[2]
REG = json.loads(open(P + "/crab_blind/work/registrations.json").read())
ks = sorted(k for k in REG if k.startswith("hst_08222_04_wfpc2_f673n_wf_0"))
def pt(k):
    box, V, ok = cb.on_frame(REG[k], cr_clean=True)
    return dict(box=box, hp=cb.hpass(V, ok), ok=ok, epoch=REG[k]["epoch"], mask=cb.star_mask_frame(P + "/dl_gaia_crab/gaia.csv", [REG[k]["epoch"]], box))
A, B = pt(ks[0]), pt(ks[1])
kn.WIN = 0.5
c = np.array([10.25, -2.11]); rows = []
for (x, y, snr) in kn.detect(A["hp"], A["ok"], A["mask"]):
    ic, jc = x + A["box"][0], y + A["box"][2]
    m = kn.match_one(A, B, ic, jc, (0.0, 0.0), 17)
    if m is None or m[4] < 0.7: continue
    X, Y = cb.frame_xy(ic, jc)
    rows.append((float(X), float(Y), m[0], m[1], snr))
R = np.array(rows); print("knots matched", len(R))
rv = R[:, :2] - c; rr = np.hypot(*rv.T); ur = rv / rr[:, None]
dr = (R[:, 2:4] * ur).sum(1)                       # radial displacement (arcsec)
good = (rr > 40) & (np.abs(dr) < 0.2)
def scale(m):  # radial scale (fraction) fitted as dr = s * r, robust
    s = np.sum(dr[m] * rr[m]) / np.sum(rr[m] ** 2); res = dr[m] - s * rr[m]
    se = 1.4826 * np.median(np.abs(res - np.median(res))) / math.sqrt(np.sum(rr[m] ** 2))
    return s, se
q = np.percentile(R[good, 4], [0, 25, 50, 75, 100])
s, se = scale(good); print(f"all: radial scale {s:.2e} +- {se:.2e} (24-yr expansion is ~2.6e-2; an 11-yr date shift is ~3.2e-4)")
for i in range(4):
    m = good & (R[:, 4] >= q[i]) & (R[:, 4] <= q[i + 1]); s, se = scale(m)
    print(f" S/N {q[i]:.1f}-{q[i+1]:.1f}: n {m.sum()} scale {s:.2e} +- {se:.2e}; mean |d| {np.median(np.hypot(R[m,2],R[m,3])):.4f}")
json.dump(dict(n=int(len(R)), quartiles=q.tolist()), open(P + "/r2/work/null_split.json", "w"))
