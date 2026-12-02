"""The Crab Nebula's filaments in 3D, measured by us: our own fit of a public SITELLE spectral cube, no third-party map.

Data: CFHT SITELLE, SN3 filter (647.7-685 nm), the Crab observed 2022-12-26 (queue run 22BQ15, reduced by the ORBS
pipeline), file 2826976z.hdf5 from the Canadian Astronomy Data Centre, Open Government Licence - Canada. 29.5 GB; not in
the repo. Nothing here comes from Martin, Milisavljevic & Drissen 2021's GPL point cloud: that map is only read by the
`compare` step, to check our velocities against it.

The cube ('z' level-3 ORBS cube): `data` (2048, 2064, 847) complex64 is already a spectrum per pixel (the interferograms
were Fourier transformed, phase corrected and wavenumber calibrated by ORBS; the real part is the spectrum, the
imaginary part carries the asymmetric interferogram's dispersive term). Every pixel shares one axis, the `base_axis`
attribute: 847 channels from 14,109.74 to 15,871.37 cm^-1 in steps of 2.0823 (order 8, step 2,943.03 nm, axis_corr
1.0381; a pixel's own laser-calibrated axis was resampled onto it, so near the field edge its channels outside its own
range are zero). `calib_map` / nm_laser (543.5 nm) is each pixel's 1 / cos(incidence angle), which sets its instrumental
line width: SITELLE's line shape is a sinc whose zeros are corr / (2 (step_nb - zpd_index) step) apart (2.605 cm^-1 at
the axis centre; FWHM 1.2067 times that, 3.144 cm^-1, the cube's `line_fwhm`, about 62 km/s at H-alpha). The cube is not
sky-subtracted and not flux-calibrated (the continuum is the filter's box).

The line model, per pixel: a quadratic continuum, the night sky (the median spectrum of two empty strips of the field,
subtracted), and up to three velocity components. Each component is one Doppler velocity shared by H-alpha 6564.61,
[N II] 6585.27 with 6549.86 at a fixed third of its flux, and [S II] 6718.29 and 6732.67 (vacuum wavelengths); four
free fluxes per component. The line shape was measured from ~900 bright isolated lines in two 64 x 64 patches: the
sinc (of each pixel's own width) broadened by a Gaussian of sigma 0.85 cm^-1, plus 0.21 of its dispersive companion (a
residual phase); a pure sinc left systematic residuals that the fit filled with ghost components. Velocities are found
by scanning -2,000 to +2,000 km/s in 10 km/s steps (fluxes solved by least squares at every step, the continuum
projected out), refined by a parabola through the best three steps: the first component is the best single fit, the
second the best fit to what's left (at least 100 km/s away), both re-scanned against each other twice, then a third.
A component is kept when it lowers chi-squared by more than 30, its strongest line is above 4 sigma and a second line
above 3 sigma (a velocity needs two lines agreeing: this breaks H-alpha / [N II] confusion between components 940 km/s
apart), and its strongest line is at least 5% of the pixel's strongest. Noise per pixel from channels outside the
filter. Velocities are barycentric (-5.53 km/s, astropy, CFHT, 2022-12-26 10:19:35 UTC). Finally a component is kept
only if at least 2 of its 8 neighbouring pixels have one within 100 km/s (filaments are extended; this drops noise and
star residuals: 4.7% of components).

Measured (full field, 13 minutes on 6 processes): 1,193,692 components, 1,137,361 coherent, over 682,819 pixels; median
velocity error 2 km/s (10-90%: 0.7-5). Against the 2021 map (`register` + `compare`; its grid sits on this cube at
scale 1.030, no rotation): 99.2% of its 416,573 points have one of ours in the same pixel, 94.3% within 100 km/s (98.4%
within 100 km/s over the 3 x 3 pixels around, the filaments having moved between the epochs); the matched velocities
differ by a constant -30 km/s (robust sd 7 km/s; our barycentric scale vs theirs). 77% of our components at its pixels
match one of its points; the rest, and the ~560,000 at pixels it lacks (mostly the faint outer filaments), are ours
alone.

Depth: the Crab expands homologously, depth = v / e along our line of sight, v relative to the expansion centre's
velocity measured from the map (`centre`: -6.2 km/s, the midpoint of the 1st and 99th percentiles within 60" of the
pulsar; other fair choices span about +-90 km/s, which is +-0.084 pc = +-0.28 light-years of depth). The rate e is
not a constant of the nebula: under free (unaccelerated) expansion from a convergence date t_conv, a filament moving
at v is at r = v (t - t_conv), so the fraction of its size it grows a year is e(t) = 1 / (t - t_conv). Velocities
measured at epoch T map to positions at T, so e = 1 / (T - t_conv) with T the cube's epoch: T = 2022.9847 (the SN3
cube's start, MJD 59939.4303 = 2022-12-26 10:19:35 UTC, CADC's CAOM record for 2826976z; the scan lasts 2.6 hours),
t_conv = 1105.5 +- 0.5 CE (Martin et al. 2025, MNRAS, doi 10.1093/mnras/staf1597, arXiv 2502.19632: the average
convergence date of 19,974 proper motions from CFHT MegaCam images of 2007, 2016 and 2019; a calendar date, so it
holds at any epoch), e = 1 / 917.48 yr = 1.0899e-3 per year (the date's +-0.5 yr is +-0.05% of e). Until Nov 30
2026 this used Nugent 1998's 1.160e-3, which is his convergence date ~1130 seen from ~1992; at our epoch even his
date gives 1.120e-3, and the old depths were 6.4% too shallow. Martin et al. find the date varies with position angle
and a mean v / v_h of 1.06 against uniform expansion since 1054: the filaments were accelerated early,
so depth = v / e is right on average, not filament by filament. Depth is scaled with the sky axes by the photo fit
(0.98), keeping the measured shape. That scale is fitted on the sky positions alone, before any depth exists, so it cannot
have absorbed an error in e; it is close to the nebula's growth between Hubble's mosaic (heic0515: WFPC2, October
1999 to December 2000, mean ~2000.3) and the cube, (2000.3 - 1105.5) / (2022.98 - 1105.5) = 0.975, so the placed
cloud is the Crab at the photo's epoch, depth and sky alike.

Placing it on Hubble's photo (m1: RA 5h34m32.53s, Dec +22d00m54.87s, 6.41' field, north up), reusing
tools/crab_sitelle.py's method: start from the cube's own WCS (TAN; the SIP terms are not in the file), then
cross-correlate the flux-weighted point image with the photo's luminance over rotations, scales and offsets: best at
no rotation, scale 0.98, no shift (correlation 0.59). Colour and weights exactly as crab_sitelle.py: each point takes
Hubble's colour where it lies, weight 1 / (points in its cell of a 160 x 160 grid), so the points along any line of
sight add up to the photo there. A seeded random 260,000 of the coherent components inside the photo.

Output: <out.bin> (default build/crab_filaments.bin; a display point file, not used by the research note): "CRF1", u32 count, then per point float16 east,
north, toward us (light-years from the photo's centre, at 6,500 light-years), weight; u8 sRGB r, g, b, pad. Also
crab2022_points.npz in <outdir>: every coherent component (RA, Dec, velocity and error, the four line fluxes and their
errors, [N II]/H-alpha, [S II] 6718/6733).

Usage (the venv's python, with -I):
  python -I tools/crab_sitelle2022.py fit <cube.hdf5> <outdir> [--region x0 x1 y0 y1] [--workers 6]   (resumable)
  python -I tools/crab_sitelle2022.py register <cube.hdf5> <outdir> <3dmap_XYZflux.fits>   (validation only)
  python -I tools/crab_sitelle2022.py compare <outdir> <3dmap_XYZflux.fits> [--reg martin_reg.npz]
  python -I tools/crab_sitelle2022.py centre <outdir>
  python -I tools/crab_sitelle2022.py bin <outdir> [out.bin]
"""
import argparse, glob, math, os, struct, sys, time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "build"                         # default folder for the `bin` step's point file
PHOTO = Path(os.environ.get("CRAB_PHOTO", str(ROOT / "data" / "m1_neb.jpg")))   # Hubble colour photo of M1 (see README)

C_KMS = 299_792.458
# vacuum rest wavelengths (Angstrom): H-alpha, [N II] 6585 (+ 6550 at 1/3), [S II] 6718, [S II] 6733
HA, N2B, N2A, S2A, S2B = 6564.614, 6585.27, 6549.86, 6718.29, 6732.67
LINES = ("ha", "n2", "s2a", "s2b")
VGRID = np.arange(-2000.0, 2000.1, 10.0)
BAND = (14660.0, 15420.0)                    # fit window (cm^-1): flat filter, no 683 nm sky band
NOISE_WIN = ((14460.0, 14560.0), (15500.0, 15800.0))
SEP = 100.0                                  # km/s between components
DCHI2 = 30.0                                 # chi-squared drop to keep a component
SNR_LINE = 4.0                               # the strongest line of a component, in sigma
SNR_SECOND = 3.0                             # ... and a second line: a velocity needs two lines agreeing
CONTRAST = 0.05                              # a component's strongest line vs the pixel's strongest
NCOMP = 3
# The measured line shape (bright isolated lines, two 64 x 64 patches): the sinc broadened by a Gaussian of
# sigma 0.85 cm^-1 (about 17 km/s: the filaments' own width and ORBS' resampling), plus 0.21 of the dispersive
# companion (a residual phase); fixed for every pixel.
BROAD = 0.85
DISPERSIVE = 0.21
BARY = -5.53                                 # km/s, astropy radial_velocity_correction for CFHT, 2022-12-26 10:19:35 UTC
SKY_STRIPS = ((32, 96), (1952, 2016))        # empty strips of x (rows of the cube) for the night sky

# placing
PHOTO_RA = (5 + 34 / 60 + 32.53 / 3600) * 15
PHOTO_DEC = 22 + 0 / 60 + 54.87 / 3600
FIELD = 6.41 * 60
LIGHT_YEARS = 6_500.0
OBS_EPOCH = 2022.9847                        # the cube's epoch (MJD 59939.4303, CADC), decimal year
CONVERGENCE = 1105.5                         # CE, mean convergence date of the proper motions (Martin et al. 2025)
E_RATE = 1.0 / (OBS_EPOCH - CONVERGENCE)     # per year at the cube's epoch: 1.0899e-3 (see the docstring's Depth)
KM_S_YR_TO_LY = 1.0 / C_KMS                  # 1 km/s for 1 yr = 1/c light-years
GRID = 160
N_OUT = 260_000


# ---------------------------------------------------------------- the cube

class Cube:
    def __init__(self, path):
        import h5py
        self.f = h5py.File(path, "r")
        a = self.f.attrs
        self.axis = np.asarray(a["base_axis"], float)
        self.ell = float(a["step_nb"] - a["zpd_index"])          # the long side of the asymmetric interferogram
        self.step = float(a["step"])
        self.nm_laser = float(a["nm_laser"])
        self.data = self.f["data"]
        self.calib = self.f["calib_map"]
        self.band = np.flatnonzero((self.axis >= BAND[0]) & (self.axis <= BAND[1]))
        nw = np.zeros(len(self.axis), bool)
        for lo, hi in NOISE_WIN:
            nw |= (self.axis >= lo) & (self.axis <= hi)
        self.noise = np.flatnonzero(nw)
        self.sigma_b = self.axis[self.band]
        self.attrs = a

    def zero_spacing(self, corr):
        """The sinc's zero spacing (cm^-1) for a pixel's 1/cos(theta)."""
        return corr * 1e7 / (2.0 * self.ell * self.step)

    def wcs(self):
        a = self.attrs
        return dict(crpix=(a["CRPIX1"], a["CRPIX2"]), crval=(a["CRVAL1"], a["CRVAL2"]),
                    pc=np.array([[a["PC1_1"], a["PC1_2"]], [a["PC2_1"], a["PC2_2"]]]))


def pix_to_radec(w, x, y):
    """TAN projection, x, y zero-based cube pixels (data[x, y])."""
    dx = x + 1 - w["crpix"][0]; dy = y + 1 - w["crpix"][1]
    xi = np.radians(w["pc"][0, 0] * dx + w["pc"][0, 1] * dy)
    eta = np.radians(w["pc"][1, 0] * dx + w["pc"][1, 1] * dy)
    a0, d0 = np.radians(w["crval"][0]), np.radians(w["crval"][1])
    den = np.cos(d0) - eta * np.sin(d0)
    ra = a0 + np.arctan2(xi, den)
    dec = np.arctan2(np.sin(d0) + eta * np.cos(d0), np.hypot(xi, den))
    return np.degrees(ra), np.degrees(dec)


def line_sigmas(v):
    """Observed wavenumbers (cm^-1) of each line at barycentric velocity v (km/s): array (..., 5)."""
    vt = np.asarray(v, float)[..., None] - BARY            # topocentric
    rest = 1e8 / np.array([HA, N2B, N2A, S2A, S2B])
    return rest / (1.0 + vt / C_KMS)


def _profile():
    """The line shape tabulated in units of the sinc's zero spacing (2.605 cm^-1 at the axis centre): unit area."""
    du = 0.005
    u = np.arange(-450.0, 450.0 + du / 2, du)
    au = np.where(np.abs(u) > 1e-9, u, 1.0)
    disp = np.where(np.abs(u) > 1e-9, (1 - np.cos(np.pi * u)) / (np.pi * au), 0.0)
    k = np.sinc(u) + DISPERSIVE * disp
    b = BROAD / 2.605
    g = np.exp(-0.5 * (np.arange(-8 * b, 8 * b + du / 2, du) / b) ** 2)
    k = np.convolve(k, g / g.sum(), "same")
    return u, k


U_TAB, P_TAB = _profile()


def templates(sig, v, dz):
    """Line templates (..., nb, 4) at velocities v (...), zero spacing dz (...) on wavenumbers sig (nb); each line's
    template integrates to dz, so flux = amplitude x dz."""
    s = line_sigmas(v)                                      # (..., 5)
    dz = np.asarray(dz, float)[..., None, None]
    u = (sig[:, None] - s[..., None, :]) / dz               # (..., nb, 5)
    i = np.rint((u - U_TAB[0]) * (1.0 / (U_TAB[1] - U_TAB[0]))).astype(np.int32)
    k = P_TAB.take(np.clip(i, 0, len(P_TAB) - 1))           # nearest of 0.005 zero spacings (0.3 km/s)
    return np.stack([k[..., 0], k[..., 1] + k[..., 2] / 3.0, k[..., 3], k[..., 4]], -1)


def cont_basis(sig):
    x = (sig - sig.mean()) / (sig.max() - sig.mean())
    c = np.stack([np.ones_like(x), x, 1.5 * x * x - 0.5], 1)
    q, _ = np.linalg.qr(c)
    return q


class Scanner:
    """Orthonormal bases of the four line templates at every grid velocity, the continuum projected out, per width bin."""

    def __init__(self, cube):
        self.cube = cube
        self.qc = cont_basis(cube.sigma_b)
        self.cache = {}

    def basis(self, corr_bin):
        if corr_bin not in self.cache:
            corr = corr_bin * 0.004
            t = templates(self.cube.sigma_b, VGRID, self.cube.zero_spacing(corr))  # (V, nb, 4)
            t = t - self.qc[None] @ (self.qc.T[None] @ t)
            q, _ = np.linalg.qr(t)                                                 # (V, nb, 4)
            self.cache[corr_bin] = np.ascontiguousarray(q.transpose(1, 0, 2).reshape(len(self.cube.sigma_b), -1))
        return self.cache[corr_bin]

    def scan(self, y, bins, exclude=None):
        """Chi-squared drop of a single component at every grid velocity: (N, V)."""
        r = np.empty((len(y), len(VGRID)))
        for b in np.unique(bins):
            m = bins == b
            z = y[m] @ self.basis(b)
            r[m] = (z * z).reshape(m.sum(), len(VGRID), 4).sum(-1)
        if exclude is not None:
            for v in exclude:
                bad = np.abs(VGRID[None, :] - v[:, None]) < SEP
                r[bad] = -np.inf
        return r


def best_v(r):
    i = np.argmax(r, 1)
    j = np.clip(i, 1, len(VGRID) - 2)
    n = np.arange(len(r))
    a, b, c = r[n, j - 1], r[n, j], r[n, j + 1]
    den = a - 2 * b + c
    ok = np.isfinite(a) & np.isfinite(c) & np.isfinite(den) & (den < 0)
    den = np.where(ok, den, -1.0); a = np.where(ok, a, 0.0); c = np.where(ok, c, 0.0)
    off = np.where(ok, 0.5 * (a - c) / den, 0.0)
    off = np.clip(off, -1, 1)
    return VGRID[j] + off * (VGRID[1] - VGRID[0]), r[n, i]


def ptemplates(sig, qc, v, dz):
    """One component's templates with the continuum projected out, (N, nb, 4); zero where v is nan."""
    present = np.isfinite(v)
    t = templates(sig, np.where(present, v, 0.0), dz)
    t = t - qc[None] @ (qc.T[None] @ t)
    return t * present[:, None, None]


def solve(y, ts, present):
    """Least squares for components with templates ts (list of (N, nb, 4)), present (N, K): fluxes (N, K, 4) in noise
    units, their errors, chi-squared."""
    n, k = present.shape
    x = np.concatenate([t * p[:, None, None] for t, p in zip(ts, present.T)], 2)    # (N, nb, 4K)
    xt = x.transpose(0, 2, 1)
    g = xt @ x
    pad = np.repeat(~present, 4, 1).astype(float)
    g = g + pad[:, :, None] * np.eye(4 * k)[None]
    rhs = (xt @ y[:, :, None])[..., 0]
    g = g + (1e-9 * np.einsum("nii->n", g) / g.shape[1] + 1e-12)[:, None, None] * np.eye(g.shape[1])[None]
    gi = np.linalg.inv(g)
    a = (gi @ rhs[..., None])[..., 0]
    err = np.sqrt(np.clip(np.einsum("nii->ni", gi), 0, None))
    res = y - (x @ a[..., None])[..., 0]
    return a.reshape(n, k, 4), err.reshape(n, k, 4), (res * res).sum(1)


def joint(y, sig, qc, vs, dz):
    """solve() at velocities vs (N, K), nan = absent."""
    return solve(y, [ptemplates(sig, qc, vs[:, k], dz) for k in range(vs.shape[1])], np.isfinite(vs))


def fit_pixels(cube, scanner, spec, corr, sky):
    """spec (N, nchan) real spectra; returns a dict of per-pixel results."""
    yb = spec[:, cube.band] - sky[None]
    noise = spec[:, cube.noise]
    good = noise != 0
    cnt = np.maximum(good.sum(1), 1)
    mu = (noise * good).sum(1) / cnt
    sd = np.sqrt((((noise - mu[:, None]) * good) ** 2).sum(1) / cnt)
    sd = np.where(sd > 0, sd, np.nan)
    y = yb / sd[:, None]
    ok = np.isfinite(y).all(1) & (np.abs(spec[:, cube.band]).sum(1) > 0)
    y[~ok] = 0
    qc = scanner.qc
    cont = y @ qc
    y = y - cont @ qc.T
    chi0 = (y * y).sum(1)
    bins = np.round(corr / 0.004).astype(int)
    dz = cube.zero_spacing(corr)
    sig = cube.sigma_b
    n = len(y)
    vs = np.full((n, NCOMP), np.nan)
    # component 1
    v1, d1 = best_v(scanner.scan(y, bins))
    act = ok & (d1 > DCHI2)
    vs[act, 0] = v1[act]
    if act.any():
        ia = np.flatnonzero(act)
        ya = y[ia]; dza = dz[ia]; ba = bins[ia]; na = len(ia)
        ones = lambda kk: np.ones((na, kk), bool)
        ts = [ptemplates(sig, qc, vs[ia, 0], dza)]
        # component 2 on the residual of 1
        a, _, _ = solve(ya, ts, ones(1))
        r = ya - np.einsum("nck,nk->nc", ts[0], a[:, 0])
        vs[ia, 1], _ = best_v(scanner.scan(r, ba, exclude=[vs[ia, 0]]))
        ts.append(ptemplates(sig, qc, vs[ia, 1], dza))
        # re-scan each against the other
        for rep in range(2):
            for k, o in ((0, 1), (1, 0)):
                a, _, _ = solve(ya, ts, ones(2))
                r = ya - np.einsum("nck,nk->nc", ts[o], a[:, o])
                vs[ia, k], _ = best_v(scanner.scan(r, ba, exclude=[vs[ia, o]]))
                ts[k] = ptemplates(sig, qc, vs[ia, k], dza)
        # component 3
        a, _, _ = solve(ya, ts, ones(2))
        r = ya - np.einsum("nck,nk->nc", ts[0], a[:, 0]) - np.einsum("nck,nk->nc", ts[1], a[:, 1])
        vs[ia, 2], _ = best_v(scanner.scan(r, ba, exclude=[vs[ia, 0], vs[ia, 1]]))
        ts.append(ptemplates(sig, qc, vs[ia, 2], dza))
        # keep components by chi-squared drop, line significance and contrast, dropping the weakest first
        keep = np.ones((na, NCOMP), bool)
        for it in range(NCOMP):
            a, e, chi = solve(ya, ts, keep)
            sn = np.sort(a / np.where(e > 0, e, np.inf), 2)
            peak = np.where(keep, a.max(2), 0.0)
            contrast = peak / np.maximum(peak.max(1, keepdims=True), 1e-30)
            drop = np.zeros((na, NCOMP))
            for k in range(NCOMP):
                k2 = keep.copy(); k2[:, k] = False
                drop[:, k] = np.where(keep[:, k], solve(ya, ts, k2)[2] - chi, np.inf)
            score = np.minimum.reduce([drop / DCHI2, sn[..., -1] / SNR_LINE, sn[..., -2] / SNR_SECOND,
                                       contrast / CONTRAST])
            score = np.where(keep, score, np.inf)
            worst = np.argmin(score, 1)
            bad = score[np.arange(na), worst] < 1
            if not bad.any():
                break
            keep[np.flatnonzero(bad), worst[bad]] = False
        a, e, chi = solve(ya, ts, keep)
        vk = np.where(keep, vs[ia], np.nan)
        vs[ia] = vk
    # velocity errors: chi-squared curvature, one scan step either side, per component (each against the rest)
    out = dict(v=vs, flux=np.full((n, NCOMP, 4), np.nan), ferr=np.full((n, NCOMP, 4), np.nan),
               verr=np.full((n, NCOMP), np.nan), chi0=chi0, chi=chi0.copy(), sd=sd, cont=cont[:, 0] * sd, ok=ok)
    if act.any():
        scale = (sd[ia] * dz[ia])[:, None, None]                 # sinc peak x zero spacing = line flux
        out["flux"][ia] = a * scale
        out["ferr"][ia] = e * scale
        out["chi"][ia] = chi
        h = 10.0
        for k in range(NCOMP):
            m = np.isfinite(vk[:, k])
            if not m.any():
                continue
            cs = []
            for dv in (-h, 0.0, h):
                tk = [t[m] for t in ts]
                if dv:
                    tk[k] = ptemplates(sig, qc, vk[m, k] + dv, dza[m])
                cs.append(solve(ya[m], tk, keep[m])[2])
            curv = (cs[0] - 2 * cs[1] + cs[2]) / (h * h)
            out["verr"][ia[m], k] = np.where(curv > 0, np.sqrt(2.0 / np.where(curv > 0, curv, 1)), np.nan)
    return out


def sky_spectrum(cube, outdir):
    p = Path(outdir) / "sky.npy"
    if p.exists():
        return np.load(p)
    rows = []
    for x0, x1 in SKY_STRIPS:
        s = cube.data[x0:x1, 64:2000, :].real.reshape(-1, len(cube.axis))[:, cube.band]
        rows.append(s[::3])
    s = np.concatenate(rows)
    lvl = s.mean(1)
    med = np.median(lvl); mad = np.median(np.abs(lvl - med))
    s = s[np.abs(lvl - med) < 3 * 1.4826 * mad]                  # no stars
    sky = np.median(s, 0)
    np.save(p, sky)
    print(f"sky from {len(s)} pixels", flush=True)
    return sky


_W = {}


def _strip(job):
    """Fit one strip of the cube (x from xs to xe) and save it; runs in a worker process."""
    cube_path, outdir, xs, xe, y0, y1, block = job
    if "cube" not in _W:
        _W["cube"] = Cube(cube_path)
        _W["scanner"] = Scanner(_W["cube"])
        _W["sky"] = np.load(Path(outdir) / "sky.npy")
    cube, scanner, sky = _W["cube"], _W["scanner"], _W["sky"]
    p = Path(outdir) / "tiles" / f"strip_{xs:04d}_{xe:04d}_{y0:04d}_{y1:04d}.npz"
    ts = time.time()
    spec = cube.data[xs:xe, y0:y1, :].real.astype(np.float64)
    calib = cube.calib[xs:xe, y0:y1]
    h, w = spec.shape[:2]
    spec = spec.reshape(h * w, -1)
    corr = (calib / cube.nm_laser).ravel()
    xx, yy = np.meshgrid(np.arange(xs, xe), np.arange(y0, y1), indexing="ij")
    res = {k: [] for k in ("v", "flux", "ferr", "verr", "chi0", "chi", "sd", "cont", "ok")}
    for b in range(0, len(spec), block):
        r = fit_pixels(cube, scanner, spec[b:b + block], corr[b:b + block], sky)
        for k in res:
            res[k].append(r[k])
    res = {k: np.concatenate(v) for k, v in res.items()}
    tmp = p.with_suffix(".tmp.npz")
    np.savez_compressed(tmp, x=xx.ravel().astype(np.int16), y=yy.ravel().astype(np.int16),
                        **{k: (v.astype(np.float32) if v.dtype.kind == "f" else v) for k, v in res.items()})
    os.replace(tmp, p)
    return xs, xe, time.time() - ts, np.isfinite(res["v"]).sum(0).tolist()


def cmd_fit(args):
    cube = Cube(args.cube)
    out = Path(args.outdir); (out / "tiles").mkdir(parents=True, exist_ok=True)
    sky_spectrum(cube, out)
    nx, ny = cube.data.shape[:2]
    x0, x1, y0, y1 = args.region if args.region else (0, nx, 0, ny)
    jobs = [(args.cube, str(out), xs, min(xs + args.strip, x1), y0, y1, args.block) for xs in range(x0, x1, args.strip)]
    jobs = [j for j in jobs if not (out / "tiles" / f"strip_{j[2]:04d}_{j[3]:04d}_{y0:04d}_{y1:04d}.npz").exists()]
    # the middle of the field first (the nebula), so a partial run is the useful part
    jobs.sort(key=lambda j: abs(j[2] - nx / 2))
    t0 = time.time()
    print(f"{len(jobs)} strips to fit", flush=True)
    if args.workers > 1:
        import multiprocessing as mp
        for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
            os.environ[k] = str(max(1, (os.cpu_count() or 8) // args.workers))
        with mp.get_context("spawn").Pool(args.workers) as pool:
            for i, (xs, xe, dt, nd) in enumerate(pool.imap_unordered(_strip, jobs)):
                el = time.time() - t0
                print(f"strip {xs}-{xe}: {dt:.0f}s, components {nd}, done {i + 1}/{len(jobs)}, "
                      f"ETA {el / (i + 1) * (len(jobs) - i - 1) / 60:.0f} min", flush=True)
    else:
        for i, j in enumerate(jobs):
            xs, xe, dt, nd = _strip(j)
            el = time.time() - t0
            print(f"strip {xs}-{xe}: {dt:.0f}s, components {nd}, ETA {el / (i + 1) * (len(jobs) - i - 1) / 60:.0f} min",
                  flush=True)


def load_fit(outdir, region=None):
    fs = sorted(f for f in glob.glob(str(Path(outdir) / "tiles" / "strip_*.npz")) if not f.endswith(".tmp.npz"))
    parts = [dict(np.load(f)) for f in fs]
    return {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}


# ---------------------------------------------------------------- comparing with the 2021 map (validation only)

MARTIN_PC_PER_PX = 0.00257921                # the 2021 map's sky grid (pc per SITELLE pixel)
MARTIN_V_PER_PC = -1116.0                    # its third column is exactly velocity / -1116 km/s


def read_martin(path):
    raw = Path(path).read_bytes()
    n = 416_573
    d = np.frombuffer(raw[2880:2880 + n * 16], dtype=">f4").reshape(-1, 4).astype(float)
    return d[:, 0] / MARTIN_PC_PER_PX, d[:, 1] / MARTIN_PC_PER_PX, d[:, 2] * MARTIN_V_PER_PC, d[:, 3]


def image_of(x, y, w, shape):
    im = np.zeros(shape)
    ix = np.round(x).astype(int); iy = np.round(y).astype(int)
    m = (ix >= 0) & (ix < shape[0]) & (iy >= 0) & (iy < shape[1])
    np.add.at(im, (ix[m], iy[m]), w[m])
    return im


def xcorr_shift(a, b):
    """Shift s maximizing sum a(p) b(p - s) (integer), and the normalized correlation there."""
    fa = np.fft.rfft2(a - a.mean()); fb = np.fft.rfft2(b - b.mean())
    c = np.fft.irfft2(fa * np.conj(fb), a.shape)
    i = np.unravel_index(np.argmax(c), c.shape)
    s = [(i[k] + a.shape[k] // 2) % a.shape[k] - a.shape[k] // 2 for k in range(2)]
    return s, c[i] / (np.linalg.norm(a - a.mean()) * np.linalg.norm(b - b.mean()))


def components(fit):
    """Flatten the fit to one row per kept component."""
    v = fit["v"]; m = np.isfinite(v)
    pix, k = np.nonzero(m)
    return dict(x=fit["x"][pix].astype(float), y=fit["y"][pix].astype(float), v=v[m], verr=fit["verr"][m],
                flux=fit["flux"][pix, k], ferr=fit["ferr"][pix, k], k=k, pix=pix)


NEIGHBOURS = 2                               # a filament is extended: keep a component when at least this many of
COHERE = 100.0                               # its 8 neighbouring pixels have one within this many km/s


def select(c, m):
    return {k: v[m] for k, v in c.items()}


def coherent(c):
    """Which components have neighbours at a similar velocity (single-pixel noise detections and stars drop out)."""
    nx, ny = 2048, 2064
    vol = np.full((nx + 2, ny + 2, NCOMP), np.nan, np.float32)
    ix = c["x"].astype(int) + 1; iy = c["y"].astype(int) + 1
    vol[ix, iy, c["k"]] = c["v"]
    n = np.zeros(len(ix), int)
    for dx in (-1, 0, 1):
        for dy in (-1, 0, 1):
            if dx or dy:
                nb = vol[ix + dx, iy + dy]                                 # (M, NCOMP)
                n += (np.abs(nb - c["v"][:, None]) < COHERE).any(1)
    return n >= NEIGHBOURS


def blur(im, s):
    """Gaussian blur (sigma s pixels) by FFT."""
    kx = np.fft.fftfreq(im.shape[0])[:, None]; ky = np.fft.rfftfreq(im.shape[1])[None, :]
    g = np.exp(-2 * (math.pi * s) ** 2 * (kx * kx + ky * ky))
    return np.fft.irfft2(np.fft.rfft2(im) * g, im.shape)


def martin_frame(mx, my, flip, quarter, scale, rot, shift):
    a, b = mx.copy(), my * flip
    for _ in range(quarter):
        a, b = -b, a
    t = math.radians(rot)
    a, b = (a * math.cos(t) - b * math.sin(t)) * scale, (a * math.sin(t) + b * math.cos(t)) * scale
    return a + shift[0], b + shift[1]


def peak_subpixel(c, i):
    out = []
    for k in range(2):
        e = list(i); e[k] = (i[k] - 1) % c.shape[k]; m = c[tuple(e)]
        e[k] = (i[k] + 1) % c.shape[k]; p = c[tuple(e)]
        den = m - 2 * c[i] + p
        out.append(0.5 * (m - p) / den if den < 0 else 0.0)
    return out


def cmd_register(args):
    """Where the 2021 map's pixels fall on this cube: its flux image cross-correlated with the cube's deep frame
    (filaments brought out by subtracting a 6 px blur) over the 8 axis orientations, then rotation, scale (the nebula
    grew between the epochs) and a sub-pixel shift."""
    cube = Cube(args.cube)
    deep = np.nan_to_num(cube.f["deep_frame"][:])
    hp = deep - blur(deep, 6.0)
    hp = np.clip(hp, 0, np.percentile(hp, 99.5))
    mx, my, mv, mf = read_martin(args.martin)
    w = np.sqrt(np.clip(mf, 0, np.percentile(mf, 99)))
    shape = hp.shape
    ctr = (shape[0] / 2, shape[1] / 2)

    def corr_for(flip, quarter, scale, rot):
        a, b = martin_frame(mx, my, flip, quarter, scale, rot, ctr)
        mi = blur(image_of(a, b, w, shape), 0.7)
        fa = np.fft.rfft2(hp - hp.mean()); fb = np.fft.rfft2(mi - mi.mean())
        c = np.fft.irfft2(fa * np.conj(fb), shape)
        c /= np.linalg.norm(hp - hp.mean()) * np.linalg.norm(mi - mi.mean())
        i = np.unravel_index(np.argmax(c), c.shape)
        sub = peak_subpixel(c, i)
        s = [((i[k] + shape[k] // 2) % shape[k] - shape[k] // 2) + sub[k] for k in range(2)]
        return c[i], s

    best = max(((corr_for(f, q, 1.0, 0.0), f, q) for f in (1, -1) for q in range(4)), key=lambda t: t[0][0])
    (cc, s), flip, quarter = best
    print(f"orientation: flip {flip}, quarter turns {quarter}, correlation {cc:.3f}")
    bs = (cc, 1.0, 0.0, s)
    for scale in np.arange(0.990, 1.0601, 0.0025):
        for rot in np.arange(-1.0, 1.01, 0.25):
            c2, s2 = corr_for(flip, quarter, scale, rot)
            if c2 > bs[0]:
                bs = (c2, scale, rot, s2)
    cc, scale, rot, s = bs
    shift = (ctr[0] + s[0], ctr[1] + s[1])
    print(f"refined: scale {scale:.4f}, rotation {rot:+.2f} deg, centre at cube pixel {shift[0]:.2f}, {shift[1]:.2f}, "
          f"correlation {cc:.3f}")
    np.savez(Path(args.outdir) / "martin_reg.npz", flip=flip, quarter=quarter, scale=scale, rot=rot, shift=shift)


def cmd_compare(args):
    fit = load_fit(args.outdir)
    c = components(fit)
    if not args.all:
        keep = coherent(c)
        print(f"{len(keep)} components, {keep.sum()} with neighbours at a similar velocity (compared)")
        c = select(c, keep)
        fit = dict(fit); v = np.full(fit["v"].shape, np.nan, np.float32); v[c["pix"], c["k"]] = c["v"]; fit["v"] = v
    mx, my, mv, mf = read_martin(args.martin)
    r = np.load(Path(args.reg) if args.reg else Path(args.outdir) / "martin_reg.npz")
    px, py = martin_frame(mx, my, int(r["flip"]), int(r["quarter"]), float(r["scale"]), float(r["rot"]), r["shift"])
    ix, iy = np.round(px).astype(int), np.round(py).astype(int)
    fitted = np.zeros((2048, 2064), bool)
    fitted[fit["x"], fit["y"]] = fit["ok"]
    region = (ix >= 0) & (ix < 2048) & (iy >= 0) & (iy < 2064)
    region[region] = fitted[ix[region], iy[region]]
    print(f"2021 points over our fitted pixels: {region.sum()} at {len(np.unique(ix[region] * 4096 + iy[region]))} pixels")
    key = c["x"].astype(int) * 4096 + c["y"].astype(int)
    order = np.argsort(key, kind="stable"); ks = key[order]; vs = c["v"][order]

    def nearest(pk, vt):
        lo = np.searchsorted(ks, pk); hi = np.searchsorted(ks, pk, "right")
        dv = np.full(len(pk), np.nan)
        for j in np.flatnonzero(hi > lo):
            d = vs[lo[j]:hi[j]] - vt[j]
            dv[j] = d[np.argmin(np.abs(d))]
        return dv

    mvr = mv[region]
    dv = nearest(ix[region] * 4096 + iy[region], mvr)
    # best over the 3 x 3 neighbourhood (the filaments moved ~1-2 px between the epochs; registration residuals)
    dv9 = np.full(len(mvr), np.nan)
    for ddx in (-1, 0, 1):
        for ddy in (-1, 0, 1):
            d = nearest((ix[region] + ddx) * 4096 + iy[region] + ddy, mvr)
            better = np.isfinite(d) & ~(np.abs(dv9) <= np.abs(d))
            dv9[better] = d[better]
    for name, d in (("same pixel", dv), ("3x3 pixels", dv9)):
        got = np.isfinite(d)
        print(f"{name}: 2021 points with any component of ours: {got.mean():.3f}; within 50/100/200 km/s: "
              f"{(np.abs(d) < 50).mean():.3f} / {(np.abs(d) < 100).mean():.3f} / {(np.abs(d) < 200).mean():.3f}")
        dd = d[np.abs(d) < 200]
        print(f"   ours - 2021 (|d| < 200): median {np.median(dd):+.1f} km/s, mean {dd.mean():+.1f}, "
              f"robust sd {1.4826 * np.median(np.abs(dd - np.median(dd))):.1f}, rms {np.sqrt((dd ** 2).mean()):.1f}")
    # flux-weighted
    fw = mf[region]
    d = dv9
    print(f"flux-weighted fraction of 2021 points matched within 100 km/s (3x3): "
          f"{fw[np.abs(d) < 100].sum() / fw.sum():.3f}")
    # the other way: each of our components, nearest 2021 velocity in the same pixel (3x3)
    mk = ix[region] * 4096 + iy[region]
    o2 = np.argsort(mk, kind="stable"); mks = mk[o2]; mvs = mvr[o2]
    have = np.isin(key, mks)
    back = np.full(len(key), np.nan)
    for ddx in (-1, 0, 1):
        for ddy in (-1, 0, 1):
            kk = key + ddx * 4096 + ddy
            lo = np.searchsorted(mks, kk); hi = np.searchsorted(mks, kk, "right")
            for j in np.flatnonzero(hi > lo):
                dd = np.abs(mvs[lo[j]:hi[j]] - c["v"][j]).min()
                if not dd >= back[j]:
                    back[j] = dd
    print(f"our components at pixels the 2021 map covers: {have.sum()} of {len(key)}; "
          f"with a 2021 point within 100 km/s (3x3): {(back[have] < 100).mean():.3f}")
    nk = np.isfinite(fit["v"]).sum(1)
    print(f"components per pixel, ours (fitted pixels with any): {np.bincount(nk)[1:].tolist()}")
    u, cnt = np.unique(mk, return_counts=True)
    print(f"points per pixel, 2021 map (same pixels): {np.bincount(cnt)[1:].tolist()}")
    # velocity-dependent agreement
    for lo_, hi_ in ((-2000, -1000), (-1000, -500), (-500, 0), (0, 500), (500, 1000), (1000, 2000)):
        m = (mvr >= lo_) & (mvr < hi_)
        if m.sum():
            print(f"   2021 v in [{lo_}, {hi_}): n {m.sum()}, matched within 100 km/s (3x3) {(np.abs(dv9[m]) < 100).mean():.3f}")
    np.savez(Path(args.outdir) / "compare.npz", px=px[region], py=py[region], mv=mvr, mf=fw, dv=dv, dv9=dv9)


# ---------------------------------------------------------------- the app's file

def cmd_bin(args):
    from PIL import Image
    fit = load_fit(args.outdir)
    c = components(fit)
    keep = coherent(c)
    print(f"{len(keep)} components, {keep.sum()} with neighbours at a similar velocity")
    c = select(c, keep)
    wz = np.load(Path(args.outdir) / "wcs.npz")
    cube_w = dict(crpix=wz["crpix"], crval=wz["crval"], pc=wz["pc"])
    ra, dec = pix_to_radec(cube_w, c["x"], c["y"])
    east = (ra - PHOTO_RA) * math.cos(math.radians(PHOTO_DEC)) * 3600
    north = (dec - PHOTO_DEC) * 3600
    tot = np.nansum(np.clip(c["flux"], 0, None), 1)
    vsys = float(np.load(Path(args.outdir) / "vsys.npy")) if (Path(args.outdir) / "vsys.npy").exists() else 0.0
    # register on the photo: small rotation / scale / shift around the WCS
    im = np.asarray(Image.open(PHOTO).convert("RGB"))
    h, w = im.shape[:2]
    lum = im.astype(float).mean(2)
    n = 512
    lum_s = np.asarray(Image.fromarray(lum.astype(np.uint8)).resize((n, n), Image.BILINEAR), float)
    best = None
    for rot in np.arange(-2.0, 2.01, 0.25):
        for sc in np.arange(0.950, 1.0301, 0.005):
            t = math.radians(rot)
            e2 = (east * math.cos(t) - north * math.sin(t)) * sc
            n2 = (east * math.sin(t) + north * math.cos(t)) * sc
            u = 0.5 - e2 / FIELD; v = 0.5 - n2 / FIELD
            pim = image_of(v * n, u * n, tot, (n, n))
            s, cc = xcorr_shift(lum_s, pim)
            if best is None or cc > best[0]:
                best = (cc, rot, sc, s)
    cc, rot, sc, s = best
    t = math.radians(rot)
    e2 = (east * math.cos(t) - north * math.sin(t)) * sc - s[1] / n * FIELD
    n2 = (east * math.sin(t) + north * math.cos(t)) * sc - s[0] / n * FIELD
    print(f"photo registration: rotation {rot:+.1f} deg, scale {sc:.2f}, shift {-s[1] / n * FIELD:+.1f}\" east "
          f"{-s[0] / n * FIELD:+.1f}\" north, correlation {cc:.3f}")
    ly = LIGHT_YEARS / 206_264.806
    # light-years, + toward us; scaled with the sky axes by the photo fit so the shape stays as measured
    toward = -(c["v"] - vsys) / E_RATE * KM_S_YR_TO_LY * sc
    pos = np.stack([e2 * ly, n2 * ly, toward], 1)
    u = 0.5 - e2 / FIELD; v = 0.5 - n2 / FIELD
    inside = (u > 0) & (u < 1) & (v > 0) & (v < 1) & (tot > 0)
    col = np.zeros((len(u), 3), np.uint8)
    col[inside] = im[np.clip((v[inside] * h).astype(int), 0, h - 1), np.clip((u[inside] * w).astype(int), 0, w - 1)]
    rng = np.random.default_rng(2)
    idx = np.flatnonzero(inside)
    nout = min(N_OUT, len(idx))
    pick = rng.choice(idx, nout, replace=False)
    cu = np.clip((u[pick] * GRID).astype(int), 0, GRID - 1)
    cv = np.clip((v[pick] * GRID).astype(int), 0, GRID - 1)
    counts = np.zeros((GRID, GRID), int)
    np.add.at(counts, (cv, cu), 1)
    weight = 1.0 / counts[cv, cu]
    # the whole measured cloud (every kept component), for science and checks; not shipped
    np.savez_compressed(Path(args.outdir) / "crab2022_points.npz", ra=ra, dec=dec, east_arcsec=e2, north_arcsec=n2,
                        v_kms=c["v"], verr_kms=c["verr"], vsys_kms=vsys, toward_ly=toward, east_ly=pos[:, 0],
                        north_ly=pos[:, 1], flux_ha=c["flux"][:, 0], flux_n2_6585=c["flux"][:, 1],
                        flux_s2_6718=c["flux"][:, 2], flux_s2_6733=c["flux"][:, 3], ferr=c["ferr"],
                        n2_ha=c["flux"][:, 1] / c["flux"][:, 0], s2_ratio=c["flux"][:, 2] / c["flux"][:, 3],
                        cube_x=c["x"].astype(np.int16), cube_y=c["y"].astype(np.int16))
    rec = np.zeros(nout, dtype=[("p", "<f2", 4), ("c", "u1", 4)])
    rec["p"][:, :3] = pos[pick]; rec["p"][:, 3] = weight
    rec["c"][:, :3] = col[pick]
    dest = Path(args.out) if args.out else DATA / "crab_filaments.bin"
    dest.write_bytes(b"CRF1" + struct.pack("<I", nout) + rec.tobytes())
    ext = np.abs(pos[pick]).max(0)
    print(f"wrote {dest} ({nout} of {inside.sum()} components inside the photo; V_SYS {vsys:+.1f} km/s); "
          f"extent (ly) east {ext[0]:.2f} north {ext[1]:.2f} depth {ext[2]:.2f}")


PULSAR = ((5 + 34 / 60 + 31.94 / 3600) * 15, 22 + 52.2 / 3600)   # J2000, the Crab pulsar
CENTRE_R = 60.0                                                     # arcsec


def cmd_centre(args):
    """The expansion centre's velocity: the midpoint of the 1st and 99th percentile velocities of the components within
    60" of the pulsar, where every line of sight crosses both the near and the far side of the shell. (Other reasonable
    choices, 30" or 90", or a flux-weighted mean, give -84 to +88 km/s: about +-0.08 pc = +-0.27 light-years of depth
    at E_RATE.)"""
    fit = load_fit(args.outdir)
    c = components(fit)
    c = select(c, coherent(c))
    wz = np.load(Path(args.outdir) / "wcs.npz")
    ra, dec = pix_to_radec(dict(crpix=wz["crpix"], crval=wz["crval"], pc=wz["pc"]), c["x"], c["y"])
    r = np.hypot((ra - PULSAR[0]) * math.cos(math.radians(PULSAR[1])), dec - PULSAR[1]) * 3600
    v = c["v"][r < CENTRE_R]
    lo, hi = np.percentile(v, [1, 99])
    vsys = float(0.5 * (lo + hi))
    print(f"{len(v)} components within {CENTRE_R:.0f}\" of the pulsar: 1st / 99th percentile {lo:+.0f} / {hi:+.0f} km/s, "
          f"centre {vsys:+.1f} km/s")
    np.save(Path(args.outdir) / "vsys.npy", vsys)


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sp = p.add_subparsers(dest="cmd", required=True)
    f = sp.add_parser("fit"); f.add_argument("cube"); f.add_argument("outdir")
    f.add_argument("--region", type=int, nargs=4); f.add_argument("--strip", type=int, default=32)
    f.add_argument("--block", type=int, default=2048)
    f.add_argument("--workers", type=int, default=1)
    r = sp.add_parser("register"); r.add_argument("cube"); r.add_argument("outdir"); r.add_argument("martin")
    c = sp.add_parser("compare"); c.add_argument("outdir"); c.add_argument("martin"); c.add_argument("--reg")
    c.add_argument("--all", action="store_true", help="every component, not only spatially coherent ones")
    b = sp.add_parser("bin"); b.add_argument("outdir"); b.add_argument("out", nargs="?")
    ce = sp.add_parser("centre"); ce.add_argument("outdir")
    a = p.parse_args()
    if a.cmd == "fit":
        cube = Cube(a.cube)
        Path(a.outdir).mkdir(parents=True, exist_ok=True)
        np.savez(Path(a.outdir) / "wcs.npz", **cube.wcs())
        cmd_fit(a)
    elif a.cmd == "register":
        Path(a.outdir).mkdir(parents=True, exist_ok=True)
        cmd_register(a)
    elif a.cmd == "compare":
        cmd_compare(a)
    elif a.cmd == "bin":
        cmd_bin(a)
    elif a.cmd == "centre":
        cmd_centre(a)


if __name__ == "__main__":
    main()
