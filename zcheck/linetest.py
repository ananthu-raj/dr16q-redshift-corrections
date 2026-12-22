"""Decide which of two redshifts a quasar spectrum supports, from its emission lines.

A line that sits at the right place for both redshifts proves nothing, so the
test rests on lines that only one of them explains.
"""
import numpy as np

from zcheck.spectra import WAVE

C = 299792.458
BROAD = {"Lya": 1215.7, "CIV": 1549.5, "CIII": 1908.7, "MgII": 2799.0, "Hb": 4862.7, "Ha": 6564.6}
NARROW = {"OII": 3728.5, "OIII": 5008.2}
SNR_MIN = 6.0
SHARED = 0.015  # lines closer than this fraction of wavelength count as the same feature
SKY = [(5570, 5585), (7590, 7700)]  # bright sky line and telluric band


def rebin(flux, ivar, n):
    m = WAVE.size // n * n
    v = ivar[:m].reshape(-1, n)
    t = v.sum(1)
    return WAVE[:m].reshape(-1, n).mean(1), (flux[:m].reshape(-1, n) * v).sum(1) / np.where(t > 0, t, 1), t


def prepare(flux, ivar):
    ivar = np.where(np.isfinite(flux) & np.isfinite(ivar), ivar, 0)
    flux = np.where(ivar > 0, flux, 0)
    for a, b in SKY:
        ivar = np.where((WAVE > a) & (WAVE < b), 0, ivar)
    return {"broad": rebin(flux, ivar, 4), "narrow": rebin(flux, ivar, 1)}


def fit_line(data, centre, sigma, window):
    """Gaussian on a quadratic continuum. Returns S/N and observed equivalent width."""
    wave, flux, ivar = data
    lo, hi = np.searchsorted(wave, [centre - window, centre + window])
    w, f, v = wave[lo:hi], flux[lo:hi], ivar[lo:hi]
    core = np.abs(w - centre) < 1.5 * sigma
    if centre - 2 * sigma < WAVE[0] + 20 or centre + 2 * sigma > WAVE[-1] - 20 or core.sum() < 3 or (v[core] > 0).mean() < 0.6:
        return None
    x = (w - centre) / window
    design = np.stack([np.exp(-0.5 * ((w - centre) / sigma) ** 2), np.ones_like(x), x, x * x], 1)
    cov = np.linalg.pinv(design.T @ (design * v[:, None]))
    coef = cov @ (design.T @ (f * v))
    chi2 = np.sum((f - design @ coef) ** 2 * v) / max(1, (v > 0).sum() - 4)
    err = np.sqrt(max(cov[0, 0], 1e-30) * max(1.0, chi2))
    level = max(coef[1], 1e-3)
    return coef[0] / err, coef[0] * sigma * np.sqrt(2 * np.pi) / level


def measure(data, z):
    """Best fit of each line that falls in the spectrum: observed wavelength, S/N, rest-frame width."""
    out = {}
    for lines, kind, widths, shifts in ((BROAD, "broad", (900, 1800, 3500), (-1500, 0, 1500)),
                                        (NARROW, "narrow", (120, 250), (-300, 0, 300))):
        for name, rest in lines.items():
            best = None
            for v in shifts:
                centre = rest * (1 + z) * (1 + v / C)
                for s in widths:
                    sigma = centre * s / C
                    r = fit_line(data[kind], centre, sigma, max(6 * sigma, 90 if kind == "broad" else 40))
                    if r and (best is None or r[0] > best[1]):
                        best = (centre, r[0], r[1] / (1 + z))
            if best:
                out[name] = best
    return out


def compare(flux, ivar, z_a, z_b):
    """Return the verdict ("a", "b" or "unclear") and the evidence behind it.

    A redshift wins if it explains at least two lines, at least one of them is
    not explained by the other redshift, and the other explains none of its own.
    """
    data = prepare(flux, ivar)
    m = {"a": measure(data, z_a), "b": measure(data, z_b)}
    found = {k: {n for n, r in v.items() if r[1] > SNR_MIN} for k, v in m.items()}
    own = {}
    for k, other in (("a", "b"), ("b", "a")):
        taken = [r[0] for n, r in m[other].items() if n in found[other]]
        own[k] = {n for n in found[k] if all(abs(m[k][n][0] / w - 1) > SHARED for w in taken)}
    verdict = "unclear"
    for k, other in (("a", "b"), ("b", "a")):
        if len(found[k]) >= 2 and own[k] and not own[other]:
            verdict = k
    return verdict, {"found": found, "own": own, "lines": m}
