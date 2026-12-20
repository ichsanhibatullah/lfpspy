"""Frequency-domain window rejection."""

from __future__ import annotations

import logging
from dataclasses import dataclass

import numpy as np
from scipy.integrate import trapezoid

from .spectra import WindowSpectra

__all__ = ["RejectionReport", "reject_windows"]

log = logging.getLogger("lfpspy")


@dataclass(frozen=True)
class RejectionReport:
    """What happened during window rejection.

    ``center`` and ``spread`` describe the per-window statistic used for the
    decision: the peak frequency in Hz for ``method="peak-frequency"``, or
    the median and robust spread of ln(band power) for ``method="band-power"``.
    For a lognormal peak-frequency run ``spread`` is the standard deviation of ln(f0).
    """

    method: str
    distribution: str
    n: float
    iterations: int
    converged: bool
    n_initial: int
    n_accepted: int
    center_before: float
    spread_before: float
    center_after: float
    spread_after: float

    @property
    def n_rejected(self) -> int:
        return self.n_initial - self.n_accepted


def _stats(x, distribution):
    if distribution == "lognormal":
        lx = np.log(x)
        sd = lx.std(ddof=1) if len(lx) > 1 else 0.0
        return float(np.exp(lx.mean())), float(sd)
    sd = x.std(ddof=1) if len(x) > 1 else 0.0
    return float(x.mean()), float(sd)


def _bounds(center, spread, n, distribution):
    if distribution == "lognormal":
        return center * np.exp(-n * spread), center * np.exp(n * spread)
    return center - n * spread, center + n * spread


def _distance(a, b, distribution):
    if distribution == "lognormal":
        return abs(np.log(a) - np.log(b))
    return abs(a - b)


def _peak_frequency(spec, n, distribution, max_iter, band, tol):
    accepted = spec.accepted.copy()
    n0 = int(accepted.sum())
    peaks = spec.window_peaks(band)
    c0, s0 = _stats(peaks[accepted], distribution)
    converged = False
    it = 0
    for it in range(1, max_iter + 1):  # noqa: B007
        cur = spec.with_accepted(accepted)
        c_b, s_b = _stats(peaks[accepted], distribution)
        d_b = _distance(c_b, cur.peak(band)[0], distribution)

        lo, hi = _bounds(c_b, s_b, n, distribution)
        new = accepted & (peaks >= lo) & (peaks <= hi)
        if not new.any():
            raise RuntimeError(
                "Every window was rejected. Increase n or check the data."
            )
        after = spec.with_accepted(new)
        c_a, s_a = _stats(peaks[new], distribution)
        d_a = _distance(c_a, after.peak(band)[0], distribution)
        accepted = new

        if d_b == 0 or s_b == 0 or s_a == 0:
            converged = True
            break
        if abs(d_a - d_b) / d_b < tol and abs(s_a - s_b) / s_b < tol:
            converged = True
            break
    c1, s1 = _stats(peaks[accepted], distribution)
    return accepted, it, converged, n0, (c0, s0, c1, s1)


def _robust(x):
    med = float(np.median(x))
    return med, float(1.4826 * np.median(np.abs(x - med)))


def _band_power(spec, n, max_iter, band, tol):
    if band is None:
        raise ValueError("method='band-power' needs a band, e.g. band=(1, 4)")
    lo_f, hi_f = band
    m = (spec.frequency >= lo_f) & (spec.frequency <= hi_f)
    with np.errstate(divide="ignore", invalid="ignore"):
        power = np.log(trapezoid(spec.curves[:, m], spec.frequency[m], axis=1))
    accepted = spec.accepted & np.isfinite(power)
    n0 = int(spec.accepted.sum())
    c0, s0 = _robust(power[accepted])
    converged = False
    it = 0
    for it in range(1, max_iter + 1):  # noqa: B007
        c, s = _robust(power[accepted])
        new = accepted & (np.abs(power - c) <= n * s) if s > 0 else accepted
        if not new.any():
            raise RuntimeError("Every window was rejected. Increase n or check the data.")
        changed = bool((new != accepted).any())
        accepted = new
        if not changed:
            converged = True
            break
    c1, s1 = _robust(power[accepted])
    return accepted, it, converged, n0, (c0, s0, c1, s1)


def reject_windows(
    spectra: WindowSpectra,
    n: float = 2.0,
    method: str = "peak-frequency",
    distribution: str = "lognormal",
    band: tuple | None = None,
    max_iter: int = 50,
    tol: float = 0.01,
) -> tuple[WindowSpectra, RejectionReport]:
    """Reject outlier windows and return the cleaned spectra plus a report.

    ``method="peak-frequency"`` is the algorithm of Cox et al. (2020): windows
    whose peak frequency lies outside ``center +/- n * spread`` are rejected,
    repeating until the distance between the mean window peak and the peak of
    the mean curve, and the spread of window peaks, both change by less than
    ``tol`` (relative). ``distribution="lognormal"`` follows the paper and
    works on ln(f0).

    ``method="band-power"`` rejects windows whose ln(power) integrated over
    ``band`` is more than ``n`` robust standard deviations (1.4826 x MAD) from
    the median, repeating until no window changes. It targets transient
    energy (traffic, wind) and is the better fit for PSD-IZ. Use ``n=3`` or
    more: with a robust spread, ``n=2`` also trims ordinary windows.

    The input is not modified; the returned spectra carry a new acceptance
    mask, so plots can still show the rejected windows.
    """
    if distribution not in ("lognormal", "normal"):
        raise ValueError("distribution must be 'lognormal' or 'normal'")
    if method == "peak-frequency":
        accepted, it, conv, n0, st = _peak_frequency(spectra, n, distribution, max_iter, band, tol)
    elif method == "band-power":
        distribution = "lognormal"  # ln(power) is tested as normal
        accepted, it, conv, n0, st = _band_power(spectra, n, max_iter, band, tol)
    else:
        raise ValueError("method must be 'peak-frequency' or 'band-power'")

    report = RejectionReport(
        method=method,
        distribution=distribution,
        n=float(n),
        iterations=it,
        converged=conv,
        n_initial=n0,
        n_accepted=int(accepted.sum()),
        center_before=st[0],
        spread_before=st[1],
        center_after=st[2],
        spread_after=st[3],
    )
    if not conv:
        log.warning("Window rejection did not converge after %d iterations", it)
    log.info(
        "%s rejection on %s: kept %d of %d windows in %d iterations",
        method, spectra.kind, report.n_accepted, report.n_initial, it,
    )
    return spectra.with_accepted(accepted), report
