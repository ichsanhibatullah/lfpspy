"""Spectral ratios (V/H, H/V) and power spectral density per window."""

from __future__ import annotations

from dataclasses import dataclass, field, replace

import numpy as np
from scipy.integrate import trapezoid
from scipy.signal import periodogram
from scipy.signal.windows import tukey

from .windowing import Windows

__all__ = [
    "WindowSpectra",
    "spectral_ratio",
    "psd",
    "konno_ohmachi",
    "default_frequencies",
]

_STATISTICS = ("lognormal", "median", "mean")


@dataclass(frozen=True)
class WindowSpectra:
    """One spectrum (or spectral ratio) per window, plus which windows are kept.

    Every summary (curve, peak, attribute) is computed from the accepted
    windows with the same statistic, so values before and after window
    rejection are directly comparable.

    Attributes
    ----------
    frequency : numpy.ndarray
        Frequencies in Hz, shape ``(n_freq,)``.
    curves : numpy.ndarray
        Shape ``(n_windows, n_freq)``.
    accepted : numpy.ndarray of bool
        Shape ``(n_windows,)``. All True until :func:`lfpspy.reject_windows`.
    kind : str
        ``"vh"``, ``"hv"`` or ``"psd"``.
    units : str
        Units of ``curves`` (``""`` for ratios).
    statistic : {"lognormal", "median", "mean"}
        How the representative curve is computed across windows.
    windows : Windows
        Source windows (for metadata).
    meta : dict
        Settings used to build the spectra.
    """

    frequency: np.ndarray
    curves: np.ndarray
    accepted: np.ndarray
    kind: str
    units: str
    statistic: str
    windows: Windows = field(repr=False)
    meta: dict = field(default_factory=dict)

    # ----- window-level ------------------------------------------------
    @property
    def n_windows(self) -> int:
        return self.curves.shape[0]

    @property
    def n_accepted(self) -> int:
        return int(self.accepted.sum())

    def with_accepted(self, accepted: np.ndarray) -> WindowSpectra:
        """Return a copy with a different acceptance mask."""
        accepted = np.asarray(accepted, dtype=bool)
        if accepted.shape != self.accepted.shape:
            raise ValueError("mask shape does not match the number of windows")
        return replace(self, accepted=accepted)

    def reset(self) -> WindowSpectra:
        """Return a copy with every window accepted."""
        return self.with_accepted(np.ones(self.n_windows, dtype=bool))

    def _band_mask(self, band) -> np.ndarray:
        if band is None:
            return np.ones_like(self.frequency, dtype=bool)
        lo, hi = band
        mask = (self.frequency >= lo) & (self.frequency <= hi)
        if not mask.any():
            raise ValueError(f"No frequencies inside band {band}")
        return mask

    def window_peaks(self, band=None, accepted_only: bool = False) -> np.ndarray:
        """Peak frequency of each window, searched inside ``band``."""
        mask = self._band_mask(band)
        curves = self.curves[self.accepted] if accepted_only else self.curves
        idx = np.argmax(curves[:, mask], axis=1)
        return self.frequency[mask][idx]

    # ----- across windows ---------------------------------------------
    def curve(self, statistic: str | None = None) -> np.ndarray:
        """Representative curve over accepted windows."""
        stat = statistic or self.statistic
        c = self.curves[self.accepted]
        if len(c) == 0:
            raise ValueError("No accepted windows")
        if stat == "lognormal":
            return np.exp(np.mean(np.log(c), axis=0))
        if stat == "median":
            return np.median(c, axis=0)
        if stat == "mean":
            return np.mean(c, axis=0)
        raise ValueError(f"statistic must be one of {_STATISTICS}")

    def spread(self, statistic: str | None = None) -> tuple[np.ndarray, np.ndarray]:
        """Lower and upper one-standard-deviation curves over accepted windows.

        For ``lognormal`` the bounds are ``exp(mu +/- sigma)`` of ln(curves);
        otherwise ``curve +/- std``.
        """
        stat = statistic or self.statistic
        c = self.curves[self.accepted]
        ddof = 1 if len(c) > 1 else 0
        if stat == "lognormal":
            lc = np.log(c)
            mu, sd = lc.mean(axis=0), lc.std(axis=0, ddof=ddof)
            return np.exp(mu - sd), np.exp(mu + sd)
        mid = self.curve(stat)
        sd = c.std(axis=0, ddof=ddof)
        return mid - sd, mid + sd

    def peak(self, band=None, statistic: str | None = None) -> tuple[float, float]:
        """Frequency and amplitude of the representative curve's maximum in ``band``."""
        mask = self._band_mask(band)
        y = self.curve(statistic)[mask]
        i = int(np.argmax(y))
        return float(self.frequency[mask][i]), float(y[i])

    def band_integral(self, band, baseline: float = 0.0, statistic: str | None = None) -> float:
        """Area of the representative curve above ``baseline`` inside ``band``.

        The curve is interpolated at the band edges so the result does not
        depend on where frequency samples happen to fall.
        """
        lo, hi = band
        f = self.frequency
        if lo < f[0] or hi > f[-1]:
            raise ValueError(
                f"Band {band} is outside the computed frequencies ({f[0]:.3g}-{f[-1]:.3g} Hz)"
            )
        y = self.curve(statistic)
        inner = (f > lo) & (f < hi)
        fx = np.concatenate([[lo], f[inner], [hi]])
        yx = np.concatenate([[np.interp(lo, f, y)], y[inner], [np.interp(hi, f, y)]])
        return float(trapezoid(np.clip(yx - baseline, 0, None), fx))


# ---------------------------------------------------------------------------
# Smoothing
# ---------------------------------------------------------------------------
def konno_ohmachi(
    frequency: np.ndarray, spectra: np.ndarray, centers: np.ndarray, b: float = 40.0
) -> np.ndarray:
    """Konno and Ohmachi (1998) smoothing evaluated at ``centers``.

    Parameters
    ----------
    frequency : array, shape (n_f,)
        Frequencies of ``spectra``. Zero frequency is ignored.
    spectra : array, shape (..., n_f)
    centers : array, shape (n_c,)
        Frequencies at which the smoothed spectrum is returned.
    b : float
        Bandwidth coefficient (40 is the usual choice).
    """
    f = np.asarray(frequency, dtype=float)
    keep = f > 0
    f = f[keep]
    s = np.asarray(spectra)[..., keep]
    with np.errstate(divide="ignore", invalid="ignore"):
        x = b * np.log10(f[None, :] / np.asarray(centers, dtype=float)[:, None])
        w = (np.sin(x) / x) ** 4
    w[x == 0] = 1.0
    w /= w.sum(axis=1, keepdims=True)
    return s @ w.T


def default_frequencies(windows: Windows, n: int = 256) -> np.ndarray:
    """Log-spaced frequencies covering the filter band (or 0.1 Hz to 0.4 fs)."""
    lo, hi = windows.band if windows.band is not None else (0.1, 0.4 * windows.fs)
    fmin = max(lo, 2.0 / windows.length)
    return np.geomspace(fmin, hi, n)


def _resample(freq, spectra, centers, smoothing):
    if smoothing is None:
        return np.stack([np.interp(centers, freq, row) for row in spectra])
    return konno_ohmachi(freq, spectra, centers, b=smoothing)


# ---------------------------------------------------------------------------
# Spectral ratio
# ---------------------------------------------------------------------------
def _combine_horizontal(n, e, method):
    if method == "geometric-mean":
        return np.sqrt(n * e)
    if method == "quadratic-mean":
        return np.sqrt((n**2 + e**2) / 2)
    if method == "arithmetic-mean":
        return (n + e) / 2
    if method == "total":
        return np.sqrt(n**2 + e**2)
    raise ValueError(
        "horizontal must be 'geometric-mean', 'quadratic-mean', 'arithmetic-mean' or 'total'"
    )


def spectral_ratio(
    windows: Windows,
    kind: str = "vh",
    horizontal: str = "geometric-mean",
    smoothing: float | None = 40.0,
    frequencies: np.ndarray | None = None,
    taper: float = 0.1,
    statistic: str = "lognormal",
) -> WindowSpectra:
    """V/H (or H/V) spectral ratio for every window.

    Amplitude spectra of each component are tapered, smoothed (Konno-Ohmachi)
    onto ``frequencies`` and then divided.

    Parameters
    ----------
    windows : Windows
    kind : {"vh", "hv"}
    horizontal : str
        How N and E are combined: ``geometric-mean`` (default),
        ``quadratic-mean``, ``arithmetic-mean`` or ``total``.
    smoothing : float or None
        Konno-Ohmachi bandwidth ``b``. ``None`` disables smoothing.
    frequencies : array, optional
        Output frequencies. Defaults to 256 log-spaced values over the band.
    taper : float
        Tukey taper fraction (0 = rectangular, 1 = Hann).
    statistic : {"lognormal", "median", "mean"}
        Statistic for the representative curve.
    """
    kind = kind.lower()
    if kind not in ("vh", "hv"):
        raise ValueError("kind must be 'vh' or 'hv'")
    if statistic not in _STATISTICS:
        raise ValueError(f"statistic must be one of {_STATISTICS}")
    centers = default_frequencies(windows) if frequencies is None else np.asarray(frequencies)

    w = tukey(windows.n_samples, alpha=taper)
    freq = np.fft.rfftfreq(windows.n_samples, d=1 / windows.fs)
    amp = {c: np.abs(np.fft.rfft(windows.component(c) * w, axis=1)) for c in "ZNE"}
    sm = {c: _resample(freq, a, centers, smoothing) for c, a in amp.items()}
    hor = _combine_horizontal(sm["N"], sm["E"], horizontal)
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = sm["Z"] / hor if kind == "vh" else hor / sm["Z"]
    ratio = np.where(np.isfinite(ratio) & (ratio > 0), ratio, np.nan)
    ok = ~np.isnan(ratio).any(axis=1)
    return WindowSpectra(
        frequency=centers,
        curves=ratio,
        accepted=ok,
        kind=kind,
        units="",
        statistic=statistic,
        windows=windows,
        meta={"horizontal": horizontal, "smoothing": smoothing, "taper": taper},
    )


# ---------------------------------------------------------------------------
# Power spectral density
# ---------------------------------------------------------------------------
def psd(
    windows: Windows,
    component: str = "Z",
    smoothing: float | None = 40.0,
    frequencies: np.ndarray | None = None,
    taper: float = 0.1,
    statistic: str = "lognormal",
) -> WindowSpectra:
    """One-sided power spectral density of one component for every window.

    Uses :func:`scipy.signal.periodogram` with ``scaling="density"``, which
    doubles the one-sided spectrum and corrects for the taper, so the
    integral of the PSD over frequency equals the signal variance.
    Units are ``record.units`` squared per Hz.
    """
    if statistic not in _STATISTICS:
        raise ValueError(f"statistic must be one of {_STATISTICS}")
    centers = default_frequencies(windows) if frequencies is None else np.asarray(frequencies)
    freq, p = periodogram(
        windows.component(component),
        fs=windows.fs,
        window=("tukey", taper),
        detrend=False,
        scaling="density",
        axis=-1,
    )
    sm = _resample(freq, p, centers, smoothing)
    sm = np.where(sm > 0, sm, np.nan)
    ok = ~np.isnan(sm).any(axis=1)
    units = windows.record.units
    return WindowSpectra(
        frequency=centers,
        curves=sm,
        accepted=ok,
        kind="psd",
        units=f"({units})^2/Hz" if "/" in units else f"{units}^2/Hz",
        statistic=statistic,
        windows=windows,
        meta={"component": component.upper(), "smoothing": smoothing, "taper": taper},
    )
