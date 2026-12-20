"""Filtering and splitting a record into time windows."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view
from scipy.signal import butter, detrend, sosfiltfilt

from .io import Record

__all__ = ["Windows", "window", "bandpass"]


@dataclass(frozen=True)
class Windows:
    """Equal-length, filtered and detrended windows of a record.

    Attributes
    ----------
    z, n, e : numpy.ndarray
        Arrays of shape ``(n_windows, n_samples)``. No taper is applied here;
        each spectral method applies its own taper with the right scaling.
    starts : numpy.ndarray
        Start of each window in seconds after ``record.starttime``.
    length : float
        Window length in seconds.
    overlap : float
        Fraction of overlap between consecutive windows.
    band : tuple of float or None
        Band-pass corners in Hz, or None when no filter was applied.
    record : Record
        The record the windows were cut from (for metadata).
    """

    z: np.ndarray
    n: np.ndarray
    e: np.ndarray
    starts: np.ndarray
    length: float
    overlap: float
    band: tuple | None
    record: Record

    @property
    def fs(self) -> float:
        return self.record.fs

    @property
    def n_windows(self) -> int:
        return self.z.shape[0]

    @property
    def n_samples(self) -> int:
        return self.z.shape[1]

    @property
    def times(self):
        """Window centre times as ``obspy.UTCDateTime`` objects."""
        t0 = self.record.starttime
        return [t0 + float(s) + self.length / 2 for s in self.starts]

    def component(self, name: str) -> np.ndarray:
        try:
            return {"Z": self.z, "N": self.n, "E": self.e}[name.upper()]
        except KeyError:
            raise ValueError("component must be 'Z', 'N' or 'E'") from None


def bandpass(data: np.ndarray, fs: float, low: float, high: float, order: int = 4) -> np.ndarray:
    """Zero-phase Butterworth band-pass along the last axis."""
    nyq = fs / 2
    if not 0 < low < high:
        raise ValueError(f"Band corners must satisfy 0 < low < high, got ({low}, {high})")
    if high >= nyq:
        raise ValueError(f"High corner {high} Hz must be below Nyquist ({nyq} Hz)")
    sos = butter(order, [low, high], btype="bandpass", fs=fs, output="sos")
    return sosfiltfilt(sos, data, axis=-1)


def window(
    record: Record,
    length: float = 60.0,
    overlap: float = 0.5,
    band: tuple | None = (0.5, 10.0),
    filter_order: int = 4,
) -> Windows:
    """Filter a record and cut it into windows.

    Parameters
    ----------
    record : Record
        Output of :func:`lfpspy.read`.
    length : float
        Window length in seconds. Any value works; it does not need to make the
        frequency bins land on round numbers.
    overlap : float
        Overlap between consecutive windows, ``0 <= overlap < 1``.
    band : (low, high) or None
        Band-pass corners in Hz applied to the whole trace before windowing.
        ``None`` skips filtering.
    filter_order : int
        Butterworth order (applied forward and backward).
    """
    if length <= 0:
        raise ValueError("length must be positive")
    if not 0 <= overlap < 1:
        raise ValueError("overlap must be in [0, 1)")
    nwin = int(round(length * record.fs))
    if nwin > record.npts:
        raise ValueError(
            f"Window of {length} s is longer than the record ({record.duration:.0f} s)"
        )
    step = max(1, int(round(nwin * (1 - overlap))))

    comps = np.vstack([record.z, record.n, record.e])
    comps = comps - comps.mean(axis=1, keepdims=True)
    if band is not None:
        band = (float(band[0]), float(band[1]))
        comps = bandpass(comps, record.fs, band[0], band[1], filter_order)

    views = sliding_window_view(comps, nwin, axis=1)[:, ::step, :]
    views = detrend(views, axis=-1, type="linear")
    starts = np.arange(views.shape[1]) * step / record.fs
    return Windows(
        z=views[0],
        n=views[1],
        e=views[2],
        starts=starts,
        length=nwin / record.fs,
        overlap=overlap,
        band=band,
        record=record,
    )
