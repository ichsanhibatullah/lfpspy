"""lfpspy: low-frequency passive seismic (LFPS) processing.

Typical use::

    import lfpspy as lf

    res = lf.process("station.mseed", inventory="station.xml")
    res.attributes          # f0, V/H integral, PSD-IZ, ...
    res.plot()              # matplotlib Figure

    table = lf.batch("data/*.mseed", figures="figures")

Or step by step: :func:`read` -> :func:`window` -> :func:`spectral_ratio` /
:func:`psd` -> :func:`reject_windows` -> :func:`lfps_attributes`, and
:func:`polarization`.
"""

import logging

from .attributes import LFPSAttributes, lfps_attributes, psd_iz, vh_integral
from .io import Record, read
from .pipeline import Settings, StationResult, batch, process
from .plotting import plot_map, plot_polarization, plot_spectra, plot_station
from .polarization import PolarizationResult, axial_mean, axial_variance, polarization
from .rejection import RejectionReport, reject_windows
from .spectra import WindowSpectra, konno_ohmachi, psd, spectral_ratio
from .windowing import Windows, bandpass, window

__version__ = "2.0.0"

__all__ = [
    "LFPSAttributes",
    "PolarizationResult",
    "Record",
    "RejectionReport",
    "Settings",
    "StationResult",
    "WindowSpectra",
    "Windows",
    "axial_mean",
    "axial_variance",
    "bandpass",
    "batch",
    "konno_ohmachi",
    "lfps_attributes",
    "plot_map",
    "plot_polarization",
    "plot_spectra",
    "plot_station",
    "polarization",
    "process",
    "psd",
    "psd_iz",
    "read",
    "reject_windows",
    "spectral_ratio",
    "vh_integral",
    "window",
]

logging.getLogger("lfpspy").addHandler(logging.NullHandler())
