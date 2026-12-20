"""One-call processing for a station or a whole survey."""

from __future__ import annotations

import glob
import logging
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np

from .attributes import LFPSAttributes, lfps_attributes
from .io import Record, read
from .polarization import PolarizationResult, polarization
from .rejection import RejectionReport, reject_windows
from .spectra import WindowSpectra, psd, spectral_ratio
from .windowing import window

__all__ = ["Settings", "StationResult", "process", "batch"]

log = logging.getLogger("lfpspy")


@dataclass
class Settings:
    """All processing choices in one place. Defaults follow lfpspy 1.x where sensible.

    Every field maps to an argument of the step functions; see their docstrings.
    """

    window_length: float = 60.0
    overlap: float = 0.5
    filter_band: tuple = (0.5, 10.0)
    filter_order: int = 4
    taper: float = 0.1
    smoothing: float | None = 40.0
    n_frequencies: int = 256
    statistic: str = "lognormal"
    kind: str = "vh"
    horizontal: str = "geometric-mean"
    vh_band: tuple = (1.0, 6.0)
    psd_band: tuple = (1.0, 4.0)
    reject: bool = True
    n_vh: float = 2.0
    n_psd: float = 2.0
    psd_rejection: str = "peak-frequency"
    distribution: str = "lognormal"
    max_iter: int = 50
    polarization: bool = True
    polarization_length: float | None = None
    polarization_band: tuple | None = (1.0, 4.0)
    output: str = "VEL"

    def to_dict(self) -> dict:
        return asdict(self)


@dataclass
class StationResult:
    """Everything computed for one station."""

    record: Record
    ratio: WindowSpectra
    psd: WindowSpectra
    attributes: LFPSAttributes
    settings: Settings
    vh_report: RejectionReport | None = None
    psd_report: RejectionReport | None = None
    polarization: PolarizationResult | None = field(default=None, repr=False)

    def summary(self) -> dict:
        """One flat row for a survey table."""
        row = {"station": self.record.name, **self.record.coordinates}
        row.update(self.attributes.to_dict())
        row["units"] = self.record.units
        if self.polarization is not None:
            row.update(self.polarization.summary())
        return row

    def plot(self, **kwargs):
        """Four-panel V/H and PSD figure. Returns the matplotlib Figure."""
        from .plotting import plot_station

        return plot_station(self, **kwargs)

    def plot_polarization(self, **kwargs):
        from .plotting import plot_polarization

        if self.polarization is None:
            raise ValueError("Polarization was not computed (settings.polarization=False)")
        return plot_polarization(self.polarization, **kwargs)


def process(source, inventory=None, settings: Settings | None = None, **overrides) -> StationResult:
    """Run the full LFPS workflow on one station.

    Parameters
    ----------
    source : path or obspy.Stream
        Three-component recording.
    inventory : StationXML path or obspy.Inventory, optional
        Removes the instrument response so PSD values are in physical units.
    settings : Settings, optional
    **overrides
        Any :class:`Settings` field, e.g. ``window_length=30, n_vh=1.8``.
    """
    s = Settings(**{**(settings.to_dict() if settings else {}), **overrides})
    rec = read(source, inventory=inventory, output=s.output)
    win = window(rec, s.window_length, s.overlap, s.filter_band, s.filter_order)
    lo = max(s.filter_band[0], 2.0 / win.length) if s.filter_band else 2.0 / win.length
    hi = s.filter_band[1] if s.filter_band else 0.4 * rec.fs
    freqs = np.geomspace(lo, hi, s.n_frequencies)
    common = dict(smoothing=s.smoothing, frequencies=freqs, taper=s.taper, statistic=s.statistic)
    ratio = spectral_ratio(win, kind=s.kind, horizontal=s.horizontal, **common)
    power = psd(win, component="Z", **common)

    vh_report = psd_report = None
    if s.reject:
        ratio, vh_report = reject_windows(
            ratio, n=s.n_vh, distribution=s.distribution, band=s.vh_band, max_iter=s.max_iter
        )
        power, psd_report = reject_windows(
            power,
            n=s.n_psd,
            method=s.psd_rejection,
            distribution=s.distribution,
            band=s.psd_band,
            max_iter=s.max_iter,
        )

    attrs = lfps_attributes(ratio, power, s.vh_band, s.psd_band)

    pol = None
    if s.polarization:
        pwin = window(
            rec,
            s.polarization_length or s.window_length,
            s.overlap,
            s.polarization_band,
            s.filter_order,
        )
        pol = polarization(pwin)

    return StationResult(rec, ratio, power, attrs, s, vh_report, psd_report, pol)


def _expand(sources) -> list:
    if isinstance(sources, (str, Path)):
        p = Path(sources)
        if p.is_dir():
            return sorted(str(x) for x in p.iterdir() if x.is_file())
        return sorted(glob.glob(str(sources)))
    return list(sources)


def _run_one(args):
    src, inventory, settings, figures = args
    try:
        res = process(src, inventory=inventory, settings=settings)
        row = res.summary()
        if figures:
            import matplotlib

            matplotlib.use("Agg", force=False)
            import matplotlib.pyplot as plt

            out = Path(figures)
            out.mkdir(parents=True, exist_ok=True)
            fig = res.plot()
            fig.savefig(out / f"{res.record.name}_spectral.png", dpi=150, bbox_inches="tight")
            plt.close(fig)
            if res.polarization is not None:
                fig = res.plot_polarization()
                name = out / f"{res.record.name}_polarization.png"
                fig.savefig(name, dpi=150, bbox_inches="tight")
                plt.close(fig)
        row["source"] = str(src)
        row["error"] = ""
        return row
    except Exception as exc:  # keep going; report the failure in the table
        log.error("Failed on %s: %s", src, exc)
        return {"source": str(src), "error": f"{type(exc).__name__}: {exc}"}


def batch(
    sources,
    inventory=None,
    settings: Settings | None = None,
    figures: str | Path | None = None,
    n_jobs: int = 1,
    **overrides,
):
    """Process many stations and return one row per station as a DataFrame.

    Parameters
    ----------
    sources : folder, glob pattern or list of paths
        e.g. ``"data/*.mseed"``.
    inventory : StationXML path or obspy.Inventory, optional
        One inventory covering every station.
    figures : folder, optional
        Save the spectral and polarization figures of each station there.
    n_jobs : int
        Number of worker processes.

    A station that fails gets a row with the ``error`` column filled instead
    of stopping the run.
    """
    import pandas as pd

    s = Settings(**{**(settings.to_dict() if settings else {}), **overrides})
    paths = _expand(sources)
    if not paths:
        raise FileNotFoundError(f"No files match {sources!r}")
    if isinstance(inventory, (str, Path)):
        import obspy

        inventory = obspy.read_inventory(str(inventory))
    jobs = [(p, inventory, s, figures) for p in paths]
    if n_jobs == 1:
        rows = [_run_one(j) for j in jobs]
    else:
        with ProcessPoolExecutor(max_workers=n_jobs) as ex:
            rows = list(ex.map(_run_one, jobs))
    df = pd.DataFrame(rows)
    front = [c for c in ("station", "latitude", "longitude", "elevation") if c in df.columns]
    return df[front + [c for c in df.columns if c not in front]]
