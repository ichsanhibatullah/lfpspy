"""Station-level LFPS attributes."""

from __future__ import annotations

from dataclasses import asdict, dataclass

from .spectra import WindowSpectra

__all__ = ["LFPSAttributes", "lfps_attributes", "vh_integral", "psd_iz"]


def vh_integral(ratio: WindowSpectra, band=(1.0, 6.0), threshold: float = 1.0) -> float:
    """Area of the V/H curve above ``threshold`` inside ``band`` (Hz)."""
    if ratio.kind not in ("vh", "hv"):
        raise ValueError("vh_integral needs a spectral ratio")
    return ratio.band_integral(band, baseline=threshold)


def psd_iz(spectrum: WindowSpectra, band=(1.0, 4.0)) -> float:
    """Integral of the vertical PSD inside ``band`` (Hz), in ``units^2``."""
    if spectrum.kind != "psd":
        raise ValueError("psd_iz needs a PSD")
    return spectrum.band_integral(band, baseline=0.0)


@dataclass(frozen=True)
class LFPSAttributes:
    """Station summary for LFPS interpretation.

    Peaks and integrals use the representative curve of accepted windows.
    """

    station: str
    starttime: str
    duration_s: float
    f0_vh_hz: float
    vh_max: float
    vh_integral: float
    f0_psd_hz: float
    psd_max: float
    psd_iz: float
    psd_units: str
    vh_band_hz: tuple
    psd_band_hz: tuple
    statistic: str
    n_windows: int
    n_accepted_vh: int
    n_accepted_psd: int

    def to_dict(self) -> dict:
        d = asdict(self)
        d["vh_band_hz"] = f"{self.vh_band_hz[0]:g}-{self.vh_band_hz[1]:g}"
        d["psd_band_hz"] = f"{self.psd_band_hz[0]:g}-{self.psd_band_hz[1]:g}"
        return d


def lfps_attributes(
    ratio: WindowSpectra,
    spectrum: WindowSpectra,
    vh_band=(1.0, 6.0),
    psd_band=(1.0, 4.0),
) -> LFPSAttributes:
    """Compute f0, peak amplitude, V/H integral and PSD-IZ for one station."""
    if ratio.statistic != spectrum.statistic:
        raise ValueError(
            "V/H and PSD use different statistics "
            f"({ratio.statistic} vs {spectrum.statistic}); use the same for both"
        )
    rec = ratio.windows.record
    f_vh, a_vh = ratio.peak(vh_band)
    f_psd, a_psd = spectrum.peak(psd_band)
    return LFPSAttributes(
        station=rec.name,
        starttime=str(rec.starttime),
        duration_s=rec.duration,
        f0_vh_hz=f_vh,
        vh_max=a_vh,
        vh_integral=vh_integral(ratio, vh_band),
        f0_psd_hz=f_psd,
        psd_max=a_psd,
        psd_iz=psd_iz(spectrum, psd_band),
        psd_units=spectrum.units,
        vh_band_hz=tuple(vh_band),
        psd_band_hz=tuple(psd_band),
        statistic=ratio.statistic,
        n_windows=ratio.n_windows,
        n_accepted_vh=ratio.n_accepted,
        n_accepted_psd=spectrum.n_accepted,
    )
