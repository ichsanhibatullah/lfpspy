"""Figures. Every function returns a matplotlib Figure and never calls ``show()``."""

from __future__ import annotations

import numpy as np

__all__ = ["plot_spectra", "plot_station", "plot_polarization", "plot_map"]

_GREY = "#9a9a9a"
_REJECT = "#4fb3bf"
_BAND = "#3b6fb6"
_SPREAD = "#e8a0a0"


def _axes(ax, **subplot_kw):
    import matplotlib.pyplot as plt

    if ax is None:
        fig, ax = plt.subplots(figsize=(6.5, 4.5), **subplot_kw)
        return fig, ax
    return ax.figure, ax


def plot_spectra(
    spectra,
    band=None,
    ax=None,
    show_rejected: bool = True,
    use_all: bool = False,
    n_std: float | None = None,
    title: str | None = None,
):
    """Window curves, representative curve with +/-1 std, peak and shaded band.

    Parameters
    ----------
    spectra : WindowSpectra
    band : (low, high), optional
        Band to shade (V/H above 1, or PSD above 0) and to search the peak in.
    show_rejected : bool
        Draw rejected windows in a separate colour.
    use_all : bool
        Summarise all windows, i.e. the "before rejection" view.
    n_std : float, optional
        Draw the accepted range of window peak frequencies (mean +/- n std).
    """
    spec = spectra.reset() if use_all else spectra
    fig, ax = _axes(ax)
    f = spec.frequency
    if show_rejected and not use_all:
        for row in spec.curves[~spec.accepted]:
            ax.plot(f, row, color=_REJECT, lw=0.4, alpha=0.6)
    for row in spec.curves[spec.accepted]:
        ax.plot(f, row, color=_GREY, lw=0.4, alpha=0.5)

    if n_std is not None:
        peaks = spec.window_peaks(band, accepted_only=True)
        lp = np.log(peaks)
        mu, sd = lp.mean(), lp.std(ddof=1) if len(lp) > 1 else 0.0
        lo_f, hi_f = np.exp(mu - n_std * sd), np.exp(mu + n_std * sd)
        ax.axvspan(lo_f, hi_f, color=_SPREAD, alpha=0.35, lw=0)
        ax.axvline(np.exp(mu), color="k", ls="-.", lw=1)

    curve = spec.curve()
    lo, hi = spec.spread()
    ax.plot(f, curve, color="k", lw=1.8, label=f"{spec.statistic} curve")
    ax.plot(f, lo, "k--", lw=0.9)
    ax.plot(f, hi, "k--", lw=0.9)

    is_ratio = spec.kind in ("vh", "hv")
    if band is not None:
        base = 1.0 if is_ratio else 0.0
        m = (f >= band[0]) & (f <= band[1])
        area = spec.band_integral(band, baseline=base)
        name = "V/H integral" if is_ratio else "PSD-IZ"
        ax.fill_between(
            f[m], base, curve[m], where=curve[m] >= base, color=_BAND, alpha=0.55,
            label=f"{name} = {area:.4g}",
        )
    pf, pa = spec.peak(band)
    ax.plot(pf, pa, "D", ms=7, mfc="lime", mec="k", label=f"peak {pf:.2f} Hz, {pa:.3g}")
    if is_ratio:
        ax.axhline(1.0, color="r", lw=0.8)

    ax.set_xscale("log")
    if not is_ratio:
        ax.set_yscale("log")
    ax.set_xlim(f[0], f[-1])
    ax.set_xlabel("Frequency (Hz)")
    ax.set_ylabel({"vh": "V/H", "hv": "H/V"}.get(spec.kind, f"PSD ({spec.units})"))
    ax.set_title(title or f"{spec.kind.upper()} - {spec.n_accepted}/{spec.n_windows} windows")
    ax.legend(loc="best", fontsize=8)
    ax.grid(True, which="both", lw=0.3, alpha=0.5)
    return fig


def plot_station(result, figsize=(13, 9)):
    """Four panels: V/H and PSD-Z, before and after window rejection."""
    import matplotlib.pyplot as plt

    s = result.settings
    fig, axes = plt.subplots(2, 2, figsize=figsize)
    nv = s.n_vh if s.reject else None
    np_ = s.n_psd if (s.reject and s.psd_rejection == "peak-frequency") else None
    plot_spectra(result.ratio, s.vh_band, axes[0, 0], use_all=True, n_std=nv,
                 title=f"{s.kind.upper()} - all {result.ratio.n_windows} windows")
    plot_spectra(result.ratio, s.vh_band, axes[0, 1], n_std=nv,
                 title=f"{s.kind.upper()} - {result.ratio.n_accepted} accepted")
    plot_spectra(result.psd, s.psd_band, axes[1, 0], use_all=True, n_std=np_,
                 title=f"PSD-Z - all {result.psd.n_windows} windows")
    plot_spectra(result.psd, s.psd_band, axes[1, 1], n_std=np_,
                 title=f"PSD-Z - {result.psd.n_accepted} accepted")
    fig.suptitle(f"Spectral analysis: {result.record.name}  ({result.record.starttime.date})")
    fig.tight_layout()
    return fig


def plot_polarization(pol, figsize=(11, 7)):
    """Dip, azimuth, rectilinearity and largest eigenvalue through time."""
    import matplotlib.pyplot as plt

    from .polarization import axial_mean

    t = pol.minutes
    fig, ax = plt.subplots(2, 2, figsize=figsize, sharex=True)
    ax[0, 0].plot(t, pol.dip, ".k", ms=3)
    ax[0, 0].axhline(np.mean(pol.dip), color="r")
    ax[0, 0].set(ylabel="Dip (deg)", ylim=(0, 90))
    ax[0, 1].plot(t, pol.azimuth, ".", color="tab:blue", ms=3)
    ax[0, 1].axhline(axial_mean(pol.azimuth), color="r")
    ax[0, 1].set(ylabel="Azimuth (deg)", ylim=(0, 360))
    ax[1, 0].plot(t, pol.rectilinearity, "-", color="tab:red", lw=0.8)
    ax[1, 0].axhline(np.mean(pol.rectilinearity), color="k")
    ax[1, 0].set(ylabel="Rectilinearity", ylim=(0, 1), xlabel="Time (min)")
    ax[1, 1].plot(t, pol.max_eigenvalue, "-", color="tab:green", lw=0.8)
    ax[1, 1].set(ylabel="Largest eigenvalue", xlabel="Time (min)", yscale="log")
    rec = pol.windows.record
    band = pol.windows.band
    btxt = f", {band[0]:g}-{band[1]:g} Hz" if band else ""
    fig.suptitle(f"Polarization: {rec.name}{btxt}")
    fig.tight_layout()
    return fig


def plot_map(table, value: str = "psd_iz", x: str = "longitude", y: str = "latitude",
             ax=None, contour: bool = True, levels: int = 12, cmap: str = "viridis",
             label_stations: bool = True):
    """Map one attribute across a survey from a :func:`lfpspy.batch` table.

    Stations are drawn as points coloured by ``value``; with ``contour=True``
    and at least four stations, a linear interpolation is contoured beneath.
    """
    df = table.dropna(subset=[x, y, value])
    if df.empty:
        raise ValueError(f"No rows with {x}, {y} and {value}")
    fig, ax = _axes(ax)
    xs, ys, vs = (df[c].to_numpy(float) for c in (x, y, value))
    if contour and len(df) >= 4:
        from scipy.interpolate import griddata

        gx, gy = np.meshgrid(
            np.linspace(xs.min(), xs.max(), 200), np.linspace(ys.min(), ys.max(), 200)
        )
        gz = griddata((xs, ys), vs, (gx, gy), method="linear")
        cs = ax.contourf(gx, gy, gz, levels=levels, cmap=cmap, alpha=0.85)
        fig.colorbar(cs, ax=ax, label=value)
        ax.scatter(xs, ys, c="k", s=12)
    else:
        sc = ax.scatter(xs, ys, c=vs, cmap=cmap, s=60, edgecolor="k")
        fig.colorbar(sc, ax=ax, label=value)
    if label_stations and "station" in df.columns:
        for xi, yi, name in zip(xs, ys, df["station"], strict=True):
            ax.annotate(str(name).split(".")[-1], (xi, yi), xytext=(3, 3),
                        textcoords="offset points", fontsize=7)
    ax.set_xlabel(x)
    ax.set_ylabel(y)
    ax.set_aspect("equal", adjustable="datalim")
    ax.set_title(value)
    return fig
