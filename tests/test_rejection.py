import numpy as np
import pytest

import lfpspy as lf
from conftest import make_stream


def _with_outliers():
    """Spectral ratio with 4 windows whose peak is forced to 5 Hz."""
    sr = lf.spectral_ratio(lf.window(lf.read(make_stream(duration=1800)), length=60))
    curves = sr.curves.copy()
    bad = np.arange(4)
    bump = 2 * curves.max() * np.exp(-0.5 * ((np.log(sr.frequency) - np.log(5.0)) / 0.05) ** 2)
    curves[bad] += bump
    from dataclasses import replace

    return replace(sr, curves=curves), bad


def test_peak_frequency_rejection_removes_outliers():
    sr, bad = _with_outliers()
    clean, rep = lf.reject_windows(sr, n=2.0, band=(1, 6))
    assert not clean.accepted[bad].any()
    assert rep.converged
    assert rep.n_rejected >= len(bad)
    assert clean.peak((1, 6))[0] == pytest.approx(2.5, rel=0.08)
    assert rep.spread_after < rep.spread_before


def test_rejection_does_not_modify_input():
    sr, _ = _with_outliers()
    lf.reject_windows(sr, n=2.0, band=(1, 6))
    assert sr.accepted.all()


def test_normal_distribution_option():
    sr, bad = _with_outliers()
    clean, rep = lf.reject_windows(sr, n=2.0, distribution="normal", band=(1, 6))
    assert rep.distribution == "normal"
    assert not clean.accepted[bad].any()


def test_band_power_rejection_removes_energy_bursts():
    win = lf.window(lf.read(make_stream(duration=1800)), length=60)
    p = lf.psd(win)
    from dataclasses import replace

    curves = p.curves.copy()
    curves[:5] *= 1000  # loud transient in 5 windows
    p = replace(p, curves=curves)
    clean, rep = lf.reject_windows(p, method="band-power", band=(1, 4), n=3.0)
    assert not clean.accepted[:5].any()
    assert clean.accepted[5:].mean() > 0.95


def test_band_power_needs_band():
    p = lf.psd(lf.window(lf.read(make_stream())))
    with pytest.raises(ValueError, match="band"):
        lf.reject_windows(p, method="band-power")


def test_unknown_method():
    p = lf.psd(lf.window(lf.read(make_stream())))
    with pytest.raises(ValueError):
        lf.reject_windows(p, method="magic")
