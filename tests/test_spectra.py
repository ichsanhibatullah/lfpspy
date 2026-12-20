import numpy as np
import pytest

import lfpspy as lf
from conftest import make_stream


@pytest.fixture
def win(stream):
    return lf.window(lf.read(stream), length=60, overlap=0.5, band=(0.5, 10))


@pytest.mark.parametrize("length", [60, 50, 45, 40.96, 33.3])
def test_any_window_length_works(stream, length):
    win = lf.window(lf.read(stream), length=length, band=(0.5, 10))
    sr = lf.spectral_ratio(win)
    assert lf.vh_integral(sr, (1, 6)) > 0


def test_window_count(stream):
    rec = lf.read(stream)
    win = lf.window(rec, length=60, overlap=0.5)
    assert win.n_samples == 6000
    assert win.n_windows == (rec.npts - 6000) // 3000 + 1
    assert lf.window(rec, length=60, overlap=0).n_windows == rec.npts // 6000


def test_filter_needs_valid_band(stream):
    with pytest.raises(ValueError, match="Nyquist"):
        lf.window(lf.read(stream), band=(1, 60))


def test_vh_peak_at_injected_frequency(win):
    sr = lf.spectral_ratio(win)
    f, a = sr.peak((1, 6))
    assert f == pytest.approx(2.5, rel=0.08)
    assert a > 2


def test_hv_is_inverse_of_vh(win):
    vh = lf.spectral_ratio(win, kind="vh")
    hv = lf.spectral_ratio(win, kind="hv")
    np.testing.assert_allclose(vh.curves * hv.curves, 1.0, rtol=1e-10)


def test_vh_independent_of_amplitude():
    a = lf.spectral_ratio(lf.window(lf.read(make_stream(amplitude=1.0))))
    b = lf.spectral_ratio(lf.window(lf.read(make_stream(amplitude=1000.0))))
    np.testing.assert_allclose(a.curves, b.curves, rtol=1e-8)


def test_psd_iz_scales_with_amplitude_squared():
    a = lf.psd(lf.window(lf.read(make_stream(amplitude=1.0))))
    b = lf.psd(lf.window(lf.read(make_stream(amplitude=3.0))))
    assert lf.psd_iz(b, (1, 4)) / lf.psd_iz(a, (1, 4)) == pytest.approx(9.0, rel=1e-8)


def test_psd_integral_equals_variance():
    # Parseval: unit-variance white noise, no filter, no smoothing.
    rec = lf.read(make_stream(gain=0.0))
    win = lf.window(rec, length=60, band=None)
    f = np.fft.rfftfreq(win.n_samples, 1 / win.fs)[1:]
    p = lf.psd(win, component="N", smoothing=None, frequencies=f, statistic="mean")
    total = lf.psd_iz(p, (f[0], f[-1]))
    assert total == pytest.approx(1.0, rel=0.03)


def test_psd_units(win):
    assert lf.psd(win).units == "counts^2/Hz"


def test_same_statistic_before_and_after(win):
    sr = lf.spectral_ratio(win, statistic="median")
    half = sr.with_accepted(np.arange(sr.n_windows) % 2 == 0)
    np.testing.assert_allclose(half.curve(), np.median(sr.curves[::2], axis=0))


def test_band_integral_edges_interpolated(win):
    sr = lf.spectral_ratio(win)
    # Shifting a band edge by a tiny amount changes the area by a tiny amount.
    a = sr.band_integral((1.0, 6.0), baseline=1)
    b = sr.band_integral((1.0001, 6.0), baseline=1)
    assert abs(a - b) < 1e-3


def test_band_outside_grid_raises(win):
    with pytest.raises(ValueError, match="outside"):
        lf.spectral_ratio(win).band_integral((0.1, 6))


def test_konno_ohmachi_preserves_flat_spectrum():
    f = np.linspace(0, 50, 3001)
    centers = np.geomspace(0.5, 20, 50)
    out = lf.konno_ohmachi(f, np.ones((2, f.size)), centers)
    np.testing.assert_allclose(out, 1.0)


def test_statistics_validated(win):
    with pytest.raises(ValueError):
        lf.spectral_ratio(win, statistic="mode")
