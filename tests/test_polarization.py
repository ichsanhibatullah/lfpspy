import numpy as np
import obspy
import pytest

import lfpspy as lf


def _linear_stream(azimuth, dip, noise=0.01, seed=1):
    rng = np.random.default_rng(seed)
    fs, n = 100.0, 60_000
    s = rng.standard_normal(n)
    a, d = np.deg2rad(azimuth), np.deg2rad(dip)
    comp = {
        "E": s * np.cos(d) * np.sin(a),
        "N": s * np.cos(d) * np.cos(a),
        "Z": s * np.sin(d),
    }
    traces = []
    for c, x in comp.items():
        tr = obspy.Trace(x + noise * rng.standard_normal(n))
        tr.stats.sampling_rate = fs
        tr.stats.channel = f"HH{c}"
        tr.stats.station = "POL"
        traces.append(tr)
    return obspy.Stream(traces)


@pytest.mark.parametrize("az,dip", [(30, 20), (120, 60), (300, 5)])
def test_recovers_direction(az, dip):
    win = lf.window(lf.read(_linear_stream(az, dip)), length=30, band=(1, 4))
    pol = lf.polarization(win)
    assert np.median(pol.dip) == pytest.approx(dip, abs=1)
    # Axial: 300 deg and 120 deg are the same line.
    assert lf.axial_mean(pol.azimuth) == pytest.approx(az % 180, abs=1)
    assert pol.rectilinearity.mean() > 0.95


def test_axial_statistics():
    assert lf.axial_variance([1, 359, 181, 179]) == pytest.approx(0, abs=1e-3)
    assert lf.axial_mean([1, 359, 181, 179]) == pytest.approx(0, abs=1e-6) or \
        lf.axial_mean([1, 359, 181, 179]) == pytest.approx(180, abs=1e-6)
    assert lf.axial_variance(np.arange(0, 180, 1.0)) == pytest.approx(1, abs=1e-3)


def test_time_axis_in_minutes():
    win = lf.window(lf.read(_linear_stream(0, 45)), length=45, overlap=0)
    pol = lf.polarization(win)
    assert pol.minutes[0] == pytest.approx(0.375)
    assert pol.minutes[1] - pol.minutes[0] == pytest.approx(0.75)
    assert len(pol.to_dataframe()) == win.n_windows
