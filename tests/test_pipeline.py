import matplotlib.pyplot as plt
import pytest

import lfpspy as lf
from conftest import make_stream


def test_process_synthetic(stream):
    res = lf.process(stream, window_length=60)
    a = res.attributes
    assert a.f0_vh_hz == pytest.approx(2.5, rel=0.08)
    assert a.f0_psd_hz == pytest.approx(2.5, rel=0.08)
    assert a.n_accepted_vh <= a.n_windows
    row = res.summary()
    assert {"vh_integral", "psd_iz", "azimuth_circular_variance"} <= set(row)


def test_settings_override_and_no_reject(stream):
    res = lf.process(stream, settings=lf.Settings(window_length=30), reject=False,
                     polarization=False)
    assert res.ratio.windows.length == 30
    assert res.vh_report is None and res.polarization is None
    assert res.ratio.accepted.all()


def test_mixed_statistics_rejected(stream):
    win = lf.window(lf.read(stream))
    with pytest.raises(ValueError, match="statistic"):
        lf.lfps_attributes(lf.spectral_ratio(win, statistic="median"), lf.psd(win))


def test_plots_return_figures(stream):
    res = lf.process(stream)
    for fig in (res.plot(), res.plot_polarization(), lf.plot_spectra(res.psd, (1, 4))):
        assert isinstance(fig, plt.Figure)
        plt.close(fig)


def test_batch_reports_failures(tmp_path):
    for i in range(3):
        make_stream(seed=i, station=f"S{i}").write(str(tmp_path / f"s{i}.mseed"), format="MSEED")
    (tmp_path / "broken.mseed").write_bytes(b"not seismic data")
    df = lf.batch(tmp_path, figures=tmp_path / "figs", polarization=False)
    assert len(df) == 4
    assert (df["error"] == "").sum() == 3
    assert df.loc[df["error"] != "", "source"].str.endswith("broken.mseed").all()
    assert len(list((tmp_path / "figs").glob("*.png"))) == 3


def test_plot_map():
    import pandas as pd

    df = pd.DataFrame({"station": list("ABCDE"), "longitude": [0, 1, 0, 1, 0.5],
                       "latitude": [0, 0, 1, 1, 0.5], "psd_iz": [1, 2, 3, 4, 5]})
    fig = lf.plot_map(df)
    assert isinstance(fig, plt.Figure)
    plt.close(fig)


def test_cli(tmp_path):
    from lfpspy.cli import main

    make_stream().write(str(tmp_path / "a.mseed"), format="MSEED")
    out = tmp_path / "r.csv"
    assert main([str(tmp_path / "a.mseed"), "--out", str(out), "--window", "30"]) == 0
    assert out.exists()


def test_station_38_regression(example_path):
    res = lf.process(example_path, n_vh=1.8)
    a = res.attributes
    assert a.station == "MJ.38"
    assert a.n_windows == 719
    assert a.f0_vh_hz == pytest.approx(2.50, rel=0.01)
    assert a.vh_integral == pytest.approx(8.99, rel=0.02)
    assert a.f0_psd_hz == pytest.approx(2.59, rel=0.01)
    assert a.psd_iz == pytest.approx(1.016e6, rel=0.02)


def test_station_38_psd_iz_robust_to_spike(example_path):
    import obspy

    st = obspy.read(str(example_path))
    base = lf.process(st, polarization=False).attributes.psd_iz
    z = st.select(component="Z")[0]
    z.data = z.data.astype(float)
    z.data[100_000] += 50 * abs(z.data).max()
    spiked = lf.process(st, polarization=False).attributes.psd_iz
    # v1 dropped by ~740x here; now one spike in one window barely matters.
    assert spiked == pytest.approx(base, rel=0.05)
