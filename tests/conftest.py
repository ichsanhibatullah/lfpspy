from pathlib import Path

import matplotlib
import numpy as np
import obspy
import pytest

matplotlib.use("Agg")

EXAMPLE = Path(__file__).resolve().parents[1] / "data" / "example_data.mseed"


def make_stream(
    duration=1200.0,
    fs=100.0,
    f0=2.5,
    gain=4.0,
    amplitude=1.0,
    seed=0,
    order=("Z", "N", "E"),
    station="SYN",
):
    """White noise on all components plus a narrow-band bump at f0 on Z only.

    The V/H ratio therefore peaks near f0 with an amplitude of roughly ``gain``.
    """
    from scipy.signal import butter, sosfiltfilt

    rng = np.random.default_rng(seed)
    n = int(duration * fs)
    data = {c: rng.standard_normal(n) for c in "ZNE"}
    sos = butter(2, [f0 * 0.85, f0 * 1.15], btype="bandpass", fs=fs, output="sos")
    bump = sosfiltfilt(sos, rng.standard_normal(n))
    bump *= gain * 3 / bump.std()
    data["Z"] = data["Z"] + bump
    traces = []
    for c in order:
        tr = obspy.Trace(data=(amplitude * data[c]).astype(np.float64))
        tr.stats.sampling_rate = fs
        tr.stats.channel = f"HH{c}"
        tr.stats.station = station
        tr.stats.network = "XX"
        tr.stats.starttime = obspy.UTCDateTime(2024, 1, 1)
        traces.append(tr)
    return obspy.Stream(traces)


@pytest.fixture
def stream():
    return make_stream()


@pytest.fixture
def example_path():
    if not EXAMPLE.exists():
        pytest.skip("example data not available")
    return EXAMPLE
