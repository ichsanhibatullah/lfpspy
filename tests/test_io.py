import numpy as np
import obspy
import pytest

import lfpspy as lf
from conftest import make_stream


def test_components_picked_by_code_not_order():
    a = lf.read(make_stream(order=("Z", "N", "E")))
    b = lf.read(make_stream(order=("E", "Z", "N")))
    np.testing.assert_array_equal(a.z, b.z)
    np.testing.assert_array_equal(a.e, b.e)


def test_numeric_orientation_codes():
    st = make_stream()
    for tr, code in zip(st, "312", strict=True):
        tr.stats.channel = f"HH{code}"
    rec = lf.read(st)
    np.testing.assert_array_equal(rec.z, make_stream()[0].data)


def test_missing_component_raises():
    st = make_stream()
    st.remove(st.select(component="E")[0])
    with pytest.raises(ValueError, match="No E component"):
        lf.read(st)


def test_two_stations_rejected():
    st = make_stream() + make_stream(station="OTHER")
    with pytest.raises(ValueError, match="one station"):
        lf.read(st)


def test_record_metadata(stream):
    rec = lf.read(stream)
    assert rec.fs == 100.0
    assert rec.name == "XX.SYN"
    assert rec.units == "counts"
    assert rec.duration == pytest.approx(1200.0, abs=0.02)


def test_components_trimmed_to_common_span():
    st = make_stream()
    st[1].trim(st[1].stats.starttime + 10)
    rec = lf.read(st)
    assert len(rec.z) == len(rec.n) == len(rec.e)
    assert rec.starttime == st[1].stats.starttime


def test_read_file_roundtrip(tmp_path, stream):
    p = tmp_path / "s.mseed"
    stream.write(str(p), format="MSEED")
    rec = lf.read(p)
    assert rec.npts == stream[0].stats.npts
    assert isinstance(rec.starttime, obspy.UTCDateTime)
