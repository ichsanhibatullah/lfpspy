"""Reading three-component recordings."""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import obspy

__all__ = ["Record", "read"]

log = logging.getLogger("lfpspy")

# Component codes accepted for each role, in order of preference.
_COMPONENT_CODES = {
    "Z": ("Z", "3"),
    "N": ("N", "1"),
    "E": ("E", "2"),
}

_UNITS = {"DISP": "m", "VEL": "m/s", "ACC": "m/s^2"}


@dataclass(frozen=True)
class Record:
    """A single-station, three-component recording.

    Attributes
    ----------
    z, n, e : numpy.ndarray
        Vertical, north and east traces as float64, all the same length.
    fs : float
        Sampling rate in Hz.
    starttime : obspy.UTCDateTime
        Time of the first sample.
    station, network : str
        Station and network codes from the file header.
    units : str
        ``"counts"`` when no instrument response was removed, otherwise
        ``"m"``, ``"m/s"`` or ``"m/s^2"``.
    coordinates : dict
        ``{"latitude", "longitude", "elevation"}`` when an inventory with
        coordinates was given, otherwise empty.
    """

    z: np.ndarray
    n: np.ndarray
    e: np.ndarray
    fs: float
    starttime: obspy.UTCDateTime
    station: str = ""
    network: str = ""
    units: str = "counts"
    coordinates: dict = field(default_factory=dict)

    @property
    def npts(self) -> int:
        return len(self.z)

    @property
    def duration(self) -> float:
        """Record length in seconds."""
        return self.npts / self.fs

    @property
    def name(self) -> str:
        return ".".join(p for p in (self.network, self.station) if p) or "unknown"


def _pick(stream: obspy.Stream, role: str) -> obspy.Trace:
    for code in _COMPONENT_CODES[role]:
        found = stream.select(component=code)
        if len(found) == 1:
            if code != role:
                log.warning("Using component '%s' as %s; check the sensor orientation.", code, role)
            return found[0]
        if len(found) > 1:
            raise ValueError(
                f"Found {len(found)} traces for component {code}. Merge gaps first "
                "(stream.merge(fill_value=0)) or pass a single-station stream."
            )
    codes = sorted({tr.stats.channel for tr in stream})
    raise ValueError(f"No {role} component found. Channels in the file: {codes}")


def read(
    source,
    inventory=None,
    output: str = "VEL",
    pre_filt=None,
    water_level: float = 60.0,
    merge_gaps: bool = True,
) -> Record:
    """Read a three-component recording and pick Z, N and E by channel code.

    Parameters
    ----------
    source : str, pathlib.Path or obspy.Stream
        Any file ObsPy can read (miniSEED, SAC, GCF, ...) or an existing stream.
        The stream must hold one station.
    inventory : obspy.Inventory, str or pathlib.Path, optional
        StationXML (or any format ``obspy.read_inventory`` reads). When given,
        the instrument response is removed so PSD values are in physical units
        and can be compared between stations with different sensors.
    output : {"VEL", "ACC", "DISP"}
        Physical quantity after response removal.
    pre_filt : tuple of 4 floats, optional
        Cosine taper corners passed to ``remove_response``.
    water_level : float
        Water level in dB for the deconvolution.
    merge_gaps : bool
        Merge split traces, filling gaps with zeros, before picking components.

    Returns
    -------
    Record
    """
    if isinstance(source, obspy.Stream):
        st = source.copy()
    else:
        st = obspy.read(str(source))

    if merge_gaps:
        st.merge(fill_value=0)

    stations = {(tr.stats.network, tr.stats.station) for tr in st}
    if len(stations) > 1:
        raise ValueError(f"Expected one station, found {sorted(stations)}. Split the stream first.")

    traces = {role: _pick(st, role) for role in ("Z", "N", "E")}
    rates = {tr.stats.sampling_rate for tr in traces.values()}
    if len(rates) != 1:
        raise ValueError(f"Components have different sampling rates: {sorted(rates)}")

    # Trim to the common time span so all three arrays line up sample by sample.
    t0 = max(tr.stats.starttime for tr in traces.values())
    t1 = min(tr.stats.endtime for tr in traces.values())
    if t1 <= t0:
        raise ValueError("The three components do not overlap in time.")
    sub = obspy.Stream([tr.copy() for tr in traces.values()]).trim(t0, t1, nearest_sample=False)

    units = "counts"
    coords: dict = {}
    if inventory is not None:
        if isinstance(inventory, (str, Path)):
            inventory = obspy.read_inventory(str(inventory))
        out = output.upper()
        if out not in _UNITS:
            raise ValueError(f"output must be one of {sorted(_UNITS)}")
        sub.remove_response(
            inventory=inventory, output=out, pre_filt=pre_filt, water_level=water_level
        )
        units = _UNITS[out]
        try:
            c = inventory.get_coordinates(sub[0].id, t0)
            coords = {k: c[k] for k in ("latitude", "longitude", "elevation")}
        except Exception:  # coordinates are optional
            coords = {}

    z, n, e = (np.asarray(tr.data, dtype=np.float64) for tr in sub)
    npts = min(len(z), len(n), len(e))
    first = sub[0].stats
    record = Record(
        z=z[:npts],
        n=n[:npts],
        e=e[:npts],
        fs=float(first.sampling_rate),
        starttime=t0,
        station=first.station,
        network=first.network,
        units=units,
        coordinates=coords,
    )
    log.info("Read %s: %.0f s at %g Hz, units %s", record.name, record.duration, record.fs, units)
    return record
