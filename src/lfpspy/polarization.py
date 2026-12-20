"""Polarization analysis from the covariance matrix of each window."""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .windowing import Windows

__all__ = ["PolarizationResult", "polarization", "axial_mean", "axial_variance"]


def axial_mean(azimuth_deg: np.ndarray) -> float:
    """Mean of axial directions (where 10 and 190 degrees are the same), in [0, 180)."""
    a = np.deg2rad(2 * np.asarray(azimuth_deg))
    m = np.arctan2(np.sin(a).mean(), np.cos(a).mean())
    return float(np.rad2deg(m) / 2 % 180)


def axial_variance(azimuth_deg: np.ndarray) -> float:
    """Circular variance of axial directions: 0 = all aligned, 1 = uniformly spread."""
    a = np.deg2rad(2 * np.asarray(azimuth_deg))
    r = np.hypot(np.sin(a).mean(), np.cos(a).mean())
    return float(1 - r)


@dataclass(frozen=True)
class PolarizationResult:
    """Per-window polarization attributes.

    Attributes
    ----------
    starts : numpy.ndarray
        Window start in seconds after the record start.
    azimuth : numpy.ndarray
        Azimuth of the main polarization direction, degrees clockwise from
        north. Axial: 10 and 190 degrees describe the same direction.
    dip : numpy.ndarray
        Angle of the main direction above the horizontal, degrees (0-90).
    rectilinearity : numpy.ndarray
        ``1 - sqrt(l2 / l1)`` (Montalbetti and Kanasewich, 1970).
    planarity : numpy.ndarray
        ``1 - 2 l3 / (l1 + l2)`` (Jurkevics, 1988).
    max_eigenvalue : numpy.ndarray
        Largest eigenvalue of the covariance matrix (signal energy).
    """

    starts: np.ndarray
    azimuth: np.ndarray
    dip: np.ndarray
    rectilinearity: np.ndarray
    planarity: np.ndarray
    max_eigenvalue: np.ndarray
    windows: Windows = field(repr=False)

    @property
    def minutes(self) -> np.ndarray:
        """Window centre time in minutes after the record start."""
        return (self.starts + self.windows.length / 2) / 60

    def summary(self) -> dict:
        """Station-level summary used in batch tables."""
        return {
            "azimuth_mean_deg": axial_mean(self.azimuth),
            "azimuth_circular_variance": axial_variance(self.azimuth),
            "dip_mean_deg": float(np.mean(self.dip)),
            "rectilinearity_mean": float(np.mean(self.rectilinearity)),
            "planarity_mean": float(np.mean(self.planarity)),
            "max_eigenvalue_mean": float(np.mean(self.max_eigenvalue)),
        }

    def to_dataframe(self):
        import pandas as pd

        return pd.DataFrame(
            {
                "start_s": self.starts,
                "azimuth_deg": self.azimuth,
                "dip_deg": self.dip,
                "rectilinearity": self.rectilinearity,
                "planarity": self.planarity,
                "max_eigenvalue": self.max_eigenvalue,
            }
        )


def polarization(windows: Windows) -> PolarizationResult:
    """Polarization attributes for every window.

    Filter the record to the band of interest when windowing, for example
    ``lf.window(rec, length=30, band=(1, 4))``.
    """
    x = np.stack([windows.e, windows.n, windows.z], axis=1)  # (w, 3, s): E, N, Z
    x = x - x.mean(axis=2, keepdims=True)
    cov = x @ x.transpose(0, 2, 1) / (x.shape[2] - 1)
    vals, vecs = np.linalg.eigh(cov)  # ascending
    l1, l2, l3 = vals[:, 2], vals[:, 1], vals[:, 0]
    v = vecs[:, :, 2]  # main eigenvector, components E, N, Z
    v = np.where(v[:, 2:3] < 0, -v, v)  # sign is arbitrary: point it upward

    with np.errstate(divide="ignore", invalid="ignore"):
        rect = 1 - np.sqrt(np.clip(l2, 0, None) / l1)
        plan = 1 - 2 * l3 / (l1 + l2)
    azimuth = np.rad2deg(np.arctan2(v[:, 0], v[:, 1])) % 360
    dip = np.rad2deg(np.arctan2(v[:, 2], np.hypot(v[:, 0], v[:, 1])))
    return PolarizationResult(
        starts=windows.starts,
        azimuth=azimuth,
        dip=dip,
        rectilinearity=rect,
        planarity=plan,
        max_eigenvalue=l1,
        windows=windows,
    )
