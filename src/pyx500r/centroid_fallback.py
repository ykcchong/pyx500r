"""Pure-Python fallback centroiding and spectrum processing for SCIEX WIFF2 data.

This module has **no numba dependency**. It provides a pure-Python + NumPy
implementation of the centroiding algorithm that is shared with the
numba-accelerated fast path but 5-10× slower.

Public API
----------
* ``centroid_spectrum`` — convert profile to centroid format
* ``add_framing_zeros`` — insert zero-intensity boundary points
* ``moving_average_smooth`` — simple moving-average filter
* ``Peak`` — dataclass for a single centroided peak
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import pairwise

import numpy as np

# --------------------------------------------------------------------------- #
# Data structures
# --------------------------------------------------------------------------- #


@dataclass
class Peak:
    """A single centroided peak.

    Attributes mirror ``Clearcore2.RawXYProcessing.PeakClass``.
    """

    x_value: float  # centroid m/z
    area: float
    height: float
    apex_x: float
    apex_y: float
    start_x: float
    start_y: float
    end_x: float
    end_y: float
    start_x_half_height: float = 0.0
    end_x_half_height: float = 0.0
    noise: float = 0.0


# --------------------------------------------------------------------------- #
# Moving average smooth (MovingAverageSmooth)
# --------------------------------------------------------------------------- #


def moving_average_smooth(y, half_window: int):
    """Simple moving-average smoothing.

    Parameters
    ----------
    y: intensity values (list or 1-D array).
    half_window: radius of the smoothing window (total width = 2*half_window+1).

    Returns
    -------
    Smoothed intensity values, same type and length as input.
    """
    arr = np.asarray(y, dtype=np.float64)
    n = arr.size
    if n == 0 or half_window == 0:
        result = arr.copy()
        return result.tolist() if isinstance(y, list) else result

    window = 2 * half_window + 1
    if n < window:
        result = arr.copy()
        return result.tolist() if isinstance(y, list) else result

    out = np.empty(n, dtype=np.float64)

    for j in range(half_window + 1):
        s = 0.0
        for k in range(j - half_window, j + half_window + 1):
            idx = max(k, 0)
            s += arr[idx]
        out[j] = s / window

    for j in range(half_window + 1, n - half_window):
        s = 0.0
        for k in range(j - half_window, j + half_window + 1):
            s += arr[k]
        out[j] = s / window

    for j in range(n - half_window, n):
        s = 0.0
        for k in range(j - half_window, j + half_window + 1):
            idx = n - 1 if k >= n else k
            s += arr[idx]
        out[j] = s / window

    return out.tolist() if isinstance(y, list) else out


# --------------------------------------------------------------------------- #
# Add zeros (AddZeros)
# --------------------------------------------------------------------------- #


def add_framing_zeros(
    mz,
    intensities,
    step_size_fn,
    half_insert=1,
    insert_before_first=True,
    insert_after_last=True,
):
    """Insert framing zeros using an explicit sampling-step provider."""
    if half_insert < 1:
        raise ValueError("half_insert must be positive")
    if len(mz) != len(intensities):
        raise ValueError("m/z and intensity lengths differ")
    if not len(mz):
        return [], []
    if any(b <= a for a, b in pairwise(mz)):
        raise ValueError("m/z values must be strictly increasing")
    if half_insert == 1:
        # Use the same cached-step walk as the original AddOneMissingZero.
        x, y = [], []
        step = step_size_fn(mz[0])
        if insert_before_first:
            x.append(mz[0] - step)
            y.append(0.0)
        current = previous = mz[0]
        refresh = current - 1.0
        for i in range(len(mz) - 1):
            if current >= refresh:
                step = step_size_fn(current)
                refresh = current + step
            if current - step > previous + step / 2:
                x.append(current - step)
                y.append(0.0)
            x.append(current)
            y.append(intensities[i])
            previous, current = current, mz[i + 1]
            if current - step > previous + step / 2:
                previous += step
                x.append(previous)
                y.append(0.0)
        step = step_size_fn(current)
        if current - step > previous + step / 2:
            x.append(current - step)
            y.append(0.0)
        x.append(current)
        y.append(intensities[-1])
        if insert_after_last:
            x.append(current + step_size_fn(current))
            y.append(0.0)
        return x, y
    x, y = [], []
    for i, original in enumerate(mz):
        if i or insert_before_first:
            previous = x[-1] if x else 0.0
            position, step, inserted = original, step_size_fn(original), 0
            for _ in range(half_insert):
                position -= step
                step = step_size_fn(position)
                if x and position < previous + step / 2:
                    position += step
                    break
                inserted += 1
            for _ in range(inserted):
                x.append(position)
                y.append(0.0)
                position += step_size_fn(position)
        x.append(original)
        y.append(intensities[i])
        if i < len(mz) - 1 or insert_after_last:
            position, step = original, step_size_fn(original)
            for _ in range(half_insert):
                position += step
                step = step_size_fn(position)
                if i < len(mz) - 1 and position > mz[i + 1] - step / 2:
                    break
                x.append(position)
                y.append(0.0)
    return x, y


def centroid_spectrum(
    mz,
    intensities,
    centroid_percentage=50.0,
    allow_non_zero_baseline=False,
    return_arrays=False,
    *,
    method="sciex",
    intensity_mode="height",
    step_size=None,
    calibration=None,
    number_of_time_bins_to_sum=1,
    noise_level=0.0,
):
    """SCIEX-derived centroiding using the shared, uncompiled reference kernel."""
    from ._centroid_api import run
    from ._centroid_core import sciex_kernel

    return run(
        sciex_kernel,
        mz,
        intensities,
        centroid_percentage,
        allow_non_zero_baseline,
        return_arrays,
        method=method,
        intensity_mode=intensity_mode,
        step_size=step_size,
        calibration=calibration,
        number_of_time_bins_to_sum=number_of_time_bins_to_sum,
        noise_level=noise_level,
    )
