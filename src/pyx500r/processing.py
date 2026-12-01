"""Offline numerical routines corresponding to Clearcore2.RawXYProcessing.

These routines operate on finite arrays. Sparse profile spectra should be
framed with acquisition-aware step sizes before applying a point-based filter.
Savitzky–Golay derivatives are polynomial coefficients in sample-index units
(the reference does not multiply them by the derivative factorial).
"""

from functools import lru_cache
from math import exp, isfinite, pi, sqrt
from operator import index

import numpy as np
from numba import njit


def _values(values):
    result = np.asarray(values, dtype=np.float64)
    if result.ndim != 1 or not np.all(np.isfinite(result)):
        raise ValueError("Expected a finite one-dimensional array")
    return result


def _xy(x, y):
    x, y = _values(x), _values(y)
    if len(x) != len(y):
        raise ValueError("x and y must have equal lengths")
    return x, y


@njit(cache=True)
def _gaussian(y, weights):
    result = np.empty(len(y))
    for i in range(len(y)):
        value = weights[0] * y[i]
        for k in range(1, len(weights)):
            value += weights[k] * y[max(0, i - k)]
        for k in range(1, len(weights)):
            value += weights[k] * y[min(len(y) - 1, i + k)]
        result[i] = value
    return result


def gaussian_smooth(y, width_in_points, *, scale_profile=True):
    """Gaussian sigma in points, seven-sigma kernel and clamped endpoints."""
    y = _values(y)
    width = float(width_in_points)
    if not isfinite(width) or width < 0:
        raise ValueError("width_in_points must be finite and nonnegative")
    if width == 0:
        return y.copy()
    half = max(1, int(7 * width + 0.5))
    factor = 1 / sqrt(2 * pi) / width
    weights = [factor]
    total = factor
    for k in range(1, half + 1):
        weight = exp(-k * k / width / width * 0.5) * factor
        weights.append(weight)
        total += 2 * weight
    weights = np.asarray(weights)
    if scale_profile:
        weights /= total
    return _gaussian(y, weights)


@lru_cache(maxsize=256)
def _savgol_weights(left, right, derivative, degree):
    if derivative == 0 and degree == 2 and left + right == 2:
        degree = 1  # Reference's three-point smoothing special case.
    offsets = np.arange(-left, right + 1, dtype=np.float64)
    powers = np.vander(offsets, degree + 1, increasing=True)
    rhs = np.zeros(degree + 1)
    rhs[derivative] = 1
    return powers @ np.linalg.solve(powers.T @ powers, rhs)


def savitzky_golay(y, half_window, *, derivative=0, degree=2, allow_negatives=True):
    """Polynomial filter with asymmetric fits at the endpoints.

    ``derivative`` and ``degree`` correspond to the reference's ``order``
    and ``moment`` parameters. Short inputs are copied after validation.
    """
    y = _values(y)
    half, derivative, degree = index(half_window), index(derivative), index(degree)
    if (
        half < 0
        or derivative < 0
        or degree <= 0
        or derivative > degree
        or 2 * half < degree
    ):
        raise ValueError(
            "Require half_window >= 0, degree > 0, 0 <= derivative <= degree <= 2 * half_window"
        )
    size = 2 * half + 1
    if half == 0 or len(y) < size:
        return y.copy()
    result = np.empty(len(y))
    for i in range(len(y)):
        start = min(max(0, i - half), len(y) - size)
        weights = _savgol_weights(i - start, start + size - 1 - i, derivative, degree)
        result[i] = np.dot(y[start : start + size], weights)
    if not allow_negatives and not np.any(y < 0):
        np.maximum(result, 0, out=result)
    return result


def threshold_data(x, y, threshold):
    """Keep points strictly above the threshold, preserving axis order."""
    x, y = _xy(x, y)
    if not isfinite(threshold):
        raise ValueError("threshold must be finite")
    keep = y > threshold
    return x[keep], y[keep]


@njit(cache=True)
def _baseline(x, y, half, relative):
    result = np.zeros(len(y))
    if not len(y):
        return result
    minimum = np.min(y)
    left = right = 0
    for i in range(len(y)):
        if y[i] == minimum:
            continue
        width = half * abs(x[i]) if relative else half
        while left < len(x) - 1 and x[left] < x[i] - width:
            left += 1
        while right < len(x) and x[right] < x[i] + width:
            right += 1
        right -= 1
        lo, hi = left, i
        for j in range(left, i + 1):
            if y[j] < y[lo]:
                lo = j
        for j in range(i, right + 1):
            if y[j] < y[hi]:
                hi = j
        if x[lo] != x[hi]:
            slope = (y[hi] - y[lo]) / (x[hi] - x[lo])
            intercept = y[lo] - slope * x[lo]
            result[i] = y[i] - (slope * x[i] + intercept)
    return result


def baseline_subtract(x, y, half_window, *, relative_window=False):
    """Subtract the line joining left/right window minima at each point.

    Windows include their lower boundary and exclude their upper boundary.
    Relative windows use ``half_window * abs(x[i])``.
    """
    x, y = _xy(x, y)
    half = float(half_window)
    if not isfinite(half) or half < 0 or np.any(np.diff(x) < 0):
        raise ValueError("Require a finite nonnegative half_window and sorted x")
    return _baseline(x, y, half, relative_window)
