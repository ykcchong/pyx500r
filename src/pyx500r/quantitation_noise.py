"""QuantLibrary noise calculations and default noise-region selection.

The older quantitation relative-noise algorithm is distinct from NumericalCore's
four-MAD estimator. Blank-sample selection belongs to the batch workflow.
"""

from math import isfinite, sqrt
from operator import index

import numpy as np

from .processing import _xy, gaussian_smooth


def _closest(x, value):
    right = min(len(x) - 1, int(np.searchsorted(x, value)))
    left = max(0, right - 1)
    return left if abs(x[left] - value) < abs(x[right] - value) else right


def default_noise_regions(peak, algorithm, expected_rt):
    """Return source-equivalent regions as (start, end) pairs, clamping starts."""
    algorithm = index(algorithm)
    if algorithm == 0:
        return ()
    if algorithm in (1, 2):
        factor = 20 if algorithm == 1 else 5
        width = factor * (peak.half_height_end_rt - peak.half_height_start_rt) / 2
        return (
            (max(0, peak.start_rt - width), peak.start_rt),
            (max(0, peak.end_rt), peak.end_rt + width),
        )
    if algorithm in (3, 4):
        factor = 20 if algorithm == 3 else 5
        width = factor * (peak.half_height_end_rt - peak.half_height_start_rt) / 2
        return ((max(0, expected_rt - width), expected_rt + width),)
    if algorithm in (5, 6):
        return ((max(0, peak.start_rt - 0.5), peak.start_rt),)
    raise ValueError("Unknown quantitation noise algorithm")


def quantitation_noise(
    times,
    intensities,
    peak,
    *,
    algorithm=0,
    noise_fraction=0.4,
    noise_regions=None,
    smoothing_width=0,
    scale_profile=True,
    counts_conversion_factor=None,
):
    """Calculate noise for a selected peak, using QuantLibrary's array path.

    Algorithms: 0 relative noise; 1/2 EP/USP (detrended half-range); 3/4 blank
    region range; 5 sample standard deviation; 6 peak-to-peak range. Nonrelative
    algorithms require explicit regions. The caller supplies the appropriate
    trace for blank modes; this function does not select a blank sample.

    A positive counts_conversion_factor enables the original one-count floor,
    adjusted for smoothing. Without acquisition metadata, it follows the vendor
    raw-array path, whose counts factor is unknown. -1 means unavailable noise.
    """
    x, y = _xy(times, intensities)
    algorithm = index(algorithm)
    if algorithm not in range(7) or not 0 <= noise_fraction <= 1:
        raise ValueError("Invalid noise algorithm or fraction")
    if np.any(np.diff(x) <= 0):
        raise ValueError("Chromatogram times must be strictly increasing")
    if not isfinite(smoothing_width) or smoothing_width < 0:
        raise ValueError("Smoothing width must be finite and nonnegative")
    if counts_conversion_factor is not None and (
        not isfinite(counts_conversion_factor) or counts_conversion_factor <= 0
    ):
        raise ValueError("counts_conversion_factor must be finite and positive")
    if not len(x):
        return -1.0
    if algorithm == 0:
        if peak.noise > 0:
            return peak.noise
        smooth = gaussian_smooth(y, 2, scale_profile=scale_profile)
        left, right = _closest(x, peak.start_rt), _closest(x, peak.end_rt)
        middle, width = (left + right) // 2, (right - left + 1) * 10
        start, stop = max(0, middle - width // 2), min(len(y) - 1, middle + width // 2)
        ratios = [
            (float(smooth[i]) - float(y[i])) / sqrt(smooth[i])
            for i in range(start, stop + 1)
            if smooth[i] > 0
        ]
        for iteration in range(2):
            if len(ratios) <= 1:
                return -1.0
            total, squares = sum(ratios), sum(v * v for v in ratios)
            average = total / len(ratios)
            variance = (squares - total * total / len(ratios)) / (len(ratios) - 1)
            deviation = sqrt(max(0, variance))
            if iteration == 0:
                ratios = [v for v in ratios if abs(v - average) <= 2 * deviation]
        ordered = np.sort(y)
        fraction = noise_fraction
        baseline = ordered[min(len(y) - 1, int(fraction * len(y)))]
        for _ in range(3):
            if abs(baseline) >= 1e-8:
                break
            fraction = (fraction + 1) / 2
            baseline = ordered[min(len(y) - 1, int(fraction * len(y)))]
        if baseline < 0:
            raise ValueError("Relative noise requires a nonnegative baseline")
        noise = deviation * sqrt(baseline)
    else:
        if noise_regions is None:
            raise ValueError("Explicit noise_regions are required")
        values = []
        for start, end in noise_regions:
            if not isfinite(start) or not isfinite(end):
                raise ValueError("Noise regions must be finite")
            start = max(0, start)
            if start == 0 and end == 0:
                continue
            left, right = _closest(x, start), _closest(x, end)
            baseline = None
            if algorithm in (1, 2):
                from .quantitation import fit_calibration

                subset = (x >= start) & (x <= end)
                baseline = fit_calibration(x[subset], y[subset])
                if not baseline.is_valid:
                    continue
            for i in range(left, right + 1):
                values.append(float(y[i]) - (baseline.predict(x[i]) if baseline else 0))
        if algorithm == 5:
            noise = (
                float(np.std(values, ddof=1))
                if len(values) > 1
                else (float("nan") if values else 0)
            )
        else:
            noise = max(values) - min(values) if values else 0
            if algorithm in (1, 2):
                noise /= 2
    if algorithm == 0 or noise == 0:
        if counts_conversion_factor is not None:
            factor = counts_conversion_factor
            if smoothing_width > 0:
                impulse = gaussian_smooth(
                    [0, 1, 0], smoothing_width, scale_profile=scale_profile
                )
                factor /= impulse[1]
            noise = max(noise, 1 / factor)
        if noise <= 0:
            noise = -1.0
    return float(noise)
