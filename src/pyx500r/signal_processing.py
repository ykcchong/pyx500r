"""Recovered SCIEX signal smoothing, relative-noise and denoising routines.

Counts-based denoising is distinct from Gaussian smoothing and spectral
centroiding. Functions return new arrays and never mutate caller data.
"""

from math import isfinite, sqrt
from operator import index

import numpy as np
from numba import njit

from .processing import _values


def _padding(y, window):
    def endpoint(a, b, c, d):
        a, b = max(0, min(len(y) - 1, a)), max(0, min(len(y) - 1, b))
        c, d = max(0, min(len(y) - 1, c)), max(0, min(len(y) - 1, d))
        return min(sum(y[a : b + 1]) / (b - a + 1), max(y[c : d + 1]))

    return endpoint(0, window - 1, 0, 2), endpoint(
        len(y) - window, len(y) - 1, len(y) - 3, len(y) - 1
    )


def signal_moving_average(
    intensities, window, *, weights=None, suppress_negatives=False
):
    """NumericalCore/SignalFinder mean filter with reference endpoint padding.

    Nonzero unweighted windows are at least three points and rounded up to odd.
    Padding is the smaller of the endpoint-window mean and endpoint-three max.
    Optional weights are normalized by their sum; they require an exact window.
    """
    y = _values(intensities)
    window = index(window)
    if window < 0:
        raise ValueError("window must be nonnegative")
    if weights is not None:
        weights = _values(weights)
        if len(weights) != window or window == 0 or sum(weights) == 0:
            raise ValueError(
                "Weights must match a positive window and have a nonzero sum"
            )
    if not len(y) or (window == 0 and weights is None):
        result = y.copy()
    else:
        if weights is None:
            window = max(3, window)
            window += window % 2 == 0
        half = window // 2
        left, right = _padding(y, window)
        padded = np.r_[np.full(half, left), y, np.full(half, right)]
        result = np.empty(len(y))
        if weights is None:
            total = sum(padded[:window])
            previous = padded[0]
            result[0] = total / window
            for i in range(1, len(y)):
                total -= previous
                previous = padded[i]
                total += padded[i + window - 1]
                result[i] = total / window
        else:
            total = sum(weights)
            for i in range(len(y)):
                result[i] = sum(padded[i : i + window] * weights) / total
    if suppress_negatives:
        np.maximum(result, 0, out=result)
    return result


def _sample_sd(values):
    if len(values) <= 2:
        return 0.0
    mean = sum(values) / len(values)
    return sqrt(sum((v - mean) ** 2 for v in values) / (len(values) - 1))


def relative_noise(intensities, peak_width_points):
    """NumericalCore background relative noise, including four-MAD rejection.

    Uses the peak-width-derived smoothing window and the reference's special
    three-point weights for narrow peaks. Values are intensities in counts.
    """
    y = _values(intensities)
    width = index(peak_width_points)
    if width < 0 or np.any(y < 0):
        raise ValueError("Require nonnegative counts and peak width")
    window = width // 2
    weights = None
    if window < 3:
        window = 3
        weights = [width / 6, 1, width / 6]
    if window % 2 == 0:
        window += 1
    smooth = signal_moving_average(y, window, weights=weights)
    noise = smooth - y
    keep = np.abs(noise) > 0.001
    denominator = np.sqrt(smooth[keep])
    ratios = np.divide(
        noise[keep], denominator, out=np.zeros(sum(keep)), where=denominator != 0
    )
    nonzero = ratios[ratios != 0]
    threshold = 4 * float(np.median(np.abs(nonzero))) if len(nonzero) else 0.0
    with np.errstate(divide="ignore", invalid="ignore"):
        subset = np.abs(noise[keep]) / denominator < threshold
    if np.any(subset):
        selected = ratios[subset]
        return _sample_sd(selected[selected != 0])
    return threshold


def denoise_signal(
    intensities,
    smoothing_window,
    relative_noise_value,
    *,
    both_directions=True,
    keep_zeros=False,
):
    """SignalProcessing's original Poisson-scaled spike replacement.

    The preliminary mean-filter window is capped at 15. Both directions also
    replace low excursions; keep_zeros preserves missing/zero-count samples.
    """
    y = _values(intensities).copy()
    window = index(smoothing_window)
    noise = float(relative_noise_value)
    if window < 0 or not isfinite(noise) or noise < 0 or np.any(y < 0):
        raise ValueError("Require nonnegative finite counts, window and relative noise")
    smooth = signal_moving_average(y, min(window, 15), suppress_negatives=True)
    if both_directions:
        replace = (
            (smooth > 0)
            & ((y > 0) | (not keep_zeros))
            & (np.abs(y - smooth) > noise * np.sqrt(smooth))
        )
    else:
        replace = y - smooth > noise * np.sqrt(smooth)
        if keep_zeros:
            replace &= smooth > 0
    y[replace] = smooth[replace]
    return y


@njit(cache=True)
def _adaptive(y, half, relative_noise_value, left, right):
    n = len(y)
    window = 2 * half + 1
    padded = np.empty(n + 2 * half)
    padded[:half] = left
    padded[half : half + n] = y
    padded[half + n :] = right
    result = np.empty(n)
    for i in range(half, len(padded) - half):
        radius = half
        count = 1
        while True:
            mean = 0.0
            for j in range(i - radius, i + radius + 1):
                mean += padded[j]
            mean /= 2 * radius + 1
            deviation = 0.0
            if mean > 0:
                for j in range(i - radius + 1, i + radius):
                    deviation += abs(mean - padded[j]) / sqrt(mean)
                deviation /= 2 * radius - 1
            # At zero mean C# produces NaN and does not shrink the window.
            if not (
                deviation > relative_noise_value
                and count < half
                and radius >= window // 4
            ):
                break
            radius -= 1
            count += 1
        result[i - half] = mean
    return result


def adaptive_denoise(intensities, half_window, relative_noise_value):
    """SignalProcessing.NewDenoising with adaptive local window reduction."""
    y = _values(intensities)
    half = index(half_window)
    noise = float(relative_noise_value)
    if half < 1 or not isfinite(noise) or noise < 0 or np.any(y < 0):
        raise ValueError(
            "Require half_window >= 1, nonnegative counts and relative noise"
        )
    if not len(y):
        return y.copy()
    left, right = _padding(y, 2 * half + 1)
    return _adaptive(y, half, noise, left, right)


def signal_to_noise(height, background, relative_noise_value):
    """SignalFinder Poisson-background SNR convention, including low baselines."""
    if (
        not all(isfinite(v) for v in (height, background, relative_noise_value))
        or relative_noise_value < 0
    ):
        raise ValueError(
            "Signal/noise arguments must be finite with nonnegative relative noise"
        )
    denominator = (
        relative_noise_value
        if background < 1
        else relative_noise_value * sqrt(background)
    )
    return height / denominator if denominator > 0 else 0.0


def smooth_quantitation_trace(
    times, intensities, smoothing_type, parameter, *, step_size=None
):
    """Replay QuantDataGetter's smoothing enum on a minute-axis chromatogram.

    Types: 0 Savitzky–Golay, 1 legacy Gaussian, 2 normalized Gaussian,
    3 original denoising, 4 adaptive denoising, 5 RawXY moving average.
    Types 0/1 require the nominal sampling step for missing-zero framing.
    """
    from .processing import _xy, gaussian_smooth, savitzky_golay
    from .centroid import add_framing_zeros, moving_average_smooth

    x, y = _xy(times, intensities)
    width = float(parameter)
    kind = index(smoothing_type)
    if not isfinite(width) or width < 0 or kind not in range(6):
        raise ValueError("Unsupported smoothing type or invalid parameter")
    if not len(y) or width == 0:
        return x.copy(), y.copy()
    if kind in (0, 1):
        if step_size is None or not isfinite(step_size) or step_size <= 0:
            raise ValueError(
                "Legacy Gaussian/Savitzky–Golay replay requires the nominal step_size"
            )
        half = int(width + 0.5) if kind == 0 else max(1, int(7 * width + 0.5))
        if half > 0:
            x, y = add_framing_zeros(
                x,
                y,
                lambda value: step_size,
                half_insert=half,
                insert_before_first=False,
                insert_after_last=False,
            )
            x, y = np.asarray(x), np.asarray(y)
        return x, (
            savitzky_golay(y, half, allow_negatives=False)
            if kind == 0
            else gaussian_smooth(y, width, scale_profile=False)
        )
    if kind == 2:
        return x.copy(), gaussian_smooth(y, width)
    window = int(max(3, width / 2))
    if window % 2 == 0:
        window += 1
    noise = relative_noise(y, int(width))
    if kind == 3:
        result = denoise_signal(
            y, window, noise, both_directions=True, keep_zeros=False
        )
    elif kind == 4:
        result = adaptive_denoise(y, window // 2, noise)
    else:
        result = np.asarray(moving_average_smooth(y, window // 2))
    return x.copy(), result
