"""Validation and dispatch shared by centroiding backends."""

import numpy as np


def run(
    kernel,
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
    """Return sorted centroid positions and explicitly defined intensities.

    ``height`` is the default (vendor peak height). ``area`` integrates the
    original profile over the assigned region. ``legacy_sum`` retains the old
    thresholded count definition, but uses corrected positions and boundaries.
    Supply ``step_size`` for a uniform grid or ``calibration`` and bin summing
    for a TOF acquisition. Bare arrays use estimated local spacing.
    """
    x = np.asarray(mz, dtype=np.float64)
    y = np.asarray(intensities, dtype=np.float64)
    if x.ndim != 1 or y.ndim != 1 or x.shape != y.shape:
        raise ValueError(
            "m/z and intensities must be equal-length one-dimensional arrays"
        )
    if not np.all(np.isfinite(x)) or not np.all(np.isfinite(y)):
        raise ValueError("spectrum values must be finite")
    if np.any(np.diff(x) <= 0) or np.any(x < 0) or np.any(y < 0):
        raise ValueError(
            "m/z must increase strictly; spectrum values must be nonnegative"
        )
    if not np.isfinite(centroid_percentage) or not 0 <= centroid_percentage <= 100:
        raise ValueError("centroid_percentage must be between 0 and 100")
    if method not in ("sciex", "mzmine"):
        raise ValueError("method must be 'sciex' or 'mzmine'")
    modes = {"height": 0, "area": 1, "legacy_sum": 2}
    if intensity_mode not in modes:
        raise ValueError("intensity_mode must be 'height', 'area' or 'legacy_sum'")
    if not np.isfinite(noise_level) or noise_level < 0:
        raise ValueError("noise_level must be finite and nonnegative")
    if step_size is not None and calibration is not None:
        raise ValueError("supply step_size or calibration, not both")
    model = np.zeros(3, dtype=np.float64)
    if calibration is not None:
        if (
            not np.isfinite(number_of_time_bins_to_sum)
            or number_of_time_bins_to_sum < 1
            or int(number_of_time_bins_to_sum) != number_of_time_bins_to_sum
        ):
            raise ValueError("number_of_time_bins_to_sum must be a positive integer")
        delta = (
            calibration.cal_a * calibration.time_resolution * number_of_time_bins_to_sum
        )
        if not np.isfinite(delta) or delta <= 0:
            raise ValueError("calibration must give a positive finite TOF step")
        model[:] = (2, 2 * delta, delta * delta)
    elif step_size is not None:
        if not np.isfinite(step_size) or step_size <= 0:
            raise ValueError("step_size must be finite and positive")
        model[:] = (1, step_size, 0)
    if method == "mzmine":
        if intensity_mode != "height":
            raise ValueError(
                "mzmine returns peak height; other intensity modes are unsupported"
            )
        if centroid_percentage != 50.0 or allow_non_zero_baseline:
            raise ValueError(
                "centroid_percentage and baseline settings apply only to sciex"
            )
    elif noise_level:
        raise ValueError("noise_level applies only to mzmine")
    if not len(x):
        centers, heights = x.copy(), y.copy()
    elif method == "mzmine":
        from .centroid_mzmine import exact_mass, prepare_profile

        framed_x, framed_y = prepare_profile(x, y, model, 1)
        centers, heights = exact_mass(framed_x, framed_y, noise_level)
    else:
        centers, heights = kernel(
            x,
            y,
            centroid_percentage / 100.0,
            model,
            allow_non_zero_baseline,
            modes[intensity_mode],
        )
        order = np.argsort(centers, kind="stable")
        centers, heights = centers[order], heights[order]
    if return_arrays:
        return centers, heights
    return centers.tolist(), heights.tolist()
