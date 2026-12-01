"""Numba acceleration of the shared SCIEX-derived centroiding reference."""

from numba import njit

from ._centroid_api import run
from ._centroid_core import sciex_kernel

_centroid_spectrum_fast_njit = njit(cache=True)(sciex_kernel)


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
    return run(
        _centroid_spectrum_fast_njit,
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
