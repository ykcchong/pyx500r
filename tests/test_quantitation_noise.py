import numpy as np
import pytest

from pyx500r import integrate_manual, integrate_method, quantitation_noise


def test_one_count_floor_requires_explicit_acquisition_conversion():
    x = np.arange(10, dtype=float)
    y = np.full(10, 10.0)
    peak = integrate_manual(x, y, 2, 7, start_y=0, end_y=0).peaks[0]
    assert quantitation_noise(x, y, peak) == -1
    assert quantitation_noise(x, y, peak, counts_conversion_factor=2) == 0.5
    smooth = quantitation_noise(
        x, y, peak, counts_conversion_factor=2, smoothing_width=0.8
    )
    assert 0 < smooth < 0.5


def test_method_signal_to_noise_rejection_is_a_legitimate_empty_result():
    rng = np.random.default_rng(24)
    x = np.linspace(0, 2, 201)
    y = rng.poisson(10, len(x)) + 100 * np.exp(-0.5 * ((x - 1) / 0.1) ** 2)
    parameters = dict(
        fSmoothingType=2,
        fSmoothingHalfWindow=0.8,
        fExpectedRT=1.0,
        fRTHalfWindow=0.4,
        fReportLargest=True,
        fMinimumHeight=1,
        fMinimumWidth=3,
        fVersion=2,
        fBaselineSubHalfWindow=2.0,
        fNoiseFrequencyFraction=0.4,
        fPeakSplittingFactor=1,
        fSignalToNoiseThreshold=0,
    )
    kept = integrate_method(x, y, parameters)
    assert kept.is_good and len(kept.peaks) == 1 and kept.peaks[0].noise > 0
    rejected = integrate_method(x, y, dict(parameters, fSignalToNoiseThreshold=1e6))
    assert rejected.is_good and not rejected.peaks
    blank = integrate_method(
        x, y, dict(parameters, signalToNoiseAlgorithm={"value__": 3})
    )
    assert not blank.is_good and "Blank-sample" in blank.issues[0].message


def test_explicit_region_noise_and_invalid_configuration():
    x, y = [0, 1, 2, 3], [1, 3, 2, 4]
    peak = integrate_manual(x, y, 1, 2, start_y=0, end_y=0).peaks[0]
    assert quantitation_noise(x, y, peak, algorithm=6, noise_regions=[(0, 3)]) == 3
    with pytest.raises(ValueError, match="noise_regions"):
        quantitation_noise(x, y, peak, algorithm=5)
