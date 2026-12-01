import numpy as np
import pytest

from pyx500r import integrate_method, smooth_quantitation_trace


def method(**overrides):
    return dict(
        fSmoothingType=2,
        fSmoothingHalfWindow=0,
        fMinimumWidth=1,
        fMinimumHeight=0,
        fExpectedRT=2,
        fRTHalfWindow=10,
        fReportLargest=True,
        fNoiseFrequencyFraction=0.4,
        fBaselineSubHalfWindow=0,
        fPeakSplittingFactor=2,
        fVersion=1,
        **overrides,
    )


def test_method_peak_selection_rt_filter_and_area_units():
    x = np.arange(12)
    y = np.zeros(12)
    y[2] = 10
    y[7] = 30
    parameters = method()
    result = integrate_method(x, y, parameters)
    assert result.is_good
    assert result.peaks[0].apex_rt == 7
    assert result.peaks[0].area == 30
    assert result.area_scale_factor == 60
    parameters["fReportLargest"] = False
    assert integrate_method(x, y, parameters).peaks[0].apex_rt == 2
    parameters["fReportLargest"] = True
    parameters["fRTHalfWindow"] = 1
    assert integrate_method(x, y, parameters).peaks[0].apex_rt == 2


def test_unsupported_methods_are_flagged_and_explicit_no_peak_is_legitimate():
    assert not integrate_method([0, 1], [1, 2], {}).is_good
    assert not integrate_method([0, 1], [1, 2], method(fUpdateRT=1)).is_good
    result = integrate_method([0, 1], [1, 2], method(fForceNoPeak=True))
    assert result.is_good and not result.peaks


def test_smoothing_replay_does_not_mutate_and_requires_nominal_step_for_sparse_filters():
    x = np.arange(6, dtype=float)
    y = np.array([0, 1, 10, 3, 1, 0], dtype=float)
    before = y.copy()
    for kind in [2, 3, 4, 5]:
        xx, yy = smooth_quantitation_trace(x, y, kind, 6)
        np.testing.assert_array_equal(xx, x)
        assert np.all(np.isfinite(yy))
    np.testing.assert_array_equal(before, y)
    with pytest.raises(ValueError, match="step_size"):
        smooth_quantitation_trace(x, y, 0, 1)
