import numpy as np
import pytest

from pyx500r.signal_processing import (
    adaptive_denoise,
    denoise_signal,
    relative_noise,
    signal_moving_average,
)

pytestmark = pytest.mark.vendor


@pytest.mark.parametrize("window", [0, 1, 2, 3, 6, 15, 21])
@pytest.mark.parametrize("n", [1, 2, 7, 101])
def test_signal_smoothing(processing_vendor_oracle, window, n):
    y = np.random.default_rng(43).uniform(-5, 20, n)
    expected = processing_vendor_oracle.signal(y, 45, window)
    np.testing.assert_allclose(
        signal_moving_average(y, window), expected, rtol=1e-12, atol=1e-12
    )


@pytest.mark.parametrize(
    "both,zeros", [(False, False), (False, True), (True, False), (True, True)]
)
@pytest.mark.parametrize("window", [1, 3, 8, 25])
def test_old_denoising(processing_vendor_oracle, window, both, zeros):
    y = np.random.default_rng(43).poisson(10, 101).astype(float)
    y[20] = 0
    y[50] = 100
    expected = processing_vendor_oracle.signal(y, 46, window, 2, both, zeros)
    actual = denoise_signal(y, window, 2, both_directions=both, keep_zeros=zeros)
    np.testing.assert_allclose(actual, expected, rtol=1e-12, atol=1e-12)


@pytest.mark.parametrize("half", [1, 2, 4, 7, 10])
@pytest.mark.parametrize("n", [1, 2, 101])
def test_adaptive_denoising(processing_vendor_oracle, half, n):
    y = np.random.default_rng(42).poisson(10, n).astype(float)
    y[n // 2] = 100
    expected = processing_vendor_oracle.signal(y, 47, half, 1.2)
    np.testing.assert_allclose(
        adaptive_denoise(y, half, 1.2), expected, rtol=1e-12, atol=1e-12
    )


@pytest.mark.parametrize("width", [0, 1, 2, 3, 5, 10, 21])
@pytest.mark.parametrize("n", [1, 2, 101])
def test_relative_noise(processing_vendor_oracle, width, n):
    y = np.random.default_rng(41).poisson(10, n).astype(float)
    expected = processing_vendor_oracle.signal(y, 48, width)[0]
    assert relative_noise(y, width) == pytest.approx(expected, rel=1e-10, abs=1e-10)
