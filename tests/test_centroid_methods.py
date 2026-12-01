"""Independent numerical checks for the corrected centroiding interfaces."""

import numpy as np
import pytest

from pyx500r.centroid import add_framing_zeros, centroid_spectrum
from pyx500r.centroid_fallback import centroid_spectrum as reference
from pyx500r.centroid_mzmine import exact_mass, exact_mass_python


@pytest.mark.parametrize("pick", [centroid_spectrum, reference])
def test_asymmetric_vendor_reference(pick):
    grid = np.arange(201)
    x = 100 + grid * 0.001
    y = 1000 * np.exp(-0.5 * ((grid - 70) / 5) ** 2) + 300 * np.exp(
        -0.5 * ((grid - 75) / 3) ** 2
    )
    mz, height = pick(x, y, step_size=0.001, return_arrays=True)
    # Recorded directly from the original DLL, not from the Python implementation.
    np.testing.assert_allclose(mz, [100.07114057184769], rtol=0, atol=1e-12)
    np.testing.assert_allclose(height, [1105.075544300426], rtol=1e-12)
    _, area = pick(x, y, step_size=0.001, intensity_mode="area")
    np.testing.assert_allclose(area, [14.789106820321942], rtol=1e-12)


def test_two_framing_zeros_are_sorted():
    x, y = add_framing_zeros(
        [100.0, 101.0, 105.0], [1.0, 2.0, 3.0], lambda _: 1.0, half_insert=2
    )
    assert x == [98.0, 99.0, 100.0, 101.0, 102.0, 103.0, 104.0, 105.0, 106.0, 107.0]
    assert y == [0.0, 0.0, 1.0, 2.0, 0.0, 0.0, 0.0, 3.0, 0.0, 0.0]


@pytest.mark.parametrize("implementation", [exact_mass, exact_mass_python])
def test_mzmine_half_height_interpolation(implementation):
    # Half-height crossings at 2.2 and 5.0 give a midpoint of 3.6.
    x = np.arange(9, dtype=float)
    y = np.array([0.0, 1.0, 3.0, 8.0, 6.0, 4.0, 2.0, 1.0, 0.0])
    mz, heights = implementation(x, y, 0.0)
    np.testing.assert_allclose(mz, [3.6], rtol=0, atol=1e-14)
    np.testing.assert_array_equal(heights, [8.0])
    assert len(implementation(x, y, 8.0)[0]) == 0


def test_explicit_mzmine_method():
    x = np.arange(9, dtype=float)
    y = [0.0, 1.0, 3.0, 8.0, 6.0, 4.0, 2.0, 1.0, 0.0]
    assert centroid_spectrum(x, y, method="mzmine", step_size=1.0) == ([3.6], [8.0])
    with pytest.raises(ValueError, match="height"):
        centroid_spectrum(x, y, method="mzmine", intensity_mode="area")


@pytest.mark.parametrize(
    "kwargs",
    [
        {"centroid_percentage": -1},
        {"centroid_percentage": 101},
        {"step_size": 0},
        {"method": "unknown"},
        {"intensity_mode": "unknown"},
        {"noise_level": float("nan")},
    ],
)
def test_invalid_settings(kwargs):
    with pytest.raises(ValueError):
        centroid_spectrum([100.0, 101.0, 102.0], [1.0, 2.0, 1.0], **kwargs)
