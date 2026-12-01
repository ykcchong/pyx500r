"""Independent numerical checks against original SCIEX managed routines."""

import struct

import numpy as np
import pytest

from pyx500r import baseline_subtract, gaussian_smooth, savitzky_golay, threshold_data
from pyx500r.tof import decompress_quad, decompress_zero_width

pytestmark = pytest.mark.vendor


@pytest.mark.parametrize("width", [0, 0.1, 0.7, 2, 10])
@pytest.mark.parametrize("scaled", [False, True])
def test_gaussian(vendor_oracle, width, scaled):
    y = np.random.default_rng(42).uniform(-10, 100, 73)
    x = np.arange(len(y))
    want = vendor_oracle.processing(20, x, y, width, scaled)[1]
    np.testing.assert_allclose(
        gaussian_smooth(y, width, scale_profile=scaled), want, rtol=1e-12, atol=1e-12
    )


@pytest.mark.parametrize(
    "half,derivative,degree", [(1, 0, 2), (2, 0, 2), (5, 0, 3), (3, 1, 3), (4, 2, 4)]
)
@pytest.mark.parametrize("n", [2, 31])
def test_savgol(vendor_oracle, half, derivative, degree, n):
    y = np.random.default_rng(45).uniform(-10, 100, n)
    x = np.arange(n)
    want = vendor_oracle.processing(
        21, x, y, half, derivative=derivative, degree=degree
    )[1]
    np.testing.assert_allclose(
        savitzky_golay(y, half, derivative=derivative, degree=degree),
        want,
        rtol=1e-9,
        atol=1e-9,
    )


@pytest.mark.parametrize(
    "half,relative", [(1, False), (8, False), (0.1, True), (0.7, True)]
)
def test_baseline(vendor_oracle, half, relative):
    x = np.linspace(1, 20, 239)
    y = np.random.default_rng(42).uniform(0, 100, len(x))
    want = vendor_oracle.processing(22, x, y, half, relative)[1]
    np.testing.assert_allclose(
        baseline_subtract(x, y, half, relative_window=relative),
        want,
        rtol=1e-12,
        atol=1e-12,
    )


def test_threshold(vendor_oracle):
    x, y = np.arange(7), np.array([0, 2, 2, 3, -1, 5, 1])
    want = vendor_oracle.processing(23, x, y, 2)
    for actual, expected in zip(threshold_data(x, y, 2), want):
        np.testing.assert_array_equal(actual, expected)


def quad_stream(payload, count, ranges=((100, 200, 0.1, 2),)):
    return (
        b"\0" * 4
        + struct.pack("<i", len(ranges))
        + b"".join(struct.pack("<4d", *r) for r in ranges)
        + struct.pack("<i", count)
        + payload
        + b"\0" * 8
    )


@pytest.mark.parametrize(
    "payload,count",
    [
        (b"\x12\x34", 4),
        (b"\x19\x23", 3),
        (b"\x00\xff\x12", 3),
        (b"\x80\xff\x12", 2),
        (b"\x00\x00" + struct.pack("<i", 65536) + b"\x12", 3),
    ],
)
@pytest.mark.parametrize("dwell", [None, [5, 10]])
def test_quad(vendor_oracle, payload, count, dwell):
    stream = quad_stream(payload, count, ((100, 200, 0.1, 2), (100.1, 300, 0.1, 3)))
    expected = vendor_oracle.quad(stream, () if dwell is None else dwell)
    for got, want in zip(decompress_quad(stream, dwell), expected):
        np.testing.assert_allclose(got, want, rtol=1e-14)


@pytest.mark.parametrize("zeros", [False, True])
def test_zero_width(vendor_oracle, zeros):
    stream = struct.pack("<7f", 0, 3, -2, 7, 0, -1, 10)
    expected = vendor_oracle.zero_width(stream, 8, zeros)
    for got, want in zip(decompress_zero_width(stream, 8, zeros), expected):
        np.testing.assert_array_equal(got, want)


from pyx500r import compress_tof, mass_to_time


@pytest.mark.parametrize(
    "bins,values,step,threshold",
    [
        ([], [], 1, 0),
        ([1000], [10], 1, 0),
        ([1000, 1001], [0, 10], 1, 0),
        ([1000, 1004, 1012], [1, 2, 3], 4, 0),
        ([1000, 1001], [0, 0], 1, 5),
        ([1000, 1002, 2000, 100000], [123, 255, 65535, 100000], 1, 0),
    ],
)
def test_compression_bytes(vendor_oracle, bins, values, step, threshold):
    assert compress_tof(bins, values, step, threshold) == vendor_oracle.compress(
        bins, values, step, threshold
    )


def test_mass_to_time_rounding(vendor_oracle):
    masses = [0, 1, 4, 9, 16, 25, 100, 100.1]
    expected = vendor_oracle.mass_to_time(masses, 1, 0, 1)
    assert [mass_to_time(m, 1, 0, 1) for m in masses] == list(expected)


@pytest.mark.parametrize("half", [1, 2, 4])
@pytest.mark.parametrize("step", [0.01, 1.0])
def test_framing_zeros(vendor_oracle, half, step):
    from pyx500r import add_framing_zeros

    x = 100 + np.array([0, 1, 3, 4, 11, 12, 40]) * step
    y = np.array([5, 10, 20, 5, 8, 3, 1])
    expected = vendor_oracle.processing(24, x, y, step, derivative=half)
    actual = add_framing_zeros(x, y, lambda mass: step, half_insert=half)
    for got, want in zip(actual, expected):
        np.testing.assert_allclose(got, want, rtol=1e-12, atol=1e-12)
