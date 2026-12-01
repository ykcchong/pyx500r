"""Confirm the original model/profiling path runs with the available artifacts.

These are runtime smoke checks, not evidence of Python SignalFinder parity.
"""

import numpy as np
import pytest

pytestmark = pytest.mark.vendor


@pytest.mark.parametrize("width", [0.05, 0.1, 0.2])
def test_original_model_and_profile(processing_vendor_oracle, width):
    x = np.linspace(0, 2, 201)
    y = 10 + 1000 * np.exp(-0.5 * ((x - 1) / width) ** 2)
    model, status = processing_vendor_oracle.signal_finder(x, y)
    assert len(model) == 51 and model[0] == 3.1
    assert np.isfinite(model).all()
    assert model[11] > 0  # Half-height width in points.
    assert model[19] == 0.1  # Supplied dwell time, retained in the model.
    assert tuple(status[:3]) == (1, 1, 1)  # One nonnull, single-peak profile.
    assert status[5] == 0  # Expected-RT peak index.


def test_original_rejects_empty_model_input(processing_vendor_oracle):
    model, status = processing_vendor_oracle.signal_finder([], [])
    assert not len(model) and not len(status)
