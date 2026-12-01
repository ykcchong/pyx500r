import numpy as np
import pytest

from pyx500r import integrate_manual, quantitation_noise

pytestmark = pytest.mark.vendor


@pytest.mark.parametrize("algorithm", range(7))
@pytest.mark.parametrize("scale", [False, True])
@pytest.mark.parametrize("seed", range(4))
def test_quantitation_noise(processing_vendor_oracle, algorithm, scale, seed):
    rng = np.random.default_rng(seed)
    x = np.linspace(0, 2, 201)
    y = rng.poisson(10, len(x)) + 500 * np.exp(-0.5 * ((x - 1) / 0.1) ** 2)
    peak = integrate_manual(x, y, 0.7, 1.3, start_y=0, end_y=0).peaks[0]
    regions = [(0, 0.3), (1.7, 2)]
    expected = processing_vendor_oracle.quantitation_noise(
        x, y, 0.7, 1.3, algorithm, regions, scale=scale
    )
    actual = quantitation_noise(
        x, y, peak, algorithm=algorithm, noise_regions=regions, scale_profile=scale
    )
    assert actual == pytest.approx(expected, rel=1e-10, abs=1e-10)
