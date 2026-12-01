import numpy as np
import pytest

from pyx500r import fit_calibration

pytestmark = pytest.mark.vendor


@pytest.mark.parametrize("kind", [0, 1, 2, 3, 4, 6])
@pytest.mark.parametrize("weighting", range(7))
def test_calibration_prediction_and_inverse(vendor_oracle, kind, weighting):
    x = np.array([0.1, 0.5, 2, 5, 10, 25])
    y = np.array([1.2, 2.4, 8.1, 19, 42, 125])
    probes = np.array([0.25, 1, 3, 8, 20])
    fit = fit_calibration(x, y, kind, weighting)
    assert fit.is_valid, fit.issues
    predicted, inverse = vendor_oracle.regression(x, y, probes, kind, weighting)
    np.testing.assert_allclose(fit.predict(probes), predicted, rtol=1e-8, atol=1e-8)
    actual = [fit.calculate_concentration(float(v)).concentration for v in predicted]
    np.testing.assert_allclose(actual, inverse, rtol=1e-7, atol=1e-7)


@pytest.mark.parametrize("kind", [5, 8])
def test_average_regressions(vendor_oracle, kind):
    x, y = [1, 2, 3, 4], [2, 3, 5, 20]
    predicted, _ = vendor_oracle.regression(x, y, x, kind, 0)
    np.testing.assert_allclose(fit_calibration(x, y, kind).predict(x), predicted)


@pytest.mark.parametrize("weighting", range(7))
def test_near_zero_weighting(vendor_oracle, weighting):
    x = [0, 0.0000001, 0.2, 2, 20]
    y = [0, 0.0000000001, 3, 5, 21]
    fit = fit_calibration(x, y, 0, weighting)
    predicted, _ = vendor_oracle.regression(x, y, [0.1, 1, 5], 0, weighting)
    np.testing.assert_allclose(
        fit.predict([0.1, 1, 5]), predicted, rtol=1e-9, atol=1e-8
    )


from dataclasses import astuple

from pyx500r import integrate_manual, integrate_mql


@pytest.mark.parametrize(
    "bounds", [(0, 0, 20, 0), (1.5, 10, 18.5, 15), (4, 3, 8, 9), (5, 0, 5, 0)]
)
def test_manual_integration(vendor_oracle, bounds):
    x = np.linspace(0, 20, 201)
    y = (
        4
        + 100 * np.exp(-0.5 * ((x - 6) / 1.5) ** 2)
        + 45 * np.exp(-0.5 * ((x - 13) / 2) ** 2)
    )
    a, b, c, d = bounds
    expected = vendor_oracle.integrate(x, y, manual=bounds)
    result = integrate_manual(x, y, a, c, start_y=b, end_y=d)
    assert result.is_good, result.issues
    actual = np.array([astuple(p)[:11] for p in result.peaks])
    np.testing.assert_allclose(actual, expected, rtol=1e-10, atol=1e-9)


@pytest.mark.parametrize("seed", range(12))
@pytest.mark.parametrize("version", [1, 2])
def test_mql_integration(vendor_oracle, seed, version):
    rng = np.random.default_rng(seed)
    x = np.linspace(0, 20, 201)
    y = (
        4
        + rng.uniform(0, 1, len(x))
        + 100 * np.exp(-0.5 * ((x - 6) / 1.5) ** 2)
        + 45 * np.exp(-0.5 * ((x - 13) / 2) ** 2)
    )
    expected = vendor_oracle.integrate(
        x, y, baseline=2, noise=0.4, split=2, width=3, version=version
    )
    result = integrate_mql(
        x,
        y,
        baseline_half_window=2,
        noise_fraction=0.4,
        split_points=2,
        min_width_points=3,
        version=version,
    )
    assert result.is_good, result.issues
    actual = np.array([astuple(p)[:11] for p in result.peaks]).reshape(-1, 11)
    np.testing.assert_allclose(actual, expected, rtol=1e-10, atol=1e-8)


@pytest.mark.parametrize("weighting", range(7))
def test_hill(vendor_oracle, weighting):
    x = np.array([0.1, 0.3, 1, 3, 10, 30, 100])
    y = (2 + 80 * x**1.3) / (4 + x**1.3) + np.array(
        [0.1, -0.05, 0.2, -0.2, 0.1, -0.1, 0.05]
    )
    probes = np.array([0.2, 0.7, 2, 7, 20, 70])
    predicted, inverse = vendor_oracle.regression(x, y, probes, 7, weighting)
    fit = fit_calibration(x, y, 7, weighting)
    assert fit.is_valid, fit.issues
    np.testing.assert_allclose(fit.predict(probes), predicted, rtol=1e-7, atol=1e-6)
    np.testing.assert_allclose(
        [fit.calculate_concentration(v).concentration for v in predicted],
        inverse,
        rtol=1e-6,
        atol=1e-6,
    )


def test_real_qsession_xic_integration(vendor_oracle, request, record_property):
    from pathlib import Path

    from pyx500r import open_qsession

    root = request.config.getoption("--wiff-data-root")
    if not root:
        pytest.skip("Supply --wiff-data-root for real qsession comparisons")
    paths = sorted(Path(root).rglob("*.qsession"))
    if not paths:
        pytest.skip("No qsession fixtures available")
    checked = 0
    with open_qsession(paths[0]) as reader:
        ids = reader.list_xics()
        selected = (
            ids
            if request.config.getoption("--vendor-all-scans")
            else [
                ids[i]
                for i in np.linspace(0, len(ids) - 1, min(32, len(ids)), dtype=int)
            ]
        )
        for info in selected:
            chrom = reader.get_xic(info.xic_id)
            assert not chrom.has_errors
            if len(chrom.times) < 4:
                continue
            x, y = chrom.times, chrom.intensities
            expected = vendor_oracle.integrate(
                x, y, baseline=0.2, noise=0.4, split=2, width=3, version=2
            )
            actual = integrate_mql(
                x,
                y,
                baseline_half_window=0.2,
                noise_fraction=0.4,
                split_points=2,
                min_width_points=3,
                version=2,
            )
            assert actual.is_good, actual.issues
            values = np.array([astuple(p)[:11] for p in actual.peaks]).reshape(-1, 11)
            np.testing.assert_allclose(
                values, expected, rtol=1e-9, atol=1e-7, err_msg=info.xic_id
            )
            checked += 1
    record_property("qsession_xics_integrated", checked)
    assert checked
