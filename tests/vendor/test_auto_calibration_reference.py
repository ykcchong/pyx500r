"""Original DLL comparisons for exclusion and calibration-level range search."""

from dataclasses import astuple

import numpy as np
import pytest

from pyx500r.auto_calibration import (
    AutoRegressionOptions,
    fit_automatic_calibration,
    fit_with_outlier_exclusion,
)

pytestmark = pytest.mark.vendor


@pytest.mark.parametrize("statistical", [False, True])
@pytest.mark.parametrize("seed", range(16))
def test_outlier_exclusion(processing_vendor_oracle, statistical, seed):
    rng = np.random.default_rng(seed)
    x = np.array([0.1, 0.3, 1, 3, 10, 30, 100])
    y = 2 + 4 * x + rng.normal(0, 0.05, len(x))
    if seed % 4:
        y[seed % len(x)] *= 2
    actual = fit_with_outlier_exclusion(
        x, y, max_remove=2, only_statistical=statistical
    )
    status, mask = processing_vendor_oracle.outliers(
        x, y, max_remove=2, statistical=statistical
    )
    assert actual.is_valid == bool(status[0])
    if actual.is_valid:
        assert actual.used_indices == tuple(np.flatnonzero(mask[1:]))
        np.testing.assert_allclose(
            actual.calibration.predict(x), [actual.calibration.predict(v) for v in x]
        )


@pytest.mark.parametrize("variant", range(5))
@pytest.mark.parametrize("seed", range(12))
def test_automatic_range(processing_vendor_oracle, variant, seed):
    rng = np.random.default_rng(seed)
    x = np.repeat([0.1, 0.3, 1, 3, 10, 30], 2)
    y = 5 * x * (1 + rng.normal(0, 0.02, len(x)))
    if seed % 3:
        y[seed % len(x)] *= 3
    if seed % 4 == 0:
        y[-2:] *= 0.5
    order = rng.permutation(len(x))
    x, y = x[order], y[order]
    kwargs = [
        {},
        dict(allow_outside_range=False),
        dict(multiple_starts=False),
        dict(expand_both_directions=True),
        dict(only_statistical_outliers=True),
    ][variant]
    options = AutoRegressionOptions(**kwargs)
    actual = fit_automatic_calibration(x, y, options=options)
    status, mask = processing_vendor_oracle.automatic(x, y, astuple(options))
    assert actual.is_valid == bool(status[0]), (actual, status, mask)
    if actual.is_valid:
        assert actual.used_indices == tuple(np.flatnonzero(mask[7:])), (
            actual,
            status,
            mask,
        )
        assert (
            actual.input_levels,
            actual.start_used_level,
            actual.end_used_level,
            actual.start_used_concentration,
            actual.end_used_concentration,
            actual.num_outliers,
        ) == tuple(status[1:7])


@pytest.mark.parametrize(
    "kind,weight", [(0, 1), (1, 2), (2, 0), (3, 0), (4, 1), (6, 0), (7, 1)]
)
@pytest.mark.parametrize("seed", range(8))
def test_other_models_and_replicates(processing_vendor_oracle, kind, weight, seed):
    rng = np.random.default_rng(seed)
    x = np.repeat([0.1, 0.5, 2, 5, 10, 30], 4)
    y = 2 + 8 * x + 0.4 * x * x
    if kind == 7:
        y = (2 + 80 * x**1.3) / (4 + x**1.3)
    y *= 1 + rng.normal(0, 0.01, len(x))
    if seed % 2:
        y[4 + seed] *= 1.8
    order = rng.permutation(len(x))
    x, y = x[order], y[order]
    options = AutoRegressionOptions(max_total_outliers=2)
    actual = fit_automatic_calibration(x, y, kind, weight, options=options)
    status, mask = processing_vendor_oracle.automatic(
        x, y, astuple(options), kind, weight
    )
    assert actual.is_valid == bool(status[0])
    if actual.is_valid:
        assert actual.used_indices == tuple(np.flatnonzero(mask[7:]))


@pytest.mark.parametrize("seed", range(10))
def test_ordered_model_selection(processing_vendor_oracle, seed):
    x = np.array([0.1, 0.3, 1, 3, 10, 30])
    y = 1 + 4 * x + 0.2 * x * x
    if seed % 2:
        y[-1] *= 2
    options = AutoRegressionOptions(max_total_outliers=seed % 3)
    candidates = [(0, 0), (0, 1), (3, 0), (4, 0)]
    actual = fit_automatic_calibration(x, y, options=options, candidates=candidates)
    status, mask = processing_vendor_oracle.automatic_models(
        x, y, astuple(options), candidates
    )
    assert actual.is_valid == bool(status[0])
    if actual.is_valid:
        assert (
            actual.calibration.regression_type,
            actual.calibration.weighting,
        ) == tuple(status[1:3])
        assert actual.used_indices == tuple(np.flatnonzero(mask[3:]))


def test_probability_approximation(processing_vendor_oracle):
    from pyx500r._statistics import student_t_pvalue

    t = np.tile([-10, -2, -1, 0, 1, 2, 10], 4)
    df = np.repeat([1, 2, 5, 30], 7)
    np.testing.assert_allclose(
        [student_t_pvalue(a, b) for a, b in zip(t, df)],
        processing_vendor_oracle.pvalues(t, df),
        rtol=1e-12,
        atol=1e-12,
    )


def test_native_serialized_method_options(processing_vendor_oracle):
    from pyx500r.auto_calibration import decode_auto_regression_options
    from pyx500r.binaryformatter import parse_bf_with_consumed

    options = AutoRegressionOptions(max_total_outliers=3, minimum_correlation=0.995)
    candidates = [(0, 1), (3, 2), (4, 0)]
    raw = processing_vendor_oracle.serialized_auto_options(astuple(options), candidates)
    fields, consumed = parse_bf_with_consumed(b"prefix" + raw + b"trailing", offset=6)
    decoded, models = decode_auto_regression_options(fields)
    assert consumed == len(raw)
    assert decoded == options
    assert models == tuple(candidates)
