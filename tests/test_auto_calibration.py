import pytest

from pyx500r import (
    AutoRegressionOptions,
    QuantitationRecord,
    fit_automatic_calibration,
    fit_with_outlier_exclusion,
    recalculate_quantitation,
)
from pyx500r.auto_calibration import decode_auto_regression_options


def test_batch_automatic_exclusion_retains_sample_identity_and_backcalculation():
    rows = [
        QuantitationRecord(2 + 5 * i, y, i + 1, True)
        for i, y in enumerate([2, 4, 100, 8, 10])
    ]
    rows.append(QuantitationRecord(99, 14))
    result = recalculate_quantitation(
        rows,
        automatic=True,
        auto_options=AutoRegressionOptions(allow_outside_range=False),
    )
    assert result.calibrator_sample_indices == (2, 7, 17, 22)
    assert result.excluded_calibrator_sample_indices == (12,)
    assert result.results[-1].concentration == pytest.approx(7)
    assert result.results[2].is_good
    assert result.records[2].issues[0].code == "calibrator_excluded"
    assert result.records[2].use_for_calibration  # Input flags were not mutated.


def test_automatic_rejection_is_not_an_unchecked_fallback_curve():
    result = fit_automatic_calibration([1, 2], [2, 4])
    assert not result.is_valid
    assert result.issues[0].code == "automatic_calibration_failed"
    assert fit_with_outlier_exclusion([1, 2, 3, 4], [2, 4, 6, 100], max_remove=0).issues


def test_bad_calibrator_is_flagged_and_other_records_remain_available():
    rows = [QuantitationRecord(i, 2 * i, i, True) for i in range(1, 5)]
    rows.append(QuantitationRecord(99, float("nan"), 5, True))
    result = recalculate_quantitation(rows, automatic=True)
    assert result.calibration.is_valid
    assert len(result.records) == len(rows)
    assert not result.results[-1].is_good


def test_stored_auto_options_mapping_and_enum_arrays():
    stored = dict(
        MinimumCorrelation=0.99,
        MaximumAccuracyErrorForFirstLevel=0.2,
        MaximumAccuracyErrorForHigherLevels=0.15,
        MaximumCVForFirstLevel=0.2,
        MaximumCVForHigherLevels=0.15,
        AllowAdditionalOutliersOutsideRange=True,
        MaxOutliersAtOneLevel=1,
        MaximumTotalOutliers=2,
        OnlyRemoveStatisticalOutliers=False,
        UseMultipleStartTest=True,
        AlwaysExpandInBothDirectionsTest=False,
        RegressionTypes=[{"value__": 0}, {"value__": 3}],
        WeightingTypes=[{"value__": 1}, {"value__": 0}],
    )
    options, candidates = decode_auto_regression_options(stored)
    assert options.minimum_correlation == 0.99 and options.max_total_outliers == 2
    assert candidates == ((0, 1), (3, 0))
    stored.pop("MaximumTotalOutliers")
    assert decode_auto_regression_options(stored)[0].max_total_outliers == 0
    with pytest.raises(ValueError):
        decode_auto_regression_options({})


def test_raw_inverse_retains_negative_values_but_reported_concentrations_flag_them():
    from pyx500r import fit_calibration

    curve = fit_calibration([1, 2, 3], [2, 4, 6])
    assert curve.inverse_response(-2) == -1
    assert not curve.calculate_concentration(-2).is_good
