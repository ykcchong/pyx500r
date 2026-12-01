import numpy as np
import pytest

from pyx500r import (
    QuantitationRecord,
    fit_calibration,
    gaussian_smooth,
    integrate_manual,
    integrate_mql,
    recalculate_quantitation,
    savitzky_golay,
)


def test_internal_standard_dilution_and_invalid_sample_continues():
    # Response ratio = 3 * (concentration / IS concentration / dilution) + 1.
    rows = [
        QuantitationRecord(i, (3 * c / 2 / d + 1) * 10, c, True, d, 10, 2)
        for i, (c, d) in enumerate([(2, 1), (8, 2), (12, 1)])
    ]
    rows += [
        QuantitationRecord(8, 160, None, False, 2, 10, 2),
        QuantitationRecord(12, 5, None, False, 1, 0, 2),
        QuantitationRecord(20, 40, None, False, 1, 10, 2),
    ]
    result = recalculate_quantitation(rows)
    np.testing.assert_allclose(result.calibration.coefficients, [1, 3])
    assert result.calibrator_sample_indices == (0, 1, 2)
    assert result.results[3].concentration == pytest.approx(20)
    assert not result.results[4].is_good
    assert result.results[5].concentration == pytest.approx(2)


def test_invalid_calibrator_is_flagged_and_excluded():
    result = recalculate_quantitation(
        [
            QuantitationRecord(1, 2, 1, True),
            QuantitationRecord(3, 6, 3, True),
            QuantitationRecord(9, float("nan"), 5, True),
        ]
    )
    assert result.calibration.is_valid
    assert result.calibrator_sample_indices == (1, 3)
    assert result.results[-1].issues[0].code == "invalid_quantitation_input"


def test_quadratic_ambiguous_roots_flagged():
    fit = fit_calibration([1, 2, 3, 4], [1, 0, 1, 4], 3)
    assert fit.is_valid
    assert not fit.calculate_concentration(1).is_good


def test_invalid_fit_and_negative_concentration_are_flagged():
    assert not fit_calibration([1], [2]).is_valid
    assert not fit_calibration([1, 1], [2, 3]).is_valid
    assert not fit_calibration([1, 2], [2, 4]).calculate_concentration(-1).is_good
    assert not fit_calibration([1, 2, 3, 4], [2, 3, 4, 5], 7).is_valid


def test_manual_signed_baseline_area_and_units():
    result = integrate_manual([0, 1, 2], [0, 10, 0], 0, 2, start_y=0, end_y=0)
    assert result.is_good
    assert result.peaks[0].area == 10
    assert result.peaks[0].retention_time == 1
    assert result.peaks[0].half_height_start_rt == 0.5
    assert result.peaks[0].half_height_end_rt == 1.5


def test_integration_flags_invalid_data_and_empty_is_legitimate():
    assert integrate_mql([], []).is_good
    assert not integrate_mql([0, 1], [1, float("nan")]).is_good
    assert not integrate_manual([1, 0], [2, 3], 0, 1).is_good
    assert not integrate_mql([0, 1], [1, 2], version=99).is_good


def test_processing_boundary_conventions():
    np.testing.assert_allclose(gaussian_smooth([5, 5, 5], 2), [5, 5, 5])
    np.testing.assert_allclose(savitzky_golay([0, 9, 0], 1), [3, 3, 3], atol=1e-12)
    with pytest.raises(ValueError):
        gaussian_smooth([1, 2], -1)


def test_ratio_calibration_flags_a_sample_missing_both_is_values():
    rows = [
        QuantitationRecord(0, 4, 1, True, 1, 2, 1),
        QuantitationRecord(1, 8, 2, True, 1, 2, 1),
        QuantitationRecord(9, 10),
    ]
    result = recalculate_quantitation(rows)
    assert result.calibration.is_valid
    assert not result.results[-1].is_good
    assert result.results[-1].issues[0].code == "invalid_quantitation_input"


def test_bad_sample_types_are_flagged_without_aborting_batch():
    batch = recalculate_quantitation(
        [
            QuantitationRecord(0, 2, 1, True),
            QuantitationRecord(1, 4, 2, True),
            QuantitationRecord(2, "bad"),
        ]
    )
    assert batch.calibration.is_valid
    assert not batch.results[-1].is_good
