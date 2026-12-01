"""Explicit, reproducible quantitation recalculation from chromatograms.

Regression IDs and weighting rules follow Clearcore2.RawXYProcessing.
Results are separate from stored qsession values; failures carry ReadIssue
objects so a bad calibrator or sample does not abort a batch.
"""

from dataclasses import dataclass
from enum import IntEnum
from math import exp, isfinite, log, sqrt
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from .auto_calibration import AutoCalibrationResult

import numpy as np

from .integration import IntegratedPeak
from .models import ReadIssue
from .processing import _xy


class RegressionType(IntEnum):
    NONE = -1
    LINEAR = 0
    LINEAR_THROUGH_ZERO = 1
    MEAN_RESPONSE = 2
    QUADRATIC = 3
    POWER = 4
    MEAN = 5
    WAGNER = 6
    HILL = 7
    MEDIAN = 8


class WeightingType(IntEnum):
    NONE = 0
    INVERSE_X = 1
    INVERSE_X2 = 2
    INVERSE_Y = 3
    INVERSE_Y2 = 4
    LOG_X = 5
    LOG_Y = 6
    CUSTOM = 7


@dataclass(frozen=True)
class ConcentrationResult:
    concentration: float | None
    issues: tuple[ReadIssue, ...] = ()

    @property
    def is_good(self):
        return self.concentration is not None and not any(
            i.severity == "error" for i in self.issues
        )


def _issue(code, message):
    return ReadIssue(code, message)


@dataclass(frozen=True)
class CalibrationFit:
    regression_type: RegressionType
    weighting: WeightingType
    coefficients: tuple[
        float, ...
    ] = ()  # ascending powers; power uses (multiplier, exponent)
    x_range: tuple[float, float] | None = None
    weights: tuple[float, ...] = ()
    correlation: float | None = None
    standard_deviation: float | None = None
    average_error: float | None = None
    rms_error: float | None = None
    issues: tuple[ReadIssue, ...] = ()

    @property
    def is_valid(self):
        return bool(self.coefficients) and not any(
            i.severity == "error" for i in self.issues
        )

    def predict(self, x):
        """Evaluate response; invalid fits/domains produce NaN."""
        values = np.asarray(x, dtype=float)
        if not self.is_valid:
            return np.full_like(values, np.nan)
        with np.errstate(all="ignore"):
            if self.regression_type == RegressionType.HILL:
                a, b, c, n = self.coefficients
                xn = values**n
                return np.where(values > 0, (a + b * xn) / (c + xn), np.nan)
            if self.regression_type == RegressionType.POWER:
                mult, power = self.coefficients
                return np.where(
                    (values > 0) | ((values == 0) & (power >= 0)),
                    mult * values**power,
                    np.nan,
                )
            if self.regression_type == RegressionType.WAGNER:
                values = np.log(values)
                return np.exp(
                    np.polynomial.polynomial.polyval(values, self.coefficients)
                )
            return np.polynomial.polynomial.polyval(values, self.coefficients)

    def _inverse(self, value):
        kind = self.regression_type
        if kind in (RegressionType.MEAN, RegressionType.MEDIAN):
            raise ValueError("An average regression cannot be inverted")
        if kind == RegressionType.HILL:
            a, b, c, n = self.coefficients
            if n == 0 or value == b:
                raise ValueError("Hill calibration has no inverse root")
            root = (a - value * c) / (value - b)
            if root < 0:
                raise ValueError("Hill calibration has no real inverse root")
            concentration = root ** (1 / n)
        elif kind == RegressionType.POWER:
            mult, power = self.coefficients
            if mult == 0 or power == 0 or value / mult <= 0:
                raise ValueError("Cannot invert this power response")
            concentration = exp(log(value / mult) / power)
        else:
            if kind == RegressionType.WAGNER:
                if value <= 0:
                    raise ValueError("Wagner inversion requires positive response")
                value = log(value)
            a, b, *quadratic = self.coefficients
            c = quadratic[0] if quadratic else 0.0
            if c == 0:
                if b == 0:
                    raise ValueError("Calibration slope is zero")
                concentration = (value - a) / b
                # The vendor's degenerate Wagner branch returns log(x).
            else:
                discriminant = b * b - 4 * c * (a - value)
                if discriminant < 0:
                    raise ValueError("Calibration has no real inverse root")
                roots = sorted(
                    (
                        (-b - sqrt(discriminant)) / 2 / c,
                        (-b + sqrt(discriminant)) / 2 / c,
                    )
                )
                if kind == RegressionType.WAGNER:
                    roots = sorted(exp(root) for root in roots)
                lo, hi = self.x_range
                inside = [r for r in roots if lo <= r <= hi]
                if roots[0] == roots[1]:
                    concentration = roots[0]
                elif len(inside) == 2:
                    raise ValueError(
                        "Calibration has two roots within its concentration range"
                    )
                elif inside:
                    concentration = inside[0]
                elif roots[1] < lo:
                    concentration = roots[1]
                elif roots[0] > hi:
                    concentration = roots[0]
                elif (
                    kind == RegressionType.WAGNER
                    and c * b > 0
                    and roots[0] <= exp(-b / 2 / c)
                ):
                    concentration = roots[1]
                else:
                    concentration = (
                        roots[0] if lo - roots[0] < roots[1] - hi else roots[1]
                    )
        return concentration

    def inverse_response(self, response):
        """Raw regression inversion, including negative roots; invalid results are NaN.

        This corresponds to RegressionManager.FindXValue(..., false). Batch
        concentration reporting applies its separate negative-result policy.
        """
        if not self.is_valid:
            return float("nan")
        try:
            return self._inverse(float(response))
        except (TypeError, ValueError, OverflowError, ZeroDivisionError):
            return float("nan")

    def calculate_concentration(
        self,
        response,
        *,
        dilution_factor=1.0,
        internal_standard_response=None,
        internal_standard_concentration=None,
        standard_addition=False,
    ):
        """Invert the fit, then apply dilution and internal-standard concentration.

        A fit made from response/concentration ratios requires both IS values
        here. Zero/negative dilution follows SCIEX's convention: no correction.
        Ambiguous quadratic roots and negative concentrations are flagged.
        """
        if not self.is_valid:
            return ConcentrationResult(
                None,
                self.issues
                or (
                    _issue(
                        "invalid_calibration", "No calibration function is available."
                    ),
                ),
            )
        try:
            value, dilution = float(response), float(dilution_factor)
            if not isfinite(value) or not isfinite(dilution):
                raise ValueError("Response and dilution must be finite")
            use_is = (
                internal_standard_response is not None
                or internal_standard_concentration is not None
            )
            if use_is:
                if (
                    internal_standard_response is None
                    or internal_standard_concentration is None
                ):
                    raise ValueError(
                        "Both internal standard response and concentration are required"
                    )
                is_response, is_conc = (
                    float(internal_standard_response),
                    float(internal_standard_concentration),
                )
                if (
                    not isfinite(is_response)
                    or is_response <= 0
                    or not isfinite(is_conc)
                    or is_conc <= 0
                ):
                    raise ValueError(
                        "Internal standard response and concentration must be positive"
                    )
                value /= is_response
            if standard_addition:
                value = 0.0
            concentration = self._inverse(value)
            if standard_addition:
                concentration = -concentration
            if dilution > 0:
                concentration *= dilution
            if use_is:
                concentration *= is_conc
            if not isfinite(concentration):
                raise ValueError("Calculated concentration is nonfinite")
            if concentration < 0:
                return ConcentrationResult(
                    None,
                    (
                        _issue(
                            "negative_concentration",
                            "Calculated concentration is below zero.",
                        ),
                    ),
                )
            return ConcentrationResult(concentration)
        except (TypeError, ValueError, OverflowError, ZeroDivisionError) as error:
            return ConcentrationResult(
                None, (_issue("concentration_unavailable", str(error)),)
            )


def calibration_weights(x, y, weighting=WeightingType.NONE, custom_weights=None):
    """SCIEX inverse/log weighting, including finite near-zero limits."""
    x, y = _xy(x, y)
    kind = WeightingType(weighting)
    if kind == WeightingType.CUSTOM:
        weights = np.asarray(custom_weights, dtype=float)
        if (
            weights.shape != x.shape
            or not np.all(np.isfinite(weights))
            or np.any(weights <= 0)
        ):
            raise ValueError("Custom weights must be aligned, finite and positive")
        return weights
    if custom_weights is not None:
        raise ValueError("Custom weights require CUSTOM weighting")
    if kind == WeightingType.NONE:
        return np.ones(len(x))
    values = (
        x
        if kind
        in (WeightingType.INVERSE_X, WeightingType.INVERSE_X2, WeightingType.LOG_X)
        else y
    )
    epsilon = (
        1e-5
        if kind
        in (WeightingType.INVERSE_X, WeightingType.INVERSE_X2, WeightingType.LOG_X)
        else 1e-8
    )
    if kind in (WeightingType.LOG_X, WeightingType.LOG_Y):
        if np.any(values < -epsilon):
            raise ValueError(
                "Negative values are incompatible with logarithmic weighting"
            )
        return np.abs(np.log(np.maximum(values, epsilon)))
    safe = np.maximum(np.abs(values), epsilon)
    return (
        1 / safe / safe
        if kind in (WeightingType.INVERSE_X2, WeightingType.INVERSE_Y2)
        else 1 / safe
    )


def _hill_fit(x, y, weights):
    if np.any(x <= 0):
        raise ValueError("Hill regression requires positive concentrations")
    design = np.column_stack((np.ones(len(x)), x, -y))
    initial = np.linalg.solve(design.T @ design, design.T @ (x * y))
    parameters = np.r_[initial, 1.0]
    # Managed CurveFit uses Levenberg–Marquardt with this initialization,
    # damping schedule, absolute chi-square tolerance and iteration limit.
    with np.errstate(divide="ignore"):
        effective_weights = 1 / (1 / np.sqrt(weights)) ** 2

    def terms(p):
        a, b, c, n = p
        with np.errstate(all="ignore"):
            xn = x**n
            denominator = c + xn
            prediction = (a + b * xn) / denominator
            derivatives = np.column_stack(
                (
                    1 / denominator,
                    xn / denominator,
                    -(a + b * xn) / denominator / denominator,
                    np.log(x) * xn * (b * c - a) / denominator / denominator,
                )
            )
        if not np.all(np.isfinite(prediction)) or not np.all(np.isfinite(derivatives)):
            raise ValueError("Hill curve fitting produced an invalid trial")
        residual = y - prediction
        alpha = np.zeros((4, 4))
        beta = np.zeros(4)
        chi = 0.0
        for i in range(len(x)):
            for j in range(4):
                weighted = derivatives[i, j] * effective_weights[i]
                for k in range(j + 1):
                    alpha[j, k] += weighted * derivatives[i, k]
                beta[j] += residual[i] * weighted
            chi += residual[i] * residual[i] * effective_weights[i]
        for j in range(1, 4):
            for k in range(j):
                alpha[k, j] = alpha[j, k]
        return alpha, beta, chi

    alpha, beta, chi = terms(parameters)
    damping, close = 0.001, 0
    for iteration in range(1000):
        matrix = alpha.copy()
        for j in range(4):
            matrix[j, j] *= 1 + damping
        trial = parameters + np.linalg.solve(matrix, beta)
        trial_alpha, trial_beta, trial_chi = terms(trial)
        previous = chi
        if trial_chi < chi:
            parameters, alpha, beta, chi = trial, trial_alpha, trial_beta, trial_chi
            damping *= 0.1
        else:
            damping *= 10
        if abs(chi - previous) < 0.001:
            close += 1
        if iteration >= 5 and close >= 2:
            break
    return tuple(parameters)


def fit_calibration(
    concentrations,
    responses,
    regression_type=RegressionType.LINEAR,
    weighting=WeightingType.NONE,
    *,
    custom_weights=None,
):
    """Fit an explicit set of calibrators; invalid inputs return a flagged fit.

    Supported: linear, zero-intercept linear, mean response factor, quadratic,
    power, Wagner, Hill, mean and median. Automatic model/outlier selection
    must be requested separately; this fits exactly the supplied calibrators.
    """
    kind, weighting = RegressionType(regression_type), WeightingType(weighting)
    try:
        x, y = _xy(concentrations, responses)
        minimum = {
            RegressionType.NONE: 0,
            RegressionType.LINEAR: 2,
            RegressionType.LINEAR_THROUGH_ZERO: 1,
            RegressionType.MEAN_RESPONSE: 1,
            RegressionType.QUADRATIC: 3,
            RegressionType.POWER: 2,
            RegressionType.MEAN: 1,
            RegressionType.WAGNER: 3,
            RegressionType.HILL: 4,
            RegressionType.MEDIAN: 1,
        }.get(kind)
        if minimum is None:
            raise ValueError("Hill regression has not been implemented")
        if kind == RegressionType.NONE:
            raise ValueError("No regression was requested")
        if len(x) < minimum:
            raise ValueError(f"This regression requires at least {minimum} calibrators")
        if (
            kind in (RegressionType.MEAN, RegressionType.MEDIAN)
            and weighting != WeightingType.NONE
        ):
            raise ValueError("Mean and median regressions require unweighted data")
        weights = calibration_weights(x, y, weighting, custom_weights)
        total = sum(weights)
        if total == 0:
            raise ValueError("Calibration weights sum to zero")
        xx, yy = x, y
        if kind in (RegressionType.POWER, RegressionType.WAGNER):
            if np.any(x <= 0) or np.any(y <= 0):
                raise ValueError(
                    "Power/Wagner fitting requires positive concentrations and responses"
                )
            xx, yy = np.log(x), np.log(y)
        sx = sum(weights * xx)
        sy = sum(weights * yy)
        sxx = sum(weights * xx * xx)
        sxy = sum(weights * xx * yy)
        if kind == RegressionType.HILL:
            coefficients = _hill_fit(x, y, weights)
        elif kind in (RegressionType.LINEAR, RegressionType.POWER):
            denominator = total * sxx - sx * sx
            if denominator == 0:
                raise ValueError("Degenerate regression equation")
            slope = (total * sxy - sx * sy) / denominator
            intercept = (sxx * sy - sx * sxy) / denominator
            coefficients = (
                (exp(intercept), slope)
                if kind == RegressionType.POWER
                else (intercept, slope)
            )
        elif kind == RegressionType.LINEAR_THROUGH_ZERO:
            if sxx == 0:
                raise ValueError("Degenerate regression equation")
            coefficients = (0.0, sxy / sxx)
        elif kind == RegressionType.MEAN_RESPONSE:
            keep = x != 0
            denominator = sum(weights[keep])
            if denominator == 0:
                raise ValueError("No nonzero calibrator concentrations")
            coefficients = (0.0, sum(weights[keep] * y[keep] / x[keep]) / denominator)
        elif kind in (RegressionType.MEAN, RegressionType.MEDIAN):
            coefficients = (
                float(np.mean(y) if kind == RegressionType.MEAN else np.median(y)),
            )
        else:
            # Follow the managed quadratic elimination order and degeneracy checks.
            sx3, sx4, sx2y = (
                sum(weights * xx**3),
                sum(weights * xx**4),
                sum(weights * xx * xx * yy),
            )
            if sx == 0 or sxx == 0:
                raise ValueError("Degenerate quadratic regression")
            p, q, r = (
                sx / total - sxx / sx,
                sxx / total - sx3 / sx,
                sy / total - sxy / sx,
            )
            u, v, w = sxx / sx - sx3 / sxx, sx3 / sx - sx4 / sxx, sxy / sx - sx2y / sxx
            if p == 0 or u == 0 or q / p - v / u == 0:
                raise ValueError("Degenerate quadratic regression")
            c = (r / p - w / u) / (q / p - v / u)
            b = w / u - c * v / u
            coefficients = ((sy - b * sx - c * sxx) / total, b, c)
        if not all(isfinite(c) for c in coefficients):
            raise ValueError("Nonfinite regression coefficients")
        fit = CalibrationFit(
            kind,
            weighting,
            tuple(float(c) for c in coefficients),
            (float(min(x)), float(max(x))),
            tuple(weights),
        )
        predictions = fit.predict(x)
        sy, sp = sum(weights * y), sum(weights * predictions)
        syy, spp, syp = (
            sum(weights * y * y),
            sum(weights * predictions * predictions),
            sum(weights * y * predictions),
        )
        dy, dp = (
            sqrt(max(0, total * syy - sy * sy)),
            sqrt(max(0, total * spp - sp * sp)),
        )
        correlation = 1.0 if dy == 0 or dp == 0 else (total * syp - sy * sp) / dy / dp
        n = len(y)
        variance = max(0.0, n * sum(y * y) - sum(y) ** 2)
        sd = sqrt(variance * n / (n - 1)) / n if n > 1 else 0.0
        error = y - predictions
        from dataclasses import replace

        return replace(
            fit,
            correlation=float(correlation),
            standard_deviation=float(sd),
            average_error=float(sum(weights * error) / total),
            rms_error=float(sqrt(sum(weights * error * error) / total)),
        )
    except (
        TypeError,
        ValueError,
        OverflowError,
        ZeroDivisionError,
        np.linalg.LinAlgError,
    ) as error:
        return CalibrationFit(
            kind, weighting, issues=(_issue("calibration_failed", str(error)),)
        )


@dataclass(frozen=True)
class QuantitationRecord:
    """One explicit analyte/sample input to recalculation."""

    sample_index: int
    response: float | None
    actual_concentration: float | None = None
    use_for_calibration: bool = False
    dilution_factor: float = 1.0
    internal_standard_response: float | None = None
    internal_standard_concentration: float | None = None
    issues: tuple[ReadIssue, ...] = ()
    integrated_peak: IntegratedPeak | None = None
    area_scale_factor: float = 1.0


@dataclass(frozen=True)
class QuantitationBatch:
    calibration: CalibrationFit
    records: tuple[QuantitationRecord, ...]
    results: tuple[ConcentrationResult, ...]
    calibrator_sample_indices: tuple[int, ...]
    excluded_calibrator_sample_indices: tuple[int, ...] = ()
    calibration_selection: "AutoCalibrationResult | None" = None


def recalculate_quantitation(
    records,
    regression_type=RegressionType.LINEAR,
    weighting=WeightingType.NONE,
    *,
    automatic=False,
    auto_options=None,
    regression_candidates=None,
):
    """Recalculate a compound across samples, retaining one result per input.

    Caller selects calibrators explicitly. Responses are corrected areas or
    heights. Internal-standard ratios are formed for both calibration axes.
    Flagged/invalid calibrators are excluded and receive error results.
    """
    from dataclasses import replace

    records = tuple(records)
    normalized, x, y, calibrators = [], [], [], []
    use_internal_standard = any(
        r.internal_standard_response is not None
        or r.internal_standard_concentration is not None
        for r in records
    )
    for record in records:
        try:
            if any(issue.severity == "error" for issue in record.issues):
                normalized.append(record)
                continue
            if (
                record.response is None
                or not isfinite(record.response)
                or not isfinite(record.dilution_factor)
            ):
                raise ValueError("A finite response and dilution factor are required")
            response = record.response
            concentration = record.actual_concentration
            use_is = (
                record.internal_standard_response is not None
                or record.internal_standard_concentration is not None
            )
            if use_internal_standard and not use_is:
                raise ValueError(
                    "Internal standard values are missing from this ratio-calibrated batch"
                )
            if use_is:
                ir, ic = (
                    record.internal_standard_response,
                    record.internal_standard_concentration,
                )
                if (
                    ir is None
                    or ic is None
                    or not isfinite(ir)
                    or not isfinite(ic)
                    or ir <= 0
                    or ic <= 0
                ):
                    raise ValueError(
                        "Internal standard response and concentration must be positive"
                    )
                response /= ir
                if concentration is not None:
                    concentration /= ic
            if record.use_for_calibration:
                if concentration is None or not isfinite(concentration):
                    raise ValueError("Calibrator concentration is missing or nonfinite")
                if record.dilution_factor > 0:
                    concentration /= record.dilution_factor
                x.append(concentration)
                y.append(response)
                calibrators.append(record.sample_index)
            normalized.append(record)
        except (TypeError, ValueError, ZeroDivisionError) as error:
            normalized.append(
                replace(
                    record,
                    issues=record.issues
                    + (_issue("invalid_quantitation_input", str(error)),),
                )
            )
    selection = None
    excluded = ()
    if automatic or auto_options is not None or regression_candidates is not None:
        from .auto_calibration import fit_automatic_calibration

        selection = fit_automatic_calibration(
            x,
            y,
            regression_type,
            weighting,
            options=auto_options,
            candidates=regression_candidates,
        )
        fit = selection.calibration
        retained = set(selection.used_indices)
        excluded = tuple(si for i, si in enumerate(calibrators) if i not in retained)
        calibrators = [si for i, si in enumerate(calibrators) if i in retained]
        if selection.is_valid:
            normalized = [
                replace(
                    r,
                    issues=r.issues
                    + (
                        ReadIssue(
                            "calibrator_excluded",
                            "Automatic calibration excluded this standard from the fit.",
                            "warning",
                            sample_index=r.sample_index,
                        ),
                    ),
                )
                if r.sample_index in excluded
                else r
                for r in normalized
            ]
    else:
        fit = fit_calibration(x, y, regression_type, weighting)
    results = []
    for record in normalized:
        if any(issue.severity == "error" for issue in record.issues):
            results.append(ConcentrationResult(None, record.issues))
            continue
        result = fit.calculate_concentration(
            record.response,
            dilution_factor=record.dilution_factor,
            internal_standard_response=record.internal_standard_response,
            internal_standard_concentration=record.internal_standard_concentration,
        )
        results.append(replace(result, issues=record.issues + result.issues))
    return QuantitationBatch(
        fit, tuple(normalized), tuple(results), tuple(calibrators), excluded, selection
    )
