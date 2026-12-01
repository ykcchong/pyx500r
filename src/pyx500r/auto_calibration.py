"""SCIEX-derived outlier exclusion, calibration-range search and model selection.

The numerical selection code runs entirely in Python. Source correspondence is
OutlierCalculator and QuantLibrary.Regression.Auto; original binaries supply
independent tests without initializing the application/UI integration classes.
"""

from dataclasses import dataclass
from math import isfinite, isnan, sqrt

import numpy as np

from ._statistics import student_t_pvalue
from .models import ReadIssue
from .processing import _xy
from .quantitation import CalibrationFit, RegressionType, WeightingType, fit_calibration


@dataclass(frozen=True)
class AutoRegressionOptions:
    minimum_correlation: float = 0.98
    accuracy_first_level: float = 0.2
    accuracy_higher_levels: float = 0.15
    cv_first_level: float = 0.2
    cv_higher_levels: float = 0.15
    max_total_outliers: int = 1
    max_outliers_per_level: int = 1
    allow_outside_range: bool = True
    only_statistical_outliers: bool = False
    multiple_starts: bool = True
    expand_both_directions: bool = False

    def __post_init__(self):
        values = (
            self.minimum_correlation,
            self.accuracy_first_level,
            self.accuracy_higher_levels,
            self.cv_first_level,
            self.cv_higher_levels,
        )
        if (
            not all(isfinite(v) and v >= 0 for v in values)
            or self.minimum_correlation > 1
        ):
            raise ValueError(
                "Require finite nonnegative limits and minimum_correlation <= 1"
            )
        if any(
            not isinstance(v, int) or v < 0
            for v in (self.max_total_outliers, self.max_outliers_per_level)
        ):
            raise ValueError("Outlier limits must be nonnegative integers")


def decode_auto_regression_options(stored):
    """Project the serialized QuantMethod options, retaining explicit defaults."""
    if stored is None:
        return AutoRegressionOptions(), None
    if not isinstance(stored, dict):
        raise ValueError(
            "Stored automatic regression options are not a field dictionary"
        )
    mapping = {
        "minimum_correlation": "MinimumCorrelation",
        "accuracy_first_level": "MaximumAccuracyErrorForFirstLevel",
        "accuracy_higher_levels": "MaximumAccuracyErrorForHigherLevels",
        "cv_first_level": "MaximumCVForFirstLevel",
        "cv_higher_levels": "MaximumCVForHigherLevels",
        "max_total_outliers": "MaximumTotalOutliers",
        "max_outliers_per_level": "MaxOutliersAtOneLevel",
        "allow_outside_range": "AllowAdditionalOutliersOutsideRange",
        "only_statistical_outliers": "OnlyRemoveStatisticalOutliers",
        "multiple_starts": "UseMultipleStartTest",
        "expand_both_directions": "AlwaysExpandInBothDirectionsTest",
    }
    required = set(mapping.values()) - {"MaximumTotalOutliers"}
    if not required <= stored.keys():
        raise ValueError(
            "Stored automatic regression options have missing required fields"
        )
    options = AutoRegressionOptions(
        **{key: stored.get(field, 0) for key, field in mapping.items()}
    )
    kinds, weights = stored.get("RegressionTypes"), stored.get("WeightingTypes")

    def enum_value(value):
        return value.get("value__") if isinstance(value, dict) else value

    if kinds is None or not len(kinds):
        return options, None
    if weights is None or len(kinds) != len(weights):
        raise ValueError("Stored model and weighting lists have different lengths")
    return options, tuple(
        (RegressionType(enum_value(k)), WeightingType(enum_value(w)))
        for k, w in zip(kinds, weights)
    )


@dataclass(frozen=True)
class AutoCalibrationResult:
    calibration: CalibrationFit
    used_indices: tuple[int, ...] = ()
    excluded_indices: tuple[int, ...] = ()
    input_levels: int = 0
    start_used_level: int = 0
    end_used_level: int = 0
    start_used_concentration: float = 0.0
    end_used_concentration: float = 0.0
    num_outliers: int = 0
    issues: tuple[ReadIssue, ...] = ()

    @property
    def is_valid(self):
        return self.calibration.is_valid and not any(
            i.severity == "error" for i in self.issues
        )


@dataclass(frozen=True)
class _Point:
    x: float
    y: float
    original: int
    level: int = -1
    weight: float = 0.0


@dataclass(frozen=True)
class _Points:
    points: tuple[_Point, ...]
    start: int
    end: int

    @property
    def levels(self):
        return {p.level for p in self.points}

    @property
    def first(self):
        return min(self.levels, default=-1)

    @property
    def last(self):
        return max(self.levels, default=-1)

    def count(self, level):
        return sum(p.level == level for p in self.points)

    def excluded(self, level):
        return self.start <= level <= self.end and not self.count(level)

    def excluded_range(self, start, end):
        return all(self.excluded(level) for level in range(start, end + 1))

    def subset(self, start, end, previous=None):
        return _Points(
            tuple(
                p
                for p in self.points
                if start <= p.level <= end
                and (
                    previous is None
                    or not previous.excluded(p.level)
                    or (
                        not previous.excluded_range(start, p.level)
                        and not previous.excluded_range(p.level, end)
                    )
                )
            ),
            start,
            end,
        )


@dataclass(frozen=True)
class _Fit:
    points: tuple[_Point, ...]
    calibration: CalibrationFit
    signed_error: float = float("nan")
    valid: bool = False

    @property
    def error(self):
        return abs(self.signed_error)


def _fit(points, kind, weighting):
    if len(points) < 3:
        return _Fit(points, CalibrationFit(kind, weighting))
    curve = fit_calibration(
        [p.x for p in points],
        [p.y for p in points],
        kind,
        weighting,
        custom_weights=[p.weight for p in points]
        if weighting == WeightingType.CUSTOM
        else None,
    )
    if not curve.is_valid:
        return _Fit(points, curve)
    worst = float("nan")
    for p in points:
        inverse = curve.inverse_response(p.y)
        error = 100 * inverse / p.x / 100 - 1 if p.x != 0 else float("nan")
        if isnan(error):
            return _Fit(points, curve)
        if isnan(worst) or abs(error) > abs(worst):
            worst = error
    return _Fit(points, curve, worst, True)


def _remove_worst(
    previous, kind, weighting, valid, removable, statistical, confidence=0.95
):
    candidates, accepted = [], []
    for index in range(len(previous.points)):
        if removable is not None and not removable(previous, index):
            continue
        trial = _fit(
            previous.points[:index] + previous.points[index + 1 :], kind, weighting
        )
        if not trial.valid:
            continue
        candidates.append(trial)
        if valid(trial):
            accepted.append(trial)
    pool = accepted or candidates
    if not pool:
        return None
    pool.sort(key=lambda candidate: candidate.error)
    best = pool[0]
    if not statistical:
        return best
    if len(pool) < 3:
        return None
    other = [p.signed_error for p in pool[1:]]
    total, squares = sum(other), sum(v * v for v in other)
    deviation = sqrt(abs(squares - total * total / len(other)) / (len(other) - 1))
    if deviation == 0:
        return None
    probability = student_t_pvalue(
        (best.signed_error - total / len(other)) / deviation, len(other) - 1
    )
    return None if 1 - probability / 2 < confidence else best


def _exclude(
    points,
    kind,
    weighting,
    max_remove,
    valid,
    removable=None,
    statistical=False,
    confidence=0.95,
):
    result = _fit(points, kind, weighting)
    removed = 0
    while not valid(result):
        if removed == max_remove:
            return None
        result = _remove_worst(
            result, kind, weighting, valid, removable, statistical, confidence
        )
        if result is None:
            return None
        removed += 1
    return result


def fit_with_outlier_exclusion(
    concentrations,
    responses,
    regression_type=RegressionType.LINEAR,
    weighting=WeightingType.NONE,
    *,
    max_remove=-1,
    required_accuracy=0.3,
    minimum_correlation=0.98,
    confidence=0.95,
    only_statistical=True,
    custom_weights=None,
):
    """RawXYProcessing outlier exclusion, retaining original input indices.

    Stops at the first acceptable fit. Statistical selection compares the best
    leave-one-out signed accuracy with the other candidate fits, not residual
    z-scores. A failed search returns a flagged result, never a fallback curve.
    """
    if (
        not 0 < required_accuracy < 1
        or not 0 <= minimum_correlation <= 1
        or not 0.5 < confidence < 1
        or not isinstance(max_remove, int)
        or max_remove < -1
    ):
        raise ValueError("Invalid outlier-exclusion configuration")
    kind, weighting = RegressionType(regression_type), WeightingType(weighting)
    try:
        x, y = _xy(concentrations, responses)
        if weighting == WeightingType.CUSTOM:
            from .quantitation import calibration_weights

            weights = calibration_weights(x, y, weighting, custom_weights)
        else:
            if custom_weights is not None:
                raise ValueError("Custom weights require CUSTOM weighting")
            weights = np.zeros(len(x))
        points = tuple(
            _Point(float(a), float(b), i, weight=float(weights[i]))
            for i, (a, b) in enumerate(zip(x, y))
        )
        valid = lambda r: (
            r.valid
            and r.error <= required_accuracy
            and abs(r.calibration.correlation) >= minimum_correlation
        )
        result = _exclude(
            points,
            kind,
            weighting,
            max_remove,
            valid,
            statistical=only_statistical,
            confidence=confidence,
        )
        if result is None:
            raise ValueError(
                "No acceptable calibration after permitted outlier exclusion"
            )
        used = tuple(sorted(p.original for p in result.points))
        return AutoCalibrationResult(
            result.calibration,
            used,
            tuple(i for i in range(len(x)) if i not in used),
            num_outliers=len(x) - len(used),
        )
    except (TypeError, ValueError, OverflowError, ZeroDivisionError) as error:
        issue = ReadIssue("automatic_calibration_failed", str(error))
        return AutoCalibrationResult(
            CalibrationFit(kind, weighting, issues=(issue,)), issues=(issue,)
        )


@dataclass(frozen=True)
class _Summary:
    fit: _Fit
    points: _Points
    valid: bool
    accuracy_first: float = float("nan")
    accuracy_higher: float = float("nan")
    cv_first: float = 0.0
    cv_higher: float = 0.0

    @property
    def error(self):
        return max(abs(self.accuracy_first), abs(self.accuracy_higher))


def _summary(fit, start, end):
    points = _Points(fit.points, start, end)
    valid = fit.valid and len(points.levels) >= 3
    if valid:
        valid = bool(
            fit.calibration.predict(min(p.x for p in fit.points))
            < fit.calibration.predict(max(p.x for p in fit.points))
        )
    first = higher = float("nan")
    if valid:
        for p in points.points:
            error = (
                100 * fit.calibration.inverse_response(p.y) / p.x / 100 - 1
                if p.x != 0
                else float("nan")
            )
            if isnan(error):
                valid = False
                break
            if p.level == points.first:
                if isnan(first) or abs(error) > abs(first):
                    first = error
            elif isnan(higher) or abs(error) > abs(higher):
                higher = error
    cv_first = cv_higher = float("nan")
    for level in range(start, end + 1):
        group = [p for p in points.points if p.level == level]
        if len(group) < 2:
            continue
        inverse = [fit.calibration.inverse_response(p.y) for p in group]
        inverse = [v for v in inverse if not isnan(v)]
        if len(inverse) < 2:
            continue
        total = sum(inverse)
        mean = total / len(inverse)
        if abs(mean) < 1e-6:
            continue
        cv = (
            sqrt(
                abs(sum(v * v for v in inverse) - total * total / len(inverse))
                / (len(inverse) - 1)
            )
            / mean
        )
        if level == points.first:
            if isnan(cv_first) or cv > cv_first:
                cv_first = cv
        elif isnan(cv_higher) or cv > cv_higher:
            cv_higher = cv
    return _Summary(
        fit,
        points,
        valid,
        first,
        higher,
        0 if isnan(cv_first) else cv_first,
        0 if isnan(cv_higher) else cv_higher,
    )


def _better(first, second):
    if first is None or not first.valid:
        return False
    if second is None or not second.valid:
        return True
    a, b = first.points, second.points
    return len(a.points) > len(b.points) or (
        len(a.points) >= len(b.points)
        and (
            a.last - a.first > b.last - b.first
            or (a.last - a.first >= b.last - b.first and first.error < second.error)
        )
    )


class _Search:
    def __init__(self, points, kind, weighting, options):
        self.all = points
        self.kind = kind
        self.weighting = weighting
        self.options = options
        self.cache = {}

    def regress(self, points, start=False):
        key = (
            points.start,
            points.end,
            tuple(p.original for p in points.points),
            start,
        )
        if key in self.cache:
            return self.cache[key]

        def valid(fit):
            result = _summary(fit, points.start, points.end)
            o = self.options
            factor = 2 if start else 1
            return (
                result.valid
                and result.fit.calibration.correlation
                >= o.minimum_correlation * (0.9 if start else 1)
                and result.cv_first <= o.cv_first_level * factor
                and result.cv_higher <= o.cv_higher_levels * factor
                and abs(result.accuracy_first) <= o.accuracy_first_level * factor
                and abs(result.accuracy_higher) <= o.accuracy_higher_levels * factor
            )

        def removable(fit, index):
            current = _Points(fit.points, points.start, points.end)
            level = fit.points[index].level
            total, remaining = self.all.count(level), current.count(level)
            return remaining - 1 >= total - self.options.max_outliers_per_level and (
                remaining != 1
                or (
                    (level <= current.first or not current.excluded(level - 1))
                    and (level >= current.last or not current.excluded(level + 1))
                )
            )

        fit = _exclude(
            points.points,
            RegressionType.LINEAR_THROUGH_ZERO if start else self.kind,
            self.weighting,
            min(self.options.max_total_outliers, len(points.points) - 3),
            valid,
            removable,
            self.options.only_statistical_outliers,
        )
        result = _summary(fit, points.start, points.end) if fit is not None else None
        self.cache[key] = result
        return result

    def much_better(self, first, second):
        if first is None or not first.valid:
            return False
        if second is None or not second.valid:
            return True
        if first.error < 0.05:
            if second.error > 0.2:
                return True
        elif first.error < 0.1:
            if first.error < second.error - 0.15:
                return True
        elif first.error < second.error - 0.1:
            return True
        return (
            second.fit.calibration.correlation <= self.options.minimum_correlation
            and 1 - first.fit.calibration.correlation
            < (1 - second.fit.calibration.correlation) / 5
        )

    def starting(self):
        if not self.options.allow_outside_range:
            return [self.all] if self.all.points else []
        starts = []
        best = None
        width = 4
        while width >= 3 and not starts:
            for i in range(self.all.end + 2 - width):
                points = self.all.subset(i, i + width - 1)
                if self.options.multiple_starts:
                    result = self.regress(points)
                    if result is not None:
                        starts.append(result.points)
                else:
                    result = self.regress(points, True)
                    if (
                        result is None
                        or self.regress(points) is None
                        or self.much_better(best, result)
                    ):
                        continue
                    if self.much_better(result, best):
                        starts = [result.points]
                        best = result
                    elif abs(
                        best.points.start
                        + best.points.end
                        - self.all.start
                        - self.all.end
                    ) > abs(
                        result.points.start
                        + result.points.end
                        - self.all.start
                        - self.all.end
                    ):
                        starts = [result.points]
                        best = result
            width -= 1
        return starts

    def lower(self, points):
        if points.start == 0 or (
            points.excluded(points.start) and points.excluded(points.start + 1)
        ):
            return None
        return self.all.subset(points.start - 1, points.end, points)

    def higher(self, points):
        if points.end == self.all.end or (
            points.excluded(points.end - 1) and points.excluded(points.end)
        ):
            return None
        return self.all.subset(points.start, points.end + 1, points)

    def expand(self, points, lower_first):
        if not self.options.expand_both_directions:
            result = self.lower(points) if lower_first else None
            if result is None:
                result = self.higher(points)
            if result is None:
                result = self.lower(points)
            return result
        low, high = self.lower(points), self.higher(points)
        if low is None:
            return high
        if high is None:
            return low
        return low if _better(self.regress(low), self.regress(high)) else high

    def run(self):
        best = None
        for initial in self.starting():
            points = self.all.subset(initial.start, initial.end)
            previous = points
            local = None
            lower = True
            while points is not None:
                candidate = self.regress(points)
                if _better(local, candidate):
                    points = _Points(previous.points, points.start, points.end)
                else:
                    local = candidate
                previous = points
                points = self.expand(points, lower)
                lower = not lower
            if _better(local, best):
                best = local
        return best


def fit_automatic_calibration(
    concentrations,
    responses,
    regression_type=RegressionType.LINEAR,
    weighting=WeightingType.NONE,
    *,
    options=None,
    candidates=None,
):
    """QuantLibrary automatic range/outlier search and ordered model selection.

    Candidates are explicit (RegressionType, WeightingType) pairs. The first
    model spanning every input concentration level wins; otherwise prefer a
    valid model strictly extending the selected level range. Caller data and
    exclusion flags are never mutated.
    """
    options = options or AutoRegressionOptions()
    if not isinstance(options, AutoRegressionOptions):
        raise TypeError("options must be AutoRegressionOptions")
    models = tuple(
        (RegressionType(k), WeightingType(w))
        for k, w in (candidates or [(regression_type, weighting)])
    )
    kind, weight = models[0]
    try:
        x, y = _xy(concentrations, responses)
        if any(w == WeightingType.CUSTOM for _, w in models):
            raise ValueError("Automatic level search does not support custom weights")
        # List.Sort compares concentration only; input indices survive sorting.
        ordered = sorted(range(len(x)), key=lambda i: x[i])
        points = []
        level = 0
        for i in ordered:
            if points and x[i] - points[-1].x >= max(1e-6, 1e-6 * x[i]):
                level += 1
            points.append(_Point(float(x[i]), float(y[i]), i, level))
        all_points = _Points(
            tuple(points), 0 if points else -1, level if points else -1
        )
        selected = None
        for kind, weight in models:
            result = _Search(all_points, kind, weight, options).run()
            if selected is None or (
                result is not None
                and result.valid
                and (
                    not selected.valid
                    or (
                        selected.points.first >= result.points.first
                        and selected.points.last <= result.points.last
                        and result.points.last - result.points.first
                        > selected.points.last - selected.points.first
                    )
                )
            ):
                selected = result
            if (
                result is not None
                and result.points.first == 0
                and result.points.last == level
            ):
                break
        if selected is None or not selected.valid:
            raise ValueError("No acceptable calibration range/model was found")
        used = tuple(sorted(p.original for p in selected.points.points))
        first, last = selected.points.first, selected.points.last
        count = (
            sum(first <= p.level <= last for p in points)
            if options.allow_outside_range
            else len(points)
        )
        return AutoCalibrationResult(
            selected.fit.calibration,
            used,
            tuple(i for i in range(len(x)) if i not in used),
            len(all_points.levels),
            first,
            last,
            next(p.x for p in points if p.level == first),
            next(p.x for p in points if p.level == last),
            count - len(used),
        )
    except (TypeError, ValueError, OverflowError, ZeroDivisionError) as error:
        issue = ReadIssue("automatic_calibration_failed", str(error))
        return AutoCalibrationResult(
            CalibrationFit(kind, weight, issues=(issue,)), issues=(issue,)
        )
