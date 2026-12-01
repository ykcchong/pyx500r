"""Chromatographic integration corresponding to SCIEX Manual and MQL finders.

Areas use x-axis units (intensity × minutes for a minute axis). Unit conversion
belongs to the quantitation workflow. Stored-method replay exposes the workflow
scale separately in IntegrationResult.area_scale_factor.
"""

from dataclasses import dataclass
from math import isfinite, sqrt

import numpy as np

from .models import ReadIssue
from .processing import _xy, baseline_subtract


@dataclass(frozen=True)
class IntegratedPeak:
    retention_time: float
    area: float
    height: float
    start_rt: float
    start_y: float
    end_rt: float
    end_y: float
    apex_rt: float
    apex_y: float
    half_height_start_rt: float
    half_height_end_rt: float
    noise: float = -1.0


@dataclass(frozen=True)
class IntegrationResult:
    peaks: tuple[IntegratedPeak, ...] = ()
    issues: tuple[ReadIssue, ...] = ()
    area_scale_factor: float = 1.0

    @property
    def is_good(self):
        return not any(i.severity == "error" for i in self.issues)


def _validate(x, y):
    x, y = _xy(x, y)
    if np.any(np.diff(x) <= 0):
        raise ValueError("Chromatogram times must be strictly increasing")
    return x, y


def _peak(x, y, start, end, start_y, end_y):
    if not len(x):
        middle = (start + end) / 2
        return IntegratedPeak(
            middle, 0, 0, start, start_y, end, end_y, middle, 0, middle, middle
        )
    left = max(0, min(len(x) - 1, int(np.searchsorted(x, start, side="right")) - 1))
    right = max(0, min(len(x) - 1, int(np.searchsorted(x, end, side="left"))))
    if start == end:
        apex_y = float(np.interp(start, x, y))
        height, area, apex, rt = apex_y - (start_y + end_y) / 2, 0.0, start, start
    else:
        if left >= right:
            raise ValueError("Peak is too narrow or outside the chromatogram")
        slope = (end_y - start_y) / (end - start)
        intercept = start_y - slope * start
        area, height, apex_y, apex = 0.0, 0.0, 0.0, start
        for i in range(left, right):
            a = start if i == left else x[i]
            b = end if i == right - 1 else x[i + 1]
            segment_slope = (y[i + 1] - y[i]) / (x[i + 1] - x[i])
            segment_intercept = y[i] - segment_slope * x[i]
            ya = segment_slope * a + segment_intercept if i == left else y[i]
            yb = segment_slope * b + segment_intercept if i == right - 1 else y[i + 1]
            ba, bb = slope * a + intercept, slope * b + intercept
            if i == left or ya > apex_y:
                apex, apex_y = a, ya
            if i == left or ya - ba > height:
                height = ya - ba
            if i == right - 1:
                if yb > apex_y:
                    apex, apex_y = b, yb
                height = max(height, yb - bb)
            if a != b:
                crossing = (
                    (intercept - segment_intercept) / (segment_slope - slope)
                    if segment_slope != slope
                    else float("inf")
                )
                if a <= crossing <= b:
                    area += 0.5 * (crossing - a) * (ya - ba) + 0.5 * (b - crossing) * (
                        yb - bb
                    )
                else:
                    area += 0.5 * (b - a) * (ya - ba + yb - bb)
        # HigherPoint/LowerPoint include exact matches in the reference.
        indices = (x >= start) & (x <= end)
        corrected = y[indices] - (slope * x[indices] + intercept)
        keep = corrected > height * 0.5
        weights = corrected[keep] - height * 0.5
        rt = (
            float(sum(x[indices][keep] * weights) / sum(weights))
            if sum(weights) != 0
            else (start + end) / 2
        )
    apex_index = left + int(np.argmax(y[left : right + 1]))
    half = apex_y - height * 0.5
    half_left, half_right = x[left], x[right]

    def interpolate(i):
        return (
            (x[i] + x[i + 1]) / 2
            if y[i] == y[i + 1]
            else x[i] + (half - y[i]) * (x[i + 1] - x[i]) / (y[i + 1] - y[i])
        )

    for i in range(left + 1, apex_index + 1):
        if y[i - 1] <= half <= y[i]:
            half_left = interpolate(i - 1)
            break
    for i in range(right - 1, apex_index - 1, -1):
        if y[i] >= half >= y[i + 1]:
            half_right = interpolate(i)
            break
    return IntegratedPeak(
        *map(
            float,
            (
                rt,
                area,
                height,
                start,
                start_y,
                end,
                end_y,
                apex,
                apex_y,
                half_left,
                half_right,
            ),
        )
    )


def integrate_manual(times, intensities, start_rt, end_rt, *, start_y=None, end_y=None):
    """Integrate a user-defined line baseline with interpolated endpoints."""
    try:
        x, y = _validate(times, intensities)
        if not isfinite(start_rt) or not isfinite(end_rt) or start_rt > end_rt:
            raise ValueError("Peak bounds must be finite and ordered")
        sy = (
            float(np.interp(start_rt, x, y))
            if start_y is None and len(x)
            else float(start_y or 0)
        )
        ey = (
            float(np.interp(end_rt, x, y))
            if end_y is None and len(x)
            else float(end_y or 0)
        )
        if not isfinite(sy) or not isfinite(ey):
            raise ValueError("Baseline endpoints must be finite")
        return IntegrationResult((_peak(x, y, start_rt, end_rt, sy, ey),))
    except (TypeError, ValueError, IndexError) as error:
        return IntegrationResult(issues=(ReadIssue("integration_failed", str(error)),))


def integrate_mql(
    times,
    intensities,
    *,
    baseline_half_window=0.0,
    noise_fraction=0.5,
    split_points=2,
    min_width_points=3,
    version=2,
):
    """MQL v1/v2 automatic peak boundaries, splitting, merging and integration.

    Parameters must be chosen for the acquisition/method; defaults do not
    imply that a qsession's stored integration settings have been reproduced.
    """
    try:
        x, y = _validate(times, intensities)
        if (
            not isfinite(baseline_half_window)
            or baseline_half_window < 0
            or not 0 <= noise_fraction <= 1
        ):
            raise ValueError("Invalid baseline or noise parameters")
        if (
            split_points < 0
            or min_width_points <= 0
            or int(split_points) != split_points
            or int(min_width_points) != min_width_points
            or version not in (1, 2)
        ):
            raise ValueError(
                "Require nonnegative integer split_points, positive integer min_width_points and MQL version 1 or 2"
            )
        width = 1 if version == 2 else min_width_points
        if len(x) <= width:
            return IntegrationResult()
        corrected = (
            baseline_subtract(x, y, baseline_half_window) if baseline_half_window else y
        )
        ordered = np.sort(corrected)
        fraction = noise_fraction
        cutoff = ordered[min(len(y) - 1, int(fraction * len(y)))]
        for _ in range(3):
            if abs(cutoff) >= 1e-8:
                break
            fraction = (fraction + 1) / 2
            cutoff = ordered[min(len(y) - 1, int(fraction * len(y)))]
        subset = corrected[corrected <= cutoff]
        total, squares, count = sum(subset), sum(subset * subset), len(subset)
        threshold = (
            total / count + 2 * sqrt(max(0, (squares - total * total / count) / count))
            if count
            else 0
        )
        boundaries = []

        def add_one(start, end, sy, ey):
            while end - start >= width:
                slope = (ey - sy) / (x[end] - x[start])
                intercept = sy - slope * x[start]
                values = y[start : end + 1] - (slope * x[start : end + 1] + intercept)
                invalid = np.flatnonzero(values < -1e-6)
                if not len(invalid):
                    boundaries.append([start, end, float(sy), float(ey)])
                    return
                if start + invalid[-1] < start + int(np.argmax(values)):
                    start += 1
                    sy = y[start]
                else:
                    end -= 1
                    ey = y[end]

        i = 0
        while i < len(x):
            if corrected[i] <= threshold:
                i += 1
                continue
            start = i
            while i < len(x) and corrected[i] > threshold:
                i += 1
            end = i - 1
            while start > 0 and y[start - 1] < y[start]:
                start -= 1
            while start < len(x) - 1 and y[start] > y[start + 1]:
                start += 1
            while end < len(x) - 1 and y[end] > y[end + 1]:
                end += 1
            while end > 0 and y[end - 1] < y[end]:
                end -= 1
            if end - start >= width and x[start] != x[end]:
                slope = (y[end] - y[start]) / (x[end] - x[start])
                intercept = y[start] - slope * x[start]
                before = after = -1
                for j in range(start + 1, end):
                    if (y[j - 1] > y[j] and y[j + 1] >= y[j]) or (
                        y[j - 1] >= y[j] and y[j + 1] > y[j]
                    ):
                        k = j
                        while k > start and y[k - 1] >= y[k]:
                            k -= 1
                        if before < j - k - 1:
                            before, after = j - k - 1, -1
                        k = j
                        while k < end and y[k + 1] >= y[k]:
                            k += 1
                        after = max(after, k - j - 1)
                        if (
                            before >= split_points
                            and after >= split_points
                            and j - start >= width
                        ):
                            add_one(
                                start,
                                j,
                                slope * x[start] + intercept,
                                slope * x[j] + intercept,
                            )
                            start, before, after = j, -1, -1
                add_one(
                    start, end, slope * x[start] + intercept, slope * x[end] + intercept
                )
            i += 1
        if version == 2:
            merged = []
            for current in boundaries:
                if (
                    merged
                    and merged[-1][1] == current[0]
                    and (
                        merged[-1][1] - merged[-1][0] < min_width_points
                        or current[1] - current[0] < min_width_points
                    )
                ):
                    merged[-1][1], merged[-1][3] = current[1], current[3]
                else:
                    merged.append(current)
            boundaries = [b for b in merged if b[1] - b[0] >= min_width_points]
        peaks = tuple(_peak(x, y, x[a], x[b], sy, ey) for a, b, sy, ey in boundaries)
        if version == 2:
            peaks = tuple(p for p in peaks if p.area >= 0 and p.height >= 0)
        return IntegrationResult(peaks)
    except (TypeError, ValueError, IndexError, ZeroDivisionError) as error:
        return IntegrationResult(issues=(ReadIssue("integration_failed", str(error)),))


def integrate_method(
    times,
    intensities,
    parameters,
    *,
    use_centroid_rt=True,
    step_size=None,
    area_scale_factor=None,
    counts_conversion_factor=None,
):
    """Replay stored manual/MQL settings with smoothing, RT and peak filtering.

    Areas remain in x-axis units; the result exposes the workflow's scaling
    separately (60 for ordinary minute-axis quantitation). Unsupported method
    families or dynamic RT updates return issues instead of an approximate peak.
    """
    from .signal_processing import smooth_quantitation_trace
    from dataclasses import replace

    try:
        x, y = _validate(times, intensities)
        if not isinstance(parameters, dict):
            raise ValueError("Stored integration parameters are unavailable")
        if parameters.get("fIsIntactQuant", False):
            raise ValueError("Intact mass reconstruction is not implemented")
        if parameters.get("fUpdateRT", 0) != 0:
            raise ValueError(
                "Dynamic/group RT updates require additional method context"
            )
        scale = 60.0 if area_scale_factor is None else float(area_scale_factor)
        if not isfinite(scale) or scale <= 0:
            raise ValueError("area_scale_factor must be finite and positive")
        if parameters.get("fForceNoPeak", False):
            return IntegrationResult(area_scale_factor=scale)
        if not len(y):
            return IntegrationResult(area_scale_factor=scale)
        required = ("fSmoothingType", "fSmoothingHalfWindow")
        if any(key not in parameters for key in required):
            raise ValueError("Stored smoothing parameters are incomplete")
        x, y = smooth_quantitation_trace(
            x,
            y,
            parameters["fSmoothingType"],
            parameters["fSmoothingHalfWindow"],
            step_size=step_size,
        )
        if parameters.get("fManuallyIntegrated", False):
            fields = ("fManualXStart", "fManualXEnd", "fManualYStart", "fManualYEnd")
            if any(key not in parameters for key in fields):
                raise ValueError("Stored manual integration bounds are incomplete")
            result = integrate_manual(
                x,
                y,
                parameters["fManualXStart"],
                parameters["fManualXEnd"],
                start_y=parameters["fManualYStart"],
                end_y=parameters["fManualYEnd"],
            )
            return replace(result, area_scale_factor=scale)
        fields = (
            "fBaselineSubHalfWindow",
            "fNoiseFrequencyFraction",
            "fPeakSplittingFactor",
            "fMinimumWidth",
            "fMinimumHeight",
            "fExpectedRT",
            "fRTHalfWindow",
            "fReportLargest",
        )
        if any(key not in parameters for key in fields):
            raise ValueError("Stored method is not a complete supported MQL method")
        result = integrate_mql(
            x,
            y,
            baseline_half_window=parameters["fBaselineSubHalfWindow"],
            noise_fraction=parameters["fNoiseFrequencyFraction"],
            split_points=parameters["fPeakSplittingFactor"],
            min_width_points=parameters["fMinimumWidth"],
            version=parameters.get("fVersion", 1),
        )
        if not result.is_good:
            return replace(result, area_scale_factor=scale)
        expected = float(parameters["fExpectedRT"])
        half = float(parameters["fRTHalfWindow"])
        minimum = float(parameters["fMinimumHeight"])
        if not all(isfinite(v) for v in (expected, half, minimum)) or half < 0:
            raise ValueError("Invalid stored retention-time or height limits")
        candidates = []
        for peak in result.peaks:
            rt = peak.retention_time if use_centroid_rt else peak.apex_rt
            width = int(np.searchsorted(x, peak.end_rt)) - int(
                np.searchsorted(x, peak.start_rt)
            )
            if (
                parameters.get("fRetentionTimeMode", 0) == 0
                and abs(rt - expected) > half
            ):
                continue
            if peak.height < minimum or width < parameters["fMinimumWidth"]:
                continue
            candidates.append(peak)
        if not candidates:
            return IntegrationResult(area_scale_factor=scale)
        if parameters["fReportLargest"]:
            chosen = max(candidates, key=lambda p: p.area)
        else:
            chosen = min(
                candidates,
                key=lambda p: abs(
                    (p.retention_time if use_centroid_rt else p.apex_rt) - expected
                ),
            )
        from .quantitation_noise import default_noise_regions, quantitation_noise

        algorithm = parameters.get(
            "signalToNoiseAlgorithm", parameters.get("fSignalToNoiseAlgorithm", 0)
        )
        algorithm = int(
            algorithm.get("value__") if isinstance(algorithm, dict) else algorithm
        )
        if algorithm in (3, 4):
            raise ValueError("Blank-sample noise requires batch context")
        regions = parameters.get("fNoiseRegions")
        if (
            regions is None
            and algorithm in (5, 6)
            and parameters.get("noiseRegion0Begin", -1) != -1
        ):
            regions = [(parameters["noiseRegion0Begin"], parameters["noiseRegion0End"])]
        if algorithm in (1, 2) or not regions:
            regions = default_noise_regions(chosen, algorithm, expected)
        elif isinstance(regions[0], dict):
            regions = [
                (r.get("_startX", r.get("StartX")), r.get("_endX", r.get("EndX")))
                for r in regions
            ]
        smoothing_type = int(parameters["fSmoothingType"])
        noise = quantitation_noise(
            x,
            y,
            chosen,
            algorithm=algorithm,
            noise_fraction=parameters["fNoiseFrequencyFraction"],
            noise_regions=regions,
            smoothing_width=0
            if smoothing_type == 0
            else parameters["fSmoothingHalfWindow"],
            scale_profile=smoothing_type == 2,
            counts_conversion_factor=counts_conversion_factor,
        )
        if not isfinite(noise):
            raise ValueError("Noise calculation did not produce a finite value")
        chosen = replace(chosen, noise=noise)
        threshold = float(
            parameters.get(
                "fSignalToNoiseIntThreshold",
                parameters.get("fSignalToNoiseThreshold", 0),
            )
        )
        if not isfinite(threshold) or threshold < 0:
            raise ValueError("Invalid signal-to-noise threshold")
        if noise > 0 and threshold > 0 and chosen.height / noise < threshold:
            return IntegrationResult(area_scale_factor=scale)
        return IntegrationResult((chosen,), area_scale_factor=scale)
    except (TypeError, ValueError, KeyError, IndexError, OverflowError) as error:
        return IntegrationResult(
            issues=(ReadIssue("method_integration_failed", str(error)),)
        )
