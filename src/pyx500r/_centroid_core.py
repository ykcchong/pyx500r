"""Shared SCIEX-derived reference algorithm, executable as Python or Numba.

Functions registered with Numba remain ordinary Python functions here. This
keeps fallback and compiled behavior on the same source implementation.
"""

import numpy as np

try:
    from numba.extending import register_jitable
except ImportError:

    def register_jitable(function):
        return function


@register_jitable
def step_at(mz, x, model):
    if model[0] == 1:
        return model[1]
    if model[0] == 2:
        return np.sqrt(max(x, 0.0)) * model[1] + model[2]
    index = np.searchsorted(mz, x)
    if 0 < index < len(mz):
        return mz[index] - mz[index - 1]
    return mz[1] - mz[0] if len(mz) > 1 else 1.0


@register_jitable
def frame(mz, intensities, model, half):
    n = len(mz)
    x = np.empty((2 * half + 1) * n + 2 * half, dtype=np.float64)
    y = np.zeros(len(x), dtype=np.float64)
    count = 0
    if n == 0:
        return x[:0], y[:0]
    if half == 1:
        step = step_at(mz, mz[0], model)
        x[count] = mz[0] - step
        count += 1
        current = mz[0]
        previous = current
        refresh = current - 1.0
        for i in range(n - 1):
            if current >= refresh:
                step = step_at(mz, current, model)
                refresh = current + step
            if current - step > previous + step / 2.0:
                x[count] = current - step
                count += 1
            x[count] = current
            y[count] = intensities[i]
            count += 1
            previous = current
            current = mz[i + 1]
            if current - step > previous + step / 2.0:
                previous += step
                x[count] = previous
                count += 1
        step = step_at(mz, current, model)
        if current - step > previous + step / 2.0:
            x[count] = current - step
            count += 1
        x[count] = current
        y[count] = intensities[-1]
        count += 1
        x[count] = current + step_at(mz, current, model)
        count += 1
    else:
        for i in range(n):
            previous = x[count - 1] if count else 0.0
            position = mz[i]
            step = step_at(mz, position, model)
            inserted = 0
            for j in range(half):
                position -= step
                step = step_at(mz, position, model)
                if count and position < previous + step / 2.0:
                    position += step
                    break
                inserted += 1
            for j in range(inserted):
                x[count] = position
                count += 1
                position += step_at(mz, position, model)
            x[count] = mz[i]
            y[count] = intensities[i]
            count += 1
            position = mz[i]
            step = step_at(mz, position, model)
            for j in range(half):
                position += step
                step = step_at(mz, position, model)
                if i < n - 1 and position > mz[i + 1] - step / 2.0:
                    break
                x[count] = position
                count += 1
    return x[:count], y[:count]


@register_jitable
def _moving_average_smooth_njit(y, half_window, out):
    n = len(y)
    window = 2 * half_window + 1
    if n < window:
        out[:] = y
        return

    for j in range(half_window + 1):
        s = 0.0
        for k in range(j - half_window, j + half_window + 1):
            idx = max(k, 0)
            s += y[idx]
        out[j] = s / window

    for j in range(half_window + 1, n - half_window):
        s = 0.0
        for k in range(j - half_window, j + half_window + 1):
            s += y[k]
        out[j] = s / window

    for j in range(n - half_window, n):
        s = 0.0
        for k in range(j - half_window, j + half_window + 1):
            idx = n - 1 if k >= n else k
            s += y[idx]
        out[j] = s / window


@register_jitable
def _find_local_maxima_njit(y, out_indices, out_values):
    n = len(y)
    count = 0
    for i in range(1, n - 1):
        if y[i] > y[i - 1] and y[i] >= y[i + 1]:
            out_indices[count] = i
            out_values[count] = y[i]
            count += 1
    return count


@register_jitable
def _guess_rough_peak_width_njit(step):
    if step < 0.031:
        return 0.2
    if step < 0.061:
        return 0.3
    if step < 0.21:
        return 0.8
    if step < 0.51:
        return 1.0
    return 4.0 * step


@register_jitable
def _find_point_at_height_njit(
    x, y, index, height_fraction, look_right, peak_indices, step
):
    threshold = y[index] * height_fraction
    direction = 1 if look_right else -1
    num_points = len(x)
    num = index

    while (
        0 < num < num_points - 1
        and peak_indices[num] == -1
        and y[num] > threshold
        and abs(x[num + direction] - x[num]) < step * 1.5
    ):
        num += direction

    if peak_indices[num] != -1:
        if y[num] <= threshold:
            num -= direction
        else:
            peak_id = peak_indices[num]
            max_idx = num
            max_val = y[num]
            for scan_direction in (-1, 1):
                scan = num + scan_direction
                while 0 <= scan < num_points and peak_indices[scan] == peak_id:
                    if y[scan] > max_val:
                        max_val = y[scan]
                        max_idx = scan
                    scan += scan_direction
            if abs(x[max_idx] - x[index]) > 0.75:
                num -= direction

    return num


@register_jitable
def _get_peak_centre_range_njit(
    x, y, index, look_right, peak_indices, centroid_fraction, step
):
    if centroid_fraction < 0.4999:
        height_frac = 0.25
    elif centroid_fraction <= 0.75:
        height_frac = 0.5
    else:
        height_frac = 0.7

    rough_width = _guess_rough_peak_width_njit(step)
    x_center = x[index]
    y_peak = y[index]
    threshold = height_frac * y_peak
    direction = 1 if look_right else -1
    num_points = len(x)

    num = -1
    candidate = index + direction

    while (
        0 < candidate < num_points - 1
        and y[candidate] > threshold
        and peak_indices[candidate] == -1
        and y[candidate] <= y_peak
        and abs(x[candidate] - x_center) < rough_width
        and abs(x[candidate - direction] - x[candidate]) < 1.5 * step
    ):
        if y[candidate] < threshold * 1.33:
            y_peak *= 0.75
        if num == -1 or y[candidate] < y[num]:
            num = candidate
        candidate += direction

    if (
        y[candidate] > threshold
        or abs(x[candidate - direction] - x[candidate]) > 1.5 * step
    ):
        if num > 0:
            return num
        return candidate - direction

    return candidate


@register_jitable
def _expand_peak_range_njit(x, y, left, right, peak_indices, step_left, step_right):
    num_points = len(x)

    left -= 1
    while (
        left >= 0
        and peak_indices[left] == -1
        and y[left] <= y[left + 1]
        and abs(x[left + 1] - x[left] - step_left) < step_left / 2.0
    ):
        left -= 1
    left += 1
    while left < num_points and y[left] == 0.0 and peak_indices[left] == -1:
        left += 1

    right += 1
    while (
        right < num_points
        and peak_indices[right] == -1
        and y[right - 1] >= y[right]
        and abs(x[right] - x[right - 1] - step_right) < step_right / 2.0
    ):
        right += 1
    right -= 1
    while right >= 0 and y[right] == 0.0 and peak_indices[right] == -1:
        right -= 1

    return left, right


@register_jitable
def maxima_order(values):
    """Vendor-compatible median-of-three quicksort, including equal-key order."""
    keys = values.copy()
    order = np.arange(len(keys))
    if len(keys) < 2:
        return order
    stack = np.empty(132, dtype=np.int64)
    pending = 0
    left, right = 0, len(keys) - 1
    while True:
        if right - left < 7:
            for k in range(left + 1, right + 1):
                value, item = keys[k], order[k]
                j = k - 1
                while j >= 0 and keys[j] > value:
                    keys[j + 1], order[j + 1] = keys[j], order[j]
                    j -= 1
                keys[j + 1], order[j + 1] = value, item
            if pending == 0:
                break
            right, left = stack[pending - 1], stack[pending - 2]
            pending -= 2
        else:
            middle = (left + right) // 2
            keys[middle], keys[left + 1] = keys[left + 1], keys[middle]
            order[middle], order[left + 1] = order[left + 1], order[middle]
            for a, b in ((left + 1, right), (left, right), (left + 1, left)):
                if keys[a] > keys[b]:
                    keys[a], keys[b] = keys[b], keys[a]
                    order[a], order[b] = order[b], order[a]
            low, high = left + 1, right
            pivot, item = keys[left], order[left]
            while True:
                low += 1
                while keys[low] < pivot:
                    low += 1
                high -= 1
                while keys[high] > pivot:
                    high -= 1
                if high < low:
                    break
                keys[low], keys[high] = keys[high], keys[low]
                order[low], order[high] = order[high], order[low]
            keys[left], keys[high] = keys[high], pivot
            order[left], order[high] = order[high], item
            if right - low + 1 >= high - left:
                stack[pending], stack[pending + 1] = low, right
                right = high - 1
            else:
                stack[pending], stack[pending + 1] = left, high - 1
                left = low
            pending += 2
    return order


@register_jitable
def prepare(mz, intensities, fraction, model):
    half = 2 if step_at(mz, 100.0, model) < 0.01 and fraction <= 0.5 else 1
    x, raw = frame(mz, intensities, model, half)
    smooth = np.empty(len(raw), dtype=np.float64)
    _moving_average_smooth_njit(raw, half, smooth)
    indices = np.empty(len(x), dtype=np.int64)
    values = np.empty(len(x), dtype=np.float64)
    number = _find_local_maxima_njit(smooth, indices, values)
    order = maxima_order(values[:number])
    steps = np.empty(len(x), dtype=np.float64)
    for i in range(len(x)):
        steps[i] = step_at(mz, x[i], model)
    assigned = np.full(len(x), -1, dtype=np.int64)
    for k in range(number - 1, -1, -1):
        apex = indices[order[k]]
        if assigned[apex] != -1:
            continue
        left = _find_point_at_height_njit(
            x, smooth, apex, 0.85, False, assigned, steps[apex]
        )
        right = _find_point_at_height_njit(
            x, smooth, apex, 0.85, True, assigned, steps[apex]
        )
        if assigned[left] != -1 and assigned[right] != -1:
            if x[apex] - x[left] < x[right] - x[apex]:
                assigned[left:right] = assigned[left]
            else:
                assigned[left + 1 : right + 1] = assigned[right]
        elif assigned[left] != -1:
            assigned[left : right + 1] = assigned[left]
        elif assigned[right] != -1:
            assigned[left : right + 1] = assigned[right]
        else:
            left = _get_peak_centre_range_njit(
                x, smooth, apex, False, assigned, fraction, steps[apex]
            )
            right = _get_peak_centre_range_njit(
                x, smooth, apex, True, assigned, fraction, steps[apex]
            )
            left, right = _expand_peak_range_njit(
                x, smooth, left, right, assigned, steps[left], steps[right]
            )
            assigned[left : right + 1] = apex
    return x, smooth, assigned


@register_jitable
def extract(mz, intensity, x, smooth, assigned, fraction, nonzero_baseline, output):
    centers = np.empty(len(x), dtype=np.float64)
    heights = np.empty(len(x), dtype=np.float64)
    count, i = 0, 0
    while i < len(x):
        apex = assigned[i]
        if apex < 0:
            i += 1
            continue
        start = i
        while i < len(x) and assigned[i] == apex:
            i += 1
        end = i - 1
        if end <= start:
            continue
        first = np.searchsorted(mz, x[start], side="left")
        last = np.searchsorted(mz, x[end], side="right") - 1
        if last <= first or first >= len(mz) or last < 0:
            continue
        baseline = 0.0
        if nonzero_baseline and x[start] >= mz[first] and x[end] <= mz[last]:
            baseline = min(
                intensity[first], intensity[last], smooth[start], smooth[end]
            )
        area = 0.0
        height = intensity[first] - baseline
        legacy = 0.0
        threshold = smooth[apex] * fraction
        for k in range(first, last + 1):
            value = intensity[k] - baseline
            height = max(height, value)
            if value > threshold:
                legacy += value
            if k < last:
                area += (
                    0.5
                    * (mz[k + 1] - mz[k])
                    * (intensity[k] + intensity[k + 1] - 2 * baseline)
                )
        if area <= 0:
            continue
        total, weighted = 0.0, 0.0
        for k in range(start, end + 1):
            if smooth[k] > threshold:
                weight = smooth[k] - threshold
                total += weight
                weighted += x[k] * weight
        centers[count] = weighted / total if total > 0 else x[apex]
        heights[count] = height if output == 0 else (area if output == 1 else legacy)
        count += 1
    return centers[:count], heights[:count]


def sciex_kernel(mz, intensities, fraction, model, baseline, output):
    x, smooth, assigned = prepare(mz, intensities, fraction, model)
    return extract(mz, intensities, x, smooth, assigned, fraction, baseline, output)
