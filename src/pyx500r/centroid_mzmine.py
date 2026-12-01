"""Optional MZmine ExactMassDetector port: FWHM midpoint and apex height.

Adapted from MZmine's MIT-licensed ExactMassDetector.java at revision
23a45f6c3aa9bee28312bed36fe83b224a049e80.
https://github.com/mzmine/mzmine/blob/23a45f6c3aa9bee28312bed36fe83b224a049e80/mzmine-community/src/main/java/io/github/mzmine/modules/dataprocessing/featdet_massdetection/exactmass/ExactMassDetector.java

This is an independent algorithm, not a SCIEX-compatible processing mode.
"""

#
# Copyright (c) 2004-2024 The MZmine Development Team
#
# Permission is hereby granted, free of charge, to any person
# obtaining a copy of this software and associated documentation
# files (the "Software"), to deal in the Software without
# restriction, including without limitation the rights to use,
# copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the
# Software is furnished to do so, subject to the following
# conditions:
#
# The above copyright notice and this permission notice shall be
# included in all copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
# EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES
# OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
# NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT
# HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY,
# WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING
# FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR
# OTHER DEALINGS IN THE SOFTWARE.
#
#
import numpy as np

from ._centroid_core import frame


def exact_mass_python(mz, intensity, noise_level=0.0):
    centers = np.empty(len(mz), dtype=np.float64)
    heights = np.empty(len(mz), dtype=np.float64)
    region = np.empty(len(mz), dtype=np.int64)
    size, count, top = 0, 0, 0
    ascending = True
    for i in range(len(mz) - 1):
        value, next_value = intensity[i], intensity[i + 1]
        if value == 0:
            continue
        region[size] = i
        size += 1
        if ascending and next_value <= value:
            top = i
            ascending = False
            continue
        if not ascending and (next_value > value or next_value == 0):
            half = intensity[top] / 2
            left, right = -1.0, -1.0
            for j in range(size - 1):
                a, b = region[j], region[j + 1]
                ya, yb = intensity[a], intensity[b]
                if ya <= half and mz[a] < mz[top] and yb >= half:
                    slope = (ya - yb) / (mz[a] - mz[b])
                    left = (
                        (mz[a] + mz[b]) / 2
                        if slope == 0
                        else mz[a] + (half - ya) / slope
                    )
                    continue
                if ya >= half and mz[a] > mz[top] and yb <= half:
                    slope = (ya - yb) / (mz[a] - mz[b])
                    right = (
                        (mz[a] + mz[b]) / 2
                        if slope == 0
                        else mz[a] + (half - ya) / slope
                    )
                    break
            center = mz[top] if left == -1 or right == -1 else (left + right) / 2
            if intensity[top] > noise_level:
                centers[count], heights[count] = center, intensity[top]
                count += 1
            ascending = True
            size = 0
    return centers[:count], heights[:count]


try:
    from numba import njit

    exact_mass = njit(cache=True)(exact_mass_python)
    prepare_profile = njit(cache=True)(frame)
except ImportError:
    exact_mass = exact_mass_python
    prepare_profile = frame
