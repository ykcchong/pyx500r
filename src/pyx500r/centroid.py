"""SCIEX-derived centroiding, with an optional independent MZmine method.

The default output is vendor-style peak height. Pass intensity_mode="area" for
integrated original-profile area, or "legacy_sum" for the previous intensity
definition. Acquisition callers should use WiffReader.centroid_spectrum or
get_spectrum(centroid=True), which supply the actual TOF sampling calibration.
"""

from .centroid_fallback import Peak as Peak
from .centroid_fallback import add_framing_zeros as add_framing_zeros
from .centroid_fallback import moving_average_smooth as moving_average_smooth

try:
    from .centroid_new import centroid_spectrum as centroid_spectrum
except ImportError:  # pragma: no cover - optional acceleration
    from .centroid_fallback import centroid_spectrum as centroid_spectrum

__all__ = ["Peak", "add_framing_zeros", "moving_average_smooth", "centroid_spectrum"]
