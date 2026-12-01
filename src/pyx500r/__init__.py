"""pyx500r — Pure-Python reader for SCIEX X500R QTOF data.

* ``WiffReader`` reads X500R ``.wiff2`` + ``.wiff.scan`` acquisitions
  (TOF-MS and MS/MS) with zero .NET dependency.
* ``QSessionReader`` reads MultiQuant ``.qsession`` quantitation result
  tables (XICs, peak integration results, compound libraries).
* ``WiffQSessionBridge`` pairs acquisitions with their quantitation
  results for unified compound × sample access.
* ``PrecursorIndex`` / ``build_precursor_index`` provide O(log n) binary
  search for batch precursor lookup across large toxicology/small-molecule
  file cohorts.

Quick start — X500R acquisition::

    from pyx500r import open_wiff2

    with open_wiff2("toxicology_run.wiff2") as reader:
        print(reader.list_samples())
        tic = reader.get_experiment_tic(experiment_index=0)
        spectrum = reader.get_spectrum(experiment_index=0, cycle_index=51)
        print(f"{len(spectrum.mz)} points, first m/z={spectrum.mz[0]:.7f}")

Quick start — MultiQuant qsession::

    from pyx500r import open_qsession

    with open_qsession("quant_results.qsession") as qs:
        for xic in qs.iter_xics():
            print(f"{xic.xic_id}: {len(xic.times)} points")
"""

from __future__ import annotations

# ── Always available (pure-Python, no .NET / no DLL) ──
from .centroid import Peak, add_framing_zeros, centroid_spectrum, moving_average_smooth
from .crypto import (
    PAGE_SIZE,
    QSESSION_PAGE_SIZE,
    QSESSION_PASSWORD,
    RESERVED_BYTES,
    WIFF2_PASSWORD,
    decrypt_database,
    decrypt_page,
)
from .models import (
    Chromatogram,
    CompoundInfo,
    ExperimentInfo,
    InstrumentInfo,
    QuantPeakInfo,
    QuantSampleInfo,
    SampleInfo,
    ReadIssue,
    ScanAcquisitionMetadata,
    SpectrumData,
    SpectrumMetadata,
    XicChromatogram,
    XicInfo,
    UnifiedPeak,
    LibraryHit,
)
from .processing import (
    baseline_subtract,
    gaussian_smooth,
    savitzky_golay,
    threshold_data,
)
from .integration import (
    IntegratedPeak,
    IntegrationResult,
    integrate_manual,
    integrate_mql,
    integrate_method,
)
from .quantitation import (
    QuantitationRecord,
    QuantitationBatch,
    recalculate_quantitation,
    CalibrationFit,
    ConcentrationResult,
    RegressionType,
    WeightingType,
    fit_calibration,
)
from .auto_calibration import (
    AutoCalibrationResult,
    AutoRegressionOptions,
    fit_automatic_calibration,
    fit_with_outlier_exclusion,
)
from .signal_processing import (
    adaptive_denoise,
    denoise_signal,
    relative_noise,
    signal_moving_average,
    signal_to_noise,
    smooth_quantitation_trace,
)
from .quantitation_noise import default_noise_regions, quantitation_noise
from .timeseries import ChannelInfo, TimeSeriesReader, open_timeseries
from .qsession import QSessionReader, open_qsession
from .reader import WiffReader, open_wiff2
from .bridge import WiffQSessionBridge, ExtractionWindow
from .rtparts import load_rtparts_stream, read_compounds
from .tof import (
    MassRange,
    TofCalibration,
    compress_tof,
    decompress_quad,
    decompress_tof,
    decompress_zero_width,
    mass_to_time,
    time_to_mass,
)

# ── Precursor index (requires numpy) ──
try:
    from .index import (
        CrossFilePrecursorIndex,
        PrecursorIndex,
        build_precursor_index,
    )
except ImportError:
    CrossFilePrecursorIndex = None  # type: ignore[assignment]
    PrecursorIndex = None  # type: ignore[assignment]
    build_precursor_index = None  # type: ignore[assignment]

__all__ = [
    "default_noise_regions",
    "quantitation_noise",
    "integrate_method",
    "adaptive_denoise",
    "denoise_signal",
    "relative_noise",
    "signal_moving_average",
    "signal_to_noise",
    "smooth_quantitation_trace",
    "AutoCalibrationResult",
    "AutoRegressionOptions",
    "fit_automatic_calibration",
    "fit_with_outlier_exclusion",
    "ChannelInfo",
    "TimeSeriesReader",
    "open_timeseries",
    "QuantitationRecord",
    "QuantitationBatch",
    "recalculate_quantitation",
    "LibraryHit",
    "UnifiedPeak",
    "IntegratedPeak",
    "IntegrationResult",
    "integrate_manual",
    "integrate_mql",
    "CalibrationFit",
    "ConcentrationResult",
    "RegressionType",
    "WeightingType",
    "fit_calibration",
    "baseline_subtract",
    "gaussian_smooth",
    "savitzky_golay",
    "threshold_data",
    "ReadIssue",
    "ScanAcquisitionMetadata",
    # data models
    "Chromatogram",
    "CompoundInfo",
    "ExperimentInfo",
    "InstrumentInfo",
    "QuantPeakInfo",
    "QuantSampleInfo",
    "SampleInfo",
    "SpectrumData",
    "SpectrumMetadata",
    "XicChromatogram",
    "XicInfo",
    # WIFF2 reader
    "WiffReader",
    "open_wiff2",
    # QSession reader
    "QSessionReader",
    "open_qsession",
    # Bridge
    "WiffQSessionBridge",
    "ExtractionWindow",
    "load_rtparts_stream",
    "read_compounds",
    # TOF decompression / compression
    "TofCalibration",
    "decompress_tof",
    "compress_tof",
    "decompress_quad",
    "decompress_zero_width",
    "mass_to_time",
    "time_to_mass",
    "MassRange",
    # centroiding (ported from Clearcore2.RawXYProcessing)
    "centroid_spectrum",
    "add_framing_zeros",
    "moving_average_smooth",
    "Peak",
    # decryption primitives
    "WIFF2_PASSWORD",
    "QSESSION_PASSWORD",
    "PAGE_SIZE",
    "QSESSION_PAGE_SIZE",
    "RESERVED_BYTES",
    "decrypt_database",
    "decrypt_page",
    # precursor index (requires numpy)
    "PrecursorIndex",
    "CrossFilePrecursorIndex",
    "build_precursor_index",
]
