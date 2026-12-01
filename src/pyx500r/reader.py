"""Pure-Python reader for SCIEX WIFF2 acquisitions.

This reader has **no .NET / DLL dependency**. It decrypts the ``.wiff2`` SQLite
database (see :mod:`pyx500r.crypto`), reads acquisition metadata from the
embedded tables, and decodes TOF spectra directly from the companion
``.wiff.scan`` file using the reverse-engineered codec in :mod:`pyx500r.tof`.

Centroiding is provided by :mod:`pyx500r.centroid` (ported from
``Clearcore2.RawXYProcessing.SpectralPeakFinder``).
"""

from __future__ import annotations

import json
import math
import sqlite3
from collections.abc import Iterator
from dataclasses import asdict, dataclass
from datetime import datetime
from pathlib import Path

import numpy as np

from ._metadata import json_value
from ._scan_validation import safe_tof_prefix
from .centroid import centroid_spectrum as _centroid_impl
from .crypto import WIFF2_PASSWORD, decrypt_database
from .models import (
    Chromatogram,
    ExperimentInfo,
    InstrumentInfo,
    ReadIssue,
    SampleInfo,
    ScanAcquisitionMetadata,
    SpectrumData,
    SpectrumMetadata,
    XicChromatogram,
)
from .tof import TofCalibration, decompress_tof

# Offset of the contiguous record section inside a ``.wiff.scan`` file.
_SCAN_DATA_OFFSET = 44
_SCAN_SENTINEL = b"\xff\xff\xff\xff"

_POLARITY = {1: "positive", 2: "negative"}


def _row_get(row: sqlite3.Row, key: str, default=None):
    return row[key] if key in row.keys() else default


def _positive_float(value) -> float | None:
    if value is None:
        return None
    result = float(value)
    return result if result > 0.0 else None


@dataclass(frozen=True, slots=True)
class _SampleRow:
    sample_id: int
    sample_index: int
    guid: str | None
    name: str
    file_path: str | None
    created_date: str | None
    device_run_info_id: int

    def __getitem__(self, key: str):
        mapping = {
            "sample_id": self.sample_id,
            "sample_index": self.sample_index,
            "guid": self.guid,
            "name": self.name,
            "file_path": self.file_path,
            "created_date": self.created_date,
            "deviceRunInfo_id": self.device_run_info_id,
        }
        return mapping[key]


@dataclass(frozen=True, slots=True)
class _DeviceRow:
    device_type: int | None
    device_model: str | None
    device_model_name: str | None
    serial_number: str | None


@dataclass(frozen=True, slots=True)
class _ScanRow:
    sample_index: int
    sample_id: int
    experiment_index: int
    cycle_index: int
    retention_time: float
    tic: float
    size: int
    offset: int
    slope: float
    delay: float
    tdc_resolution: float
    precursor_mass: float | None
    center_mass: float | None
    center_mass_width: float | None
    acquisition: ScanAcquisitionMetadata | None = None

    def __contains__(self, key: str) -> bool:
        return key in {
            "sample_id",
            "experiment_index",
            "cycleIndex",
            "retentionTime",
            "tic",
            "size",
            "offset",
            "slope",
            "delay",
            "tdcResolution",
            "precursorMass",
            "centerMass",
            "centerMassWidth",
        }

    def __getitem__(self, key: str):
        mapping = {
            "sample_id": self.sample_id,
            "experiment_index": self.experiment_index,
            "cycleIndex": self.cycle_index,
            "retentionTime": self.retention_time,
            "tic": self.tic,
            "size": self.size,
            "offset": self.offset,
            "slope": self.slope,
            "delay": self.delay,
            "tdcResolution": self.tdc_resolution,
            "precursorMass": self.precursor_mass,
            "centerMass": self.center_mass,
            "centerMassWidth": self.center_mass_width,
        }
        return mapping[key]


def open_wiff2(path: str | Path, password: str = WIFF2_PASSWORD) -> "WiffReader":
    """Open a ``.wiff2`` file and return a :class:`WiffReader`."""
    return WiffReader(path, password=password)


class WiffReader:
    """Pure-Python reader over a single ``.wiff2`` acquisition."""

    def __init__(self, wiff_path: str | Path, password: str = WIFF2_PASSWORD):
        self.wiff_path = Path(wiff_path).resolve()
        if self.wiff_path.suffix.lower() != ".wiff2":
            raise ValueError(f"Only .wiff2 is supported, got: {self.wiff_path.name}")
        if not self.wiff_path.exists():
            raise FileNotFoundError(f"WIFF2 file does not exist: {self.wiff_path}")

        self._scan_path = self.wiff_path.with_suffix(".wiff.scan")
        self._issues: dict[tuple, ReadIssue] = {}
        self._issues_by_scan: dict[tuple[int, int, int], dict[str, ReadIssue]] = {}
        self._metadata_tables: dict[str, list[dict]] = {}
        self._metadata_schema: dict[str, str] = {}
        self._stored_scan_rows: dict[tuple[int, int, int], dict] = {}
        self._scan_file_issue: str | None = None
        self._scan_bytes: bytes | None = self._read_scan_file()
        self._scan_view: memoryview | None = memoryview(self._scan_bytes)
        self._time_bins_cache: dict[tuple[int, int], int] = {}
        self._cycle_times_cache: dict[tuple[int, int], list[float]] = {}
        self._experiment_info_cache: dict[tuple[int, int], ExperimentInfo] = {}
        self._point_count_cache: dict[tuple[int, int, int], int] = {}
        self._sample_rows: dict[int, _SampleRow] = {}
        self._sample_infos: list[SampleInfo] = []
        self._device_rows: list[_DeviceRow] = []
        self._instrument_cache: dict[int, list[InstrumentInfo]] = {}
        self._experiments_by_sample: dict[int, list[ExperimentInfo]] = {}
        self._scan_cache: dict[tuple[int, int, int], _ScanRow] = {}
        self._prefetch_cache: dict[tuple[int, int, int], _ScanRow] = {}
        self._scan_by_experiment: dict[tuple[int, int], list[_ScanRow]] = {}
        self._tic_cache: dict[tuple[int, int], Chromatogram] = {}

        raw_db = decrypt_database(self.wiff_path, password)
        conn = self._connect(raw_db)
        conn.row_factory = sqlite3.Row
        self._conn: sqlite3.Connection | None = conn
        try:
            self._load_native_metadata()
        finally:
            conn.close()
            self._conn = None

    def _flag(self, code, message, row=None, severity="error"):
        indices = (row.sample_index, row.experiment_index, row.cycle_index) if row else (None, None, None)
        key = (*indices, code)
        if key not in self._issues:
            issue = ReadIssue(code, message, severity, *indices)
            self._issues[key] = issue
            if row is not None:
                self._issues_by_scan.setdefault(indices, {})[code] = issue

    def _read_scan_file(self) -> bytes:
        try:
            data = self._scan_path.read_bytes()
            self._scan_file_issue = None
            return data
        except OSError as error:
            self._scan_file_issue = str(error)
            self._flag("scan_file_unavailable", f"Cannot read companion scan file: {error}")
            return b""

    def _scan_issues(self, row):
        return tuple(self._issues_by_scan.get(
            (row.sample_index, row.experiment_index, row.cycle_index), {}
        ).values())

    @property
    def read_issues(self) -> tuple[ReadIssue, ...]:
        """Unique diagnostics encountered so far, including file-level issues."""
        return tuple(self._issues.values())

    @staticmethod
    def _acquisition_metadata(row):
        columns = {
            "scan_index": "scanIndex", "tic": "tic", "base_peak_intensity": "bpc",
            "precursor_charge": "precursorCharge", "collision_energy": "ce",
            "second_precursor_mz": "secondPrecursorMass", "second_precursor_charge": "secondPrecursorCharge",
            "mass_range_start": "massRangeStart", "mass_range_stop": "massRangeStop",
            "mass_range_step": "massRangeStep", "mass_range_dwell": "massRangeDwell",
            "ramp_value": "rampValue", "calibration_slope": "slope", "calibration_delay": "delay",
            "tdc_resolution": "tdcResolution", "compressed_size": "size", "compressed_offset": "offset",
        }
        return ScanAcquisitionMetadata(**{name: _row_get(row, column) for name, column in columns.items()})

    def get_stored_scan_metadata(self, sample_index=0, experiment_index=0, cycle_index=0, *, include_blobs=False):
        """JSON-ready stored columns, preserving zeros, nulls and unrecognized fields."""
        self._scan_item(sample_index, experiment_index, cycle_index)
        return json_value(self._stored_scan_rows.get(
            (sample_index, experiment_index, cycle_index), {}
        ), include_blobs)

    def export_metadata(self, path: str | Path | None = None, *, include_blobs=False) -> dict:
        """Export all stored user tables and schema to strict JSON.

        Opaque blobs have size/hash descriptors unless include_blobs=True,
        which includes reversible base64. This never decodes scan data or
        deserializes method blobs. Diagnostics cover scans read so far.
        """
        result = {
            "format": "pyx500r.wiff2.metadata.v1", "source": str(self.wiff_path),
            "schema": dict(self._metadata_schema),
            "diagnostics_scope": "encountered_reads",
            "tables": json_value(self._metadata_tables, include_blobs),
            "read_issues": [asdict(issue) for issue in self.read_issues],
        }
        if path is not None:
            Path(path).write_text(json.dumps(result, indent=2, allow_nan=False), encoding="utf-8")
        return result

    # ------------------------------------------------------------------ #
    # lifecycle
    # ------------------------------------------------------------------ #
    def __enter__(self) -> "WiffReader":
        return self

    def __exit__(self, exc_type, exc, tb) -> None:
        self.close()

    def close(self) -> None:
        if self._conn is not None:
            self._conn.close()
            self._conn = None  # type: ignore[assignment]
        self._scan_view = None
        self._scan_bytes = None

    @staticmethod
    def _connect(raw_db: bytes) -> sqlite3.Connection:
        from ._sqlite import connect_snapshot
        return connect_snapshot(raw_db)

    @property
    def _scan(self) -> bytes:
        if self._scan_bytes is None:
            self._scan_bytes = self._read_scan_file()
            self._scan_view = memoryview(self._scan_bytes)
        return self._scan_bytes

    @property
    def _scan_buffer(self) -> memoryview:
        if self._scan_view is None:
            self._scan_view = memoryview(self._scan)
        return self._scan_view

    def _load_native_metadata(self) -> None:
        """Materialize WIFF2 SQLite metadata into native Python indexes."""
        if self._conn is None:
            raise RuntimeError("WIFF2 metadata connection is not available")

        for table in self._conn.execute(
            "SELECT name, sql FROM sqlite_master WHERE type='table' AND name NOT LIKE 'sqlite_%'"
        ).fetchall():
            name = table["name"]
            quoted = '"' + name.replace('"', '""') + '"'
            self._metadata_tables[name] = [dict(row) for row in self._conn.execute(f"SELECT * FROM {quoted}")]
            self._metadata_schema[name] = table["sql"]

        sample_rows = self._conn.execute(
            "SELECT * FROM sample ORDER BY sample_index"
        ).fetchall()
        sample_id_to_index: dict[int, int] = {}
        for row in sample_rows:
            sample = _SampleRow(
                sample_id=int(row["sample_id"]),
                sample_index=int(row["sample_index"]),
                guid=str(row["guid"]) if row["guid"] else None,
                name=str(row["name"]),
                file_path=str(row["file_path"]) if row["file_path"] else None,
                created_date=str(row["created_date"]) if row["created_date"] else None,
                device_run_info_id=int(row["deviceRunInfo_id"]),
            )
            self._sample_rows[sample.sample_index] = sample
            sample_id_to_index[sample.sample_id] = sample.sample_index
            self._sample_infos.append(
                SampleInfo(
                    index=sample.sample_index,
                    sample_id=str(sample.guid or sample.sample_id),
                    name=sample.name,
                    source=str(sample.file_path or ""),
                    start_timestamp=sample.created_date,
                    stored_metadata=json_value(dict(row)),
                )
            )

        self._device_rows = [
            _DeviceRow(
                device_type=row["device_type"],
                device_model=str(row["device_model"]) if row["device_model"] else None,
                device_model_name=str(row["device_model_name"]) if row["device_model_name"] else None,
                serial_number=str(row["serial_number"]) if row["serial_number"] else None,
            )
            for row in self._conn.execute(
                "SELECT device_type, device_model, device_model_name, serial_number "
                "FROM device_identifier ORDER BY device_identifier_id"
            ).fetchall()
        ]

        self._stored_scan_rows = {
            (sample_id_to_index[row["sample_id"]], row["experiment_index"], row["cycleIndex"]): row
            for row in self._metadata_tables.get("scanItems", [])
            if row["sample_id"] in sample_id_to_index
        }
        scan_rows = self._conn.execute(
            "SELECT * FROM scanItems ORDER BY sample_id, experiment_index, cycleIndex"
        ).fetchall()
        for row in scan_rows:
            sample_id = int(row["sample_id"])
            sample_index = sample_id_to_index.get(sample_id)
            if sample_index is None:
                continue
            scan = _ScanRow(
                sample_index=sample_index,
                sample_id=sample_id,
                experiment_index=int(row["experiment_index"]),
                cycle_index=int(row["cycleIndex"]),
                retention_time=float(row["retentionTime"]),
                tic=float(row["tic"] or 0.0),
                size=int(row["size"] or 0),
                offset=int(row["offset"] or 0),
                slope=float(row["slope"] or 0.0),
                delay=float(row["delay"] or 0.0),
                tdc_resolution=float(row["tdcResolution"] or 0.0),
                precursor_mass=_positive_float(_row_get(row, "precursorMass")),
                center_mass=_positive_float(_row_get(row, "centerMass")),
                center_mass_width=_positive_float(_row_get(row, "centerMassWidth")),
                acquisition=self._acquisition_metadata(row),
            )
            key = (scan.sample_index, scan.experiment_index, scan.cycle_index)
            self._scan_cache[key] = scan
            self._scan_by_experiment.setdefault(
                (scan.sample_index, scan.experiment_index), []
            ).append(scan)

        count_map = {
            key: len(rows)
            for key, rows in self._scan_by_experiment.items()
        }

        for sample in self._sample_rows.values():
            rows = self._conn.execute(
                "SELECT * FROM experimentRunInfo WHERE deviceRunInfo_id = ? "
                "ORDER BY experiment_id",
                (sample.device_run_info_id,),
            ).fetchall()
            experiments: list[ExperimentInfo] = []
            for row in rows:
                exp_index = int(row["experiment_id"])
                time_bins = 1 if row["timeBinsToSum"] is None else (int(row["timeBinsToSum"]) or 1)
                self._time_bins_cache[(sample.sample_index, exp_index)] = time_bins
                info = ExperimentInfo(
                    index=exp_index,
                    experiment_id=str(exp_index),
                    scan_type=str(row["name"]),
                    ms_level=int(row["idaType"]) if row["idaType"] else 1,
                    polarity=_POLARITY.get(row["polarity"], "unknown"),
                    cycle_count=count_map.get((sample.sample_index, exp_index), 0),
                    stored_metadata=json_value(dict(row)),
                )
                experiments.append(info)
                self._experiment_info_cache[(sample.sample_index, exp_index)] = info
            self._experiments_by_sample[sample.sample_index] = experiments

    # ------------------------------------------------------------------ #
    # samples
    # ------------------------------------------------------------------ #
    @property
    def sample_count(self) -> int:
        return len(self._sample_infos)

    def list_samples(self) -> list[SampleInfo]:
        return list(self._sample_infos)

    def sample_start_time(self, sample_index: int = 0) -> datetime | None:
        created = self._sample_row(sample_index).created_date
        if not created:
            return None
        text = str(created).replace("Z", "+00:00")
        try:
            return datetime.fromisoformat(text)
        except ValueError:
            return None

    # ------------------------------------------------------------------ #
    # instruments
    # ------------------------------------------------------------------ #
    def list_instruments(self, sample_index: int = 0) -> list[InstrumentInfo]:
        self._sample_row(sample_index)
        if sample_index not in self._instrument_cache:
            self._instrument_cache[sample_index] = [
                InstrumentInfo(
                    sample_index=sample_index,
                    instrument_index=instrument_index,
                    device_type=row.device_type,
                    device_name=row.device_model_name,
                    model_name=row.device_model,
                    serial_number=row.serial_number,
                    is_mass_spectrometer=row.device_type == 0,
                    stored_metadata=json_value(sorted(
                        self._metadata_tables.get("device_identifier", []),
                        key=lambda item: item["device_identifier_id"],
                    )[instrument_index]),
                )
                for instrument_index, row in enumerate(self._device_rows)
            ]
        return list(self._instrument_cache[sample_index])

    def get_ms_instrument(self, sample_index: int = 0) -> InstrumentInfo | None:
        for instrument in self.list_instruments(sample_index):
            if instrument.is_mass_spectrometer:
                return instrument
        return None

    # ------------------------------------------------------------------ #
    # experiments
    # ------------------------------------------------------------------ #
    def get_experiments(self, sample_index: int = 0) -> list[ExperimentInfo]:
        self._sample_row(sample_index)
        return list(self._experiments_by_sample.get(sample_index, []))

    # ------------------------------------------------------------------ #
    # chromatograms
    # ------------------------------------------------------------------ #
    def get_experiment_tic(self, sample_index: int = 0, experiment_index: int = 0) -> Chromatogram:
        key = (sample_index, experiment_index)
        if key in self._tic_cache:
            return self._tic_cache[key]
        rows = self._scan_by_experiment.get(key, [])
        ms_level = self._experiment_ms_level(sample_index, experiment_index)
        tic = Chromatogram(
            times=[r.retention_time for r in rows],
            intensities=[r.tic for r in rows],
            experiment_index=experiment_index,
            ms_level=ms_level,
        )
        self._tic_cache[key] = tic
        return tic

    def get_experiment_bpc(self, sample_index=0, experiment_index=0) -> Chromatogram:
        """Base peak trace, using stored values when present."""
        self._experiment_info(sample_index, experiment_index)
        times, values, issues = [], [], []
        for row in self._scan_by_experiment.get((sample_index, experiment_index), []):
            value = row.acquisition.base_peak_intensity
            if value is None:
                spectrum = self.get_spectrum(sample_index, experiment_index, row.cycle_index, return_arrays=True)
                value = float(np.max(spectrum.intensities)) if len(spectrum.intensities) else 0.0
                issues.extend(spectrum.issues)
            times.append(row.retention_time)
            values.append(value)
        return Chromatogram(times, values, experiment_index,
                            self._experiment_ms_level(sample_index, experiment_index), tuple(issues))

    def get_scan_xics(
        self, mass_ranges, sample_index=0, experiment_index=0, *,
        cycle_range=None, time_range=None,
    ) -> list[XicChromatogram]:
        """Extract multiple inclusive m/z windows in one pass over profile scans.

        Times are minutes and cycle bounds are inclusive stored cycle IDs.
        Intensities are sums of decoded profile counts; these are not a
        reimplementation of the native quantitation engine's XIC processing.
        Partial scans contribute recovered counts and carry their diagnostics.
        """
        windows = [(float(lo), float(hi)) for lo, hi in mass_ranges]
        if any(not math.isfinite(lo) or not math.isfinite(hi) or lo > hi for lo, hi in windows):
            raise ValueError("Mass ranges must have finite, ordered bounds")
        times, traces, issues = [], [[] for _ in windows], []
        for spectrum in self.iter_spectra(sample_index, experiment_index, return_arrays=True,
                                          cycle_range=cycle_range, time_range=time_range):
            times.append(spectrum.scan_time)
            issues.extend(spectrum.issues)
            for (lo, hi), trace in zip(windows, traces):
                left = np.searchsorted(spectrum.mz, lo, side="left")
                right = np.searchsorted(spectrum.mz, hi, side="right")
                trace.append(float(np.sum(spectrum.intensities[left:right], dtype=np.float64)))
        return [XicChromatogram(
            f"scan:{sample_index}:{experiment_index}:{lo:g}-{hi:g}",
            str(sample_index), list(times), trace, lo, hi, 0, tuple(issues),
        ) for (lo, hi), trace in zip(windows, traces)]

    def get_xic(self, mz_lower, mz_upper, sample_index=0, experiment_index=0, **kwargs) -> XicChromatogram:
        """Extract one profile-count m/z window; see get_scan_xics."""
        return self.get_scan_xics([(mz_lower, mz_upper)], sample_index, experiment_index, **kwargs)[0]

    def open_timeseries(self):
        """Open this acquisition's device sidecar as a separate context manager.

        Channel sample IDs are retained verbatim; no sample association is
        inferred from the WIFF2 container's IDs.
        """
        from .timeseries import open_timeseries
        return open_timeseries(self.wiff_path.with_suffix(".timeseries.data"))

    def get_sample_tic(self, sample_index: int = 0) -> Chromatogram:
        from heapq import merge
        sequences = []
        for experiment in self.get_experiments(sample_index):
            tic = self.get_experiment_tic(sample_index=sample_index, experiment_index=experiment.index)
            sequences.append(zip(tic.times, tic.intensities))
        merged = list(merge(*sequences, key=lambda item: item[0]))
        return Chromatogram(
            times=[item[0] for item in merged],
            intensities=[item[1] for item in merged],
        )

    def prefetch_experiment(
        self,
        sample_index: int = 0,
        experiment_index: int | None = None,
    ) -> None:
        """Pre-fetch all scanItems for an experiment into memory.

        This eliminates per-spectrum SQLite round-trips when iterating over
        many cycles.  Call this before ``iter_spectra`` or repeated
        ``get_spectrum`` calls for the same experiment.

        If **experiment_index** is None, all experiments for the sample are
        pre-fetched.
        """
        self._sample_row(sample_index)
        if experiment_index is not None:
            rows = self._scan_by_experiment.get((sample_index, experiment_index), [])
            for row in rows:
                key = (sample_index, row.experiment_index, row.cycle_index)
                self._prefetch_cache[key] = row
        else:
            for (scan_sample_index, _), rows in self._scan_by_experiment.items():
                if scan_sample_index != sample_index:
                    continue
                for row in rows:
                    key = (sample_index, row.experiment_index, row.cycle_index)
                    self._prefetch_cache[key] = row

    def clear_prefetch(self) -> None:
        """Clear the pre-fetch cache."""
        self._prefetch_cache.clear()

    def get_cycle_times(self, sample_index: int = 0, experiment_index: int = 0) -> list[float]:
        key = (sample_index, experiment_index)
        if key in self._cycle_times_cache:
            return self._cycle_times_cache[key]
        times = self.get_experiment_tic(
            sample_index=sample_index, experiment_index=experiment_index
        ).times
        self._cycle_times_cache[key] = times
        return times

    # ------------------------------------------------------------------ #
    # spectra
    # ------------------------------------------------------------------ #
    def get_spectrum(
        self,
        sample_index: int = 0,
        experiment_index: int = 0,
        cycle_index: int = 0,
        centroid: bool = False,
        return_arrays: bool = False,
        *,
        centroid_method: str = "sciex",
        centroid_percentage: float = 50.0,
        intensity_mode: str = "height",
        noise_level: float = 0.0,
        framing_zeros: int = 0,
    ) -> SpectrumData:
        if not isinstance(framing_zeros, int) or framing_zeros < 0:
            raise ValueError("framing_zeros must be a nonnegative integer")
        row = self._scan_item(sample_index, experiment_index, cycle_index)
        mz, intensities = self._decode_spectrum(sample_index, experiment_index, row)

        if centroid:
            mz, intensities = self._centroid_profile(
                row, mz, intensities, centroid_method,
                centroid_percentage, intensity_mode, noise_level,
            )
        elif not return_arrays:
            # Ensure float dtype for consistency before converting to list
            if intensities.dtype != np.float64:
                intensities = intensities.astype(np.float64)

        if framing_zeros and len(mz):
            from .centroid import add_framing_zeros
            delta = row.slope * row.tdc_resolution * self._time_bins_to_sum(sample_index, experiment_index)
            mz, intensities = add_framing_zeros(
                mz, intensities, lambda mass: 2 * delta * math.sqrt(mass) + delta * delta,
                half_insert=framing_zeros,
            )
            mz, intensities = np.asarray(mz), np.asarray(intensities, dtype=np.float64)

        if not return_arrays:
            # Convert to Python lists at the API boundary for backward compatibility
            mz = mz.tolist() if isinstance(mz, np.ndarray) else list(mz)
            intensities = intensities.tolist() if isinstance(intensities, np.ndarray) else list(intensities)

        precursor_mz = self._precursor_mz(row)
        target, lower, upper = self._isolation_window(row)
        return SpectrumData(
            sample_index=sample_index,
            experiment_index=experiment_index,
            cycle_index=cycle_index,
            scan_time=row.retention_time,
            mz=mz,
            intensities=intensities,
            centroided=centroid,
            precursor_mz=precursor_mz,
            isolation_target_mz=target,
            isolation_lower_offset=lower,
            isolation_upper_offset=upper,
            acquisition=row.acquisition,
            issues=self._scan_issues(row),
        )

    def _centroid_profile(
        self, row: _ScanRow, mz, intensities, method="sciex",
        percentage=50.0, intensity_mode="height", noise_level=0.0,
    ) -> tuple[np.ndarray, np.ndarray]:
        calibration = None
        if len(mz):
            calibration = TofCalibration(row.slope, row.delay, row.tdc_resolution)
        return _centroid_impl(
            mz, intensities, centroid_percentage=percentage, return_arrays=True,
            method=method, intensity_mode=intensity_mode, noise_level=noise_level,
            calibration=calibration,
            number_of_time_bins_to_sum=self._time_bins_to_sum(
                row.sample_index, row.experiment_index,
            ),
        )

    def centroid_spectrum(
        self, spectrum: SpectrumData, *, centroid_percentage=50.0,
        method="sciex", intensity_mode="height", noise_level=0.0,
    ) -> tuple[np.ndarray, np.ndarray]:
        """Centroid a decoded profile using this acquisition's TOF calibration.

        Returns NumPy arrays. The spectrum must originate from this reader;
        indices identify the scan whose calibration and bin summing are used.
        """
        if spectrum.centroided:
            raise ValueError("spectrum is already centroided")
        row = self._scan_item(
            spectrum.sample_index, spectrum.experiment_index, spectrum.cycle_index,
        )
        return self._centroid_profile(
            row, spectrum.mz, spectrum.intensities,
            method, centroid_percentage, intensity_mode, noise_level,
        )

    def get_spectrum_metadata(
        self,
        sample_index: int = 0,
        experiment_index: int = 0,
        cycle_index: int = 0,
    ) -> SpectrumMetadata:
        row = self._scan_item(sample_index, experiment_index, cycle_index)
        point_count = self._decode_point_count(sample_index, experiment_index, row)
        experiment = self._experiment_info(sample_index, experiment_index)
        precursor_mz = self._precursor_mz(row)
        target, lower, upper = self._isolation_window(row)
        return SpectrumMetadata(
            sample_index=sample_index,
            experiment_index=experiment_index,
            cycle_index=cycle_index,
            scan_time=row.retention_time,
            scan_type=experiment.scan_type,
            ms_level=experiment.ms_level,
            polarity=experiment.polarity,
            point_count=point_count,
            precursor_mz=precursor_mz,
            isolation_target_mz=target,
            isolation_lower_offset=lower,
            isolation_upper_offset=upper,
            acquisition=row.acquisition,
            issues=self._scan_issues(row),
        )

    def iter_spectra(
        self, sample_index: int = 0, experiment_index: int = 0,
        limit: int | None = None, return_arrays: bool = False, *,
        cycle_range=None, time_range=None, centroid=False,
        centroid_method="sciex", centroid_percentage=50.0,
        intensity_mode="height", noise_level=0.0, framing_zeros=0,
    ) -> Iterator[SpectrumData]:
        """Read stored cycles, optionally filtering inclusive ID/time bounds.

        Time bounds use minutes. Limit counts matching records, including
        flagged and genuinely empty scans; missing cycle IDs are never probed.
        """
        self._experiment_info(sample_index, experiment_index)
        if limit is not None and limit < 0:
            raise ValueError("limit must be nonnegative")
        for name, bounds in (("cycle_range", cycle_range), ("time_range", time_range)):
            if bounds is not None and (len(bounds) != 2 or not all(math.isfinite(v) for v in bounds) or bounds[0] > bounds[1]):
                raise ValueError(f"{name} must contain two finite, ordered bounds")
        emitted = 0
        for row in self._scan_by_experiment.get((sample_index, experiment_index), []):
            if cycle_range is not None and not cycle_range[0] <= row.cycle_index <= cycle_range[1]:
                continue
            if time_range is not None and not time_range[0] <= row.retention_time <= time_range[1]:
                continue
            if limit is not None and emitted >= limit:
                break
            yield self.get_spectrum(
                sample_index, experiment_index, row.cycle_index,
                centroid=centroid, return_arrays=return_arrays,
                centroid_method=centroid_method, centroid_percentage=centroid_percentage,
                intensity_mode=intensity_mode, noise_level=noise_level, framing_zeros=framing_zeros,
            )
            emitted += 1

    def get_cycle_indices(self, sample_index=0, experiment_index=0) -> list[int]:
        """Actual stored cycle IDs, aligned with get_cycle_times and experiment TIC."""
        self._experiment_info(sample_index, experiment_index)
        return [row.cycle_index for row in self._scan_by_experiment.get((sample_index, experiment_index), [])]

    # ------------------------------------------------------------------ #
    # internals
    # ------------------------------------------------------------------ #
    def _sample_row(self, sample_index: int) -> _SampleRow:
        row = self._sample_rows.get(sample_index)
        if row is None:
            raise IndexError(f"sample_index out of range: {sample_index}")
        return row

    def _experiment_info(self, sample_index: int, experiment_index: int) -> ExperimentInfo:
        key = (sample_index, experiment_index)
        if key in self._experiment_info_cache:
            return self._experiment_info_cache[key]
        raise IndexError(f"experiment_index out of range: {experiment_index}")

    def _experiment_ms_level(self, sample_index: int, experiment_index: int) -> int:
        return self._experiment_info(sample_index, experiment_index).ms_level

    def _time_bins_to_sum(self, sample_index: int, experiment_index: int) -> int:
        key = (sample_index, experiment_index)
        if key in self._time_bins_cache:
            return self._time_bins_cache[key]
        self._experiment_info(sample_index, experiment_index)
        return 1

    def _scan_item(self, sample_index: int, experiment_index: int, cycle_index: int) -> _ScanRow:
        cache_key = (sample_index, experiment_index, cycle_index)
        if cache_key in self._prefetch_cache:
            return self._prefetch_cache[cache_key]
        row = self._scan_cache.get(cache_key)
        if row is None:
            raise IndexError(
                f"No scan for sample={sample_index} experiment={experiment_index} cycle={cycle_index}"
            )
        return row

    def _scan_stream(self, row):
        if row.size < 0:
            self._flag("invalid_record_bounds", "Negative stored scan size", row)
            return None
        if row.size == 0:
            if row.tic:
                self._flag("empty_record_nonzero_tic", "Zero-size record has a nonzero stored TIC", row)
            return None
        if row.offset < 0:
            self._flag("invalid_record_bounds", "Negative stored scan offset", row)
            return None
        data = self._scan
        if self._scan_file_issue:
            self._flag("scan_file_unavailable", self._scan_file_issue, row)
            return None
        start = _SCAN_DATA_OFFSET + row.offset
        stop = start + row.size
        if start >= len(data):
            self._flag("record_out_of_bounds", "Scan starts beyond available companion data", row)
            return None
        if stop > len(data):
            self._flag("truncated_record", "Scan extends beyond available companion data; recovering complete tokens", row)
            stop = len(data)
        sentinel = data.find(_SCAN_SENTINEL, start, stop)
        if sentinel < 0:
            self._flag("missing_tof_marker", "Nonempty record has no supported TOF marker", row)
            return None
        stream = self._scan_buffer[sentinel:stop]
        end, error = safe_tof_prefix(np.frombuffer(stream, dtype=np.uint8))
        if error:
            code, message = {
                1: ("truncated_tof_header", "TOF marker lacks its starting-bin header"),
                2: ("truncated_tof_token", "TOF token lacks its intensity/run-length bytes"),
                3: ("invalid_tof_token", "Reserved TOF token encountered"),
            }[error]
            self._flag(code, message, row)
        return stream[:end] if end >= 8 else None

    def _decode_scan(self, sample_index, experiment_index, row, calibrated):
        empty = (np.empty(0, dtype=np.float64), np.empty(0, dtype=np.float64))
        stream = self._scan_stream(row)
        if stream is None:
            return empty
        n = self._time_bins_to_sum(sample_index, experiment_index)
        if (not all(math.isfinite(value) for value in (row.slope, row.delay, row.tdc_resolution))
                or row.slope <= 0 or row.tdc_resolution <= 0 or n <= 0):
            self._flag("invalid_calibration", "Scan has invalid TOF calibration or bin summing", row)
            return empty
        kwargs = {"cal_a": row.slope, "cal_t0": row.delay, "time_resolution": row.tdc_resolution} if calibrated else {}
        try:
            mz, intensities = decompress_tof(stream, number_of_time_bins_to_sum=n,
                                            return_arrays=True, **kwargs)
        except (ValueError, IndexError, OverflowError) as error:
            self._flag("tof_decode_failed", f"TOF decoding failed: {error}", row)
            return empty
        if calibrated and (not np.all(np.isfinite(mz)) or np.any(np.diff(mz) <= 0)):
            self._flag("invalid_mass_axis", "Decoded mass axis is nonfinite or non-increasing", row)
            return empty
        stored_tic = row.acquisition.tic if row.acquisition is not None else row.tic
        if stored_tic is not None and not np.isclose(float(np.sum(intensities)), stored_tic, rtol=1e-6, atol=1e-8):
            self._flag("tic_mismatch", "Recovered intensity sum differs from stored TIC", row, severity="warning")
        if row.acquisition is not None and row.acquisition.base_peak_intensity is not None:
            maximum = float(np.max(intensities)) if len(intensities) else 0.0
            if not np.isclose(maximum, row.acquisition.base_peak_intensity, rtol=1e-6, atol=1e-8):
                self._flag("base_peak_mismatch", "Recovered base-peak intensity differs from stored value", row, severity="warning")
        return mz, intensities

    def _decode_point_count(self, sample_index, experiment_index, row) -> int:
        key = (sample_index, experiment_index, row.cycle_index)
        if key not in self._point_count_cache:
            points, _ = self._decode_scan(sample_index, experiment_index, row, True)
            self._point_count_cache[key] = len(points)
        return self._point_count_cache[key]

    def _decode_spectrum(self, sample_index, experiment_index, row):
        return self._decode_scan(sample_index, experiment_index, row, True)

    @staticmethod
    def _precursor_mz(row: _ScanRow) -> float | None:
        return row.precursor_mass

    @staticmethod
    def _isolation_window(row: _ScanRow) -> tuple[float | None, float | None, float | None]:
        center = row.center_mass
        width = row.center_mass_width
        if center is None:
            return None, None, None
        if width is None:
            return center, None, None
        half = width / 2.0
        return center, half, half
