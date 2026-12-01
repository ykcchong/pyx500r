"""Read scalar device traces from SCIEX encrypted .timeseries.data sidecars.

Supported storage is format 1/version 1, with a single little-endian float64
value per trace_Detail row. Other layouts are preserved by metadata export
and reported as unsupported rather than interpreted as empty measurements.
"""

import json
import math
import struct
from dataclasses import asdict, dataclass, field
from pathlib import Path

from ._metadata import json_value
from ._sqlite import connect_snapshot
from .crypto import WIFF2_PASSWORD, decrypt_database
from .models import Chromatogram, ReadIssue


@dataclass(frozen=True)
class ChannelInfo:
    sample_id: int
    trace_id: str
    trace_type: str
    units: str | None
    device_id: str | None
    stored_metadata: dict = field(default_factory=dict, compare=False, repr=False)


class TimeSeriesReader:
    """Device traces indexed by stored sample ID, trace ID and trace type."""

    def __init__(self, path, password=WIFF2_PASSWORD):
        self.path = Path(path).resolve()
        self._conn = connect_snapshot(decrypt_database(self.path, password))
        import sqlite3

        self._conn.row_factory = sqlite3.Row
        self._issues = {}
        try:
            self._headers = [
                dict(row) for row in self._conn.execute("SELECT * FROM trace_Header")
            ]
        except BaseException:
            self._conn.close()
            self._conn = None
            raise

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.close()

    def close(self):
        if self._conn is not None:
            self._conn.close()
            self._conn = None

    @property
    def read_issues(self):
        return tuple(self._issues.values())

    def list_channels(self, sample_id=None):
        """List stored IDs; no inferred mapping to acquisition sample IDs."""
        return [
            ChannelInfo(
                row["sampleId"],
                row["traceId"],
                row["traceTypeId"],
                row.get("unitOfMeasure"),
                row.get("deviceRuntimeDescriptorId"),
                dict(row),
            )
            for row in self._headers
            if sample_id is None or row["sampleId"] == sample_id
        ]

    def get_channel(self, trace_id, *, sample_id=0, trace_type=None):
        """Return trace time in minutes and values in the stored units.

        Rows with undecodable measurements are skipped and flagged. Valid
        measurements and their original timestamps survive other bad rows.
        """
        headers = [
            h
            for h in self._headers
            if h["sampleId"] == sample_id
            and h["traceId"] == trace_id
            and (trace_type is None or h["traceTypeId"] == trace_type)
        ]
        if len(headers) != 1:
            raise KeyError(
                "Channel is missing or ambiguous; specify its sample ID and trace type"
            )
        header = headers[0]
        issues, times, values = [], [], []

        def flag(code, message):
            issue = ReadIssue(
                code,
                message,
                record_id=f"{sample_id}:{trace_id}:{header['traceTypeId']}",
            )
            self._issues[(code, issue.record_id)] = issue
            if issue not in issues:
                issues.append(issue)

        if header.get("storageFormat") != 1 or header.get("storageFormatVersion") != 1:
            flag(
                "unsupported_channel_storage",
                "Only scalar format 1/version 1 is decoded.",
            )
            return Chromatogram([], [], issues=tuple(issues))
        # trace_Detail has no type column: shared trace IDs cannot be disambiguated.
        if (
            sum(
                h["sampleId"] == sample_id and h["traceId"] == trace_id
                for h in self._headers
            )
            > 1
        ):
            flag(
                "ambiguous_channel_storage",
                "Several trace types share this detail key.",
            )
            return Chromatogram([], [], issues=tuple(issues))
        for row in self._conn.execute(
            "SELECT timeOffsetMs,timeOffsetDataInBinary FROM trace_Detail WHERE sampleId=? AND traceOID=? ORDER BY timeOffsetMs",
            (sample_id, trace_id),
        ):
            timestamp, blob = row
            try:
                timestamp = float(timestamp)
            except (TypeError, ValueError):
                timestamp = float("nan")
            if (
                timestamp is None
                or not math.isfinite(timestamp)
                or not isinstance(blob, (bytes, bytearray, memoryview))
                or len(blob) != 8
            ):
                flag(
                    "invalid_channel_point",
                    "A channel point has an invalid timestamp or scalar payload.",
                )
                continue
            value = struct.unpack("<d", blob)[0]
            if not math.isfinite(value):
                flag("nonfinite_channel_point", "A channel value is nonfinite.")
                continue
            times.append(timestamp / 60000)
            values.append(value)
        return Chromatogram(times, values, issues=tuple(issues))

    def export_metadata(self, path=None, *, include_blobs=False):
        schema = dict(
            self._conn.execute(
                "SELECT name,sql FROM sqlite_master WHERE type='table' AND name NOT LIKE 'sqlite_%'"
            )
        )
        tables = {}
        for name in schema:
            quoted = '"' + name.replace('"', '""') + '"'
            tables[name] = [
                dict(row) for row in self._conn.execute(f"SELECT * FROM {quoted}")
            ]
        result = {
            "format": "pyx500r.timeseries.metadata.v1",
            "source": str(self.path),
            "schema": schema,
            "tables": json_value(tables, include_blobs),
            "diagnostics_scope": "encountered_reads",
            "read_issues": [asdict(i) for i in self.read_issues],
        }
        if path is not None:
            Path(path).write_text(
                json.dumps(result, indent=2, allow_nan=False), encoding="utf-8"
            )
        return result


def open_timeseries(path, password=WIFF2_PASSWORD):
    return TimeSeriesReader(path, password)
