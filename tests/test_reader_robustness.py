"""Synthetic acquisition tests for recovery, sparse IDs and stored metadata."""

import base64
import json
import sqlite3
import struct
from dataclasses import asdict

import pytest

from pyx500r import open_wiff2


def packed(payload=b"\x0a\x14\xff"):
    return b"\xff" * 4 + struct.pack("<I", 1000) + payload


@pytest.fixture
def acquisition(tmp_path, monkeypatch):
    from pyx500r import reader as reader_module

    monkeypatch.setattr(
        reader_module, "decrypt_database", lambda path, password: path.read_bytes()
    )

    def create(
        *,
        stream=None,
        size=None,
        offset=None,
        slope=0.01,
        missing=False,
        empty_tic=0,
        first_tic=30,
    ):
        path = tmp_path / "synthetic.wiff2"
        if path.exists():
            path.unlink()
        scan_path = path.with_suffix(".wiff.scan")
        first = b"HEAD" + (packed() if stream is None else stream)
        last = b"HEAD" + packed()
        scan_path.write_bytes(b"\0" * 44 + first + last)
        if missing:
            scan_path.unlink()
        with sqlite3.connect(path) as conn:
            conn.executescript("""
                CREATE TABLE sample (sample_id INTEGER, sample_index INTEGER, guid TEXT,
                    name TEXT, file_path TEXT, created_date TEXT, deviceRunInfo_id INTEGER,
                    injection_volume REAL, comment TEXT);
                INSERT INTO sample VALUES (101,4,'guid','sample','original.wiff2',
                    '2026-01-01T00:00:00Z',8,0.0,NULL);
                CREATE TABLE device_identifier (device_identifier_id INTEGER, device_type INTEGER,
                    device_model TEXT, device_model_name TEXT, serial_number TEXT, extra TEXT);
                INSERT INTO device_identifier VALUES (1,0,'X500','QTOF','SN','preserved');
                CREATE TABLE experimentRunInfo (experiment_id INTEGER, deviceRunInfo_id INTEGER,
                    name TEXT, polarity INTEGER, idaType INTEGER, timeBinsToSum INTEGER, ce REAL, ces REAL);
                INSERT INTO experimentRunInfo VALUES (3,8,'TOFMSMS',1,2,4,35,15);
                CREATE TABLE scanItems (sample_id INTEGER, scanIndex INTEGER,
                    experiment_index INTEGER, cycleIndex INTEGER, retentionTime REAL,
                    tic REAL, size INTEGER, offset INTEGER, slope REAL, delay REAL, tdcResolution REAL,
                    precursorMass REAL, centerMass REAL, centerMassWidth REAL,
                    precursorCharge INTEGER, ce REAL, bpc REAL,
                    massRangeStart REAL, unknown_field TEXT, scanItem_Data BLOB);
                CREATE TABLE method (method_id INTEGER, payload BLOB, note TEXT);
            """)
            for scan_id, cycle, position, length, tic in [
                (10, 2, 0, len(first), first_tic),
                (11, 7, 0, 0, empty_tic),
                (12, 11, len(first), len(last), 30),
            ]:
                if cycle == 2:
                    position = position if offset is None else offset
                    length = length if size is None else size
                conn.execute(
                    "INSERT INTO scanItems VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
                    (
                        101,
                        scan_id,
                        3,
                        cycle,
                        float(cycle),
                        tic,
                        length,
                        position,
                        slope if cycle == 2 else 0.01,
                        0,
                        0.001,
                        250.0,
                        250.0,
                        2.0,
                        1,
                        35.0,
                        20.0 if tic else 0.0,
                        0.0,
                        "extra",
                        b"\x00\xffraw",
                    ),
                )
            conn.execute(
                "INSERT INTO method VALUES (?,?,?)", (1, b"\x00\xffmethod", None)
            )
        return open_wiff2(path)

    return create


def codes(result):
    return {issue.code for issue in result.issues}


def test_sparse_cycles_and_genuine_empty(acquisition):
    with acquisition() as reader:
        spectra = list(reader.iter_spectra(4, 3))
        assert [s.cycle_index for s in spectra] == [2, 7, 11]
        assert reader.get_cycle_indices(4, 3) == [2, 7, 11]
        assert reader.get_cycle_times(4, 3) == [2.0, 7.0, 11.0]
        assert [s.read_status for s in spectra] == ["ok", "empty", "ok"]
        assert [s.cycle_index for s in reader.iter_spectra(4, 3, limit=2)] == [2, 7]
        assert list(reader.iter_spectra(4, 3, limit=0)) == []
        assert reader.read_issues == ()
        with pytest.raises(IndexError):
            reader.get_spectrum(4, 3, 0)
        with pytest.raises(ValueError):
            list(reader.iter_spectra(4, 3, limit=-1))


@pytest.mark.parametrize(
    "stream,code,count",
    [
        (b"no marker", "missing_tof_marker", 0),
        (b"\xff" * 4 + b"\0" * 3, "truncated_tof_header", 0),
        (packed(b"\x0a\x7e\x01"), "truncated_tof_token", 1),
        (packed(b"\x0a\x7f"), "invalid_tof_token", 1),
    ],
)
def test_bad_record_is_flagged_and_iteration_continues(
    acquisition, stream, code, count
):
    with acquisition(stream=stream) as reader:
        spectra = list(reader.iter_spectra(4, 3, return_arrays=True))
        assert len(spectra[0].mz) == count
        assert code in codes(spectra[0]) and spectra[0].has_errors
        assert spectra[0].read_status == ("partial" if count else "error")
        assert spectra[-1].read_status == "ok"
        meta = reader.get_spectrum_metadata(4, 3, 2)
        assert meta.point_count == count and code in codes(meta)
        before = reader.read_issues
        reader.get_spectrum(4, 3, 2)
        assert before == reader.read_issues  # Diagnostics are deduplicated.


@pytest.mark.parametrize(
    "kwargs,code",
    [
        ({"size": 10**6}, "truncated_record"),
        ({"size": -1}, "invalid_record_bounds"),
        ({"offset": -1}, "invalid_record_bounds"),
        ({"offset": 10**6}, "record_out_of_bounds"),
        ({"slope": 0}, "invalid_calibration"),
    ],
)
def test_bounds_and_calibration(acquisition, kwargs, code):
    with acquisition(**kwargs) as reader:
        first, empty, last = list(reader.iter_spectra(4, 3))
        assert code in codes(first)
        assert first.has_errors
        assert last.read_status == "ok" and empty.read_status == "empty"


def test_inconsistent_empty_is_flagged(acquisition):
    with acquisition(empty_tic=10) as reader:
        assert "empty_record_nonzero_tic" in codes(reader.get_spectrum(4, 3, 7))


def test_intensity_mismatch_is_warning_and_data_is_kept(acquisition):
    with acquisition(stream=packed(b"\x0b\x15\xff")) as reader:
        result = reader.get_spectrum(4, 3, 2)
        assert result.intensities == [11.0, 21.0]
        assert codes(result) == {"tic_mismatch", "base_peak_mismatch"}
        assert result.read_status == "warning" and not result.has_errors


def test_missing_companion_preserves_metadata(acquisition):
    with acquisition(missing=True) as reader:
        assert reader.list_samples()[0].name == "sample"
        assert reader.read_issues[0].code == "scan_file_unavailable"
        scans = list(reader.iter_spectra(4, 3))
        assert [scan.read_status for scan in scans] == ["error", "empty", "error"]
        assert "scan_file_unavailable" in codes(scans[0])
        assert (
            reader.export_metadata()["tables"]["method"][0]["payload"]["size_bytes"]
            == 8
        )


def test_metadata_preserves_columns_nulls_zeros_and_blobs(acquisition, tmp_path):
    with acquisition() as reader:
        spec = reader.get_spectrum(4, 3, 2)
        meta = reader.get_spectrum_metadata(4, 3, 2)
        assert spec.acquisition == meta.acquisition
        assert meta.acquisition.collision_energy == 35.0
        assert meta.acquisition.precursor_charge == 1
        assert meta.acquisition.base_peak_intensity == 20.0
        assert meta.acquisition.mass_range_start == 0.0
        assert meta.acquisition.second_precursor_mz is None
        assert reader.list_samples()[0].stored_metadata["injection_volume"] == 0.0
        assert reader.list_samples()[0].stored_metadata["comment"] is None
        assert reader.get_experiments(4)[0].stored_metadata["ces"] == 15.0
        assert reader.list_instruments(4)[0].stored_metadata["extra"] == "preserved"
        stored = reader.get_stored_scan_metadata(4, 3, 2, include_blobs=True)
        assert stored["unknown_field"] == "extra"
        assert base64.b64decode(stored["scanItem_Data"]["data"]) == b"\x00\xffraw"
        path = tmp_path / "metadata.json"
        exported = reader.export_metadata(path, include_blobs=True)
        assert json.loads(path.read_text()) == exported
        assert exported["tables"]["method"][0]["note"] is None
        assert (
            base64.b64decode(exported["tables"]["method"][0]["payload"]["data"])
            == b"\x00\xffmethod"
        )
        json.dumps(asdict(meta), allow_nan=False)
        assert "data" not in reader.export_metadata()["tables"]["method"][0]["payload"]


def test_metadata_cli_completes_with_flagged_scan(acquisition, tmp_path):
    from pyx500r.cli import main

    reader = acquisition(stream=b"damaged")
    path = reader.wiff_path
    reader.close()
    output = tmp_path / "cli-export.json"
    assert main(["metadata", str(path), "-o", str(output), "--validate-scans"]) == 0
    exported = json.loads(output.read_text())
    assert any(
        issue["code"] == "missing_tof_marker" for issue in exported["read_issues"]
    )
    assert len(exported["tables"]["scanItems"]) == 3


def test_bridge_uses_actual_cycle_ids_and_preserves_issues(acquisition):
    from pyx500r.bridge import ExtractionWindow, WiffQSessionBridge

    reader = acquisition(stream=b"damaged")
    # Exercise the actual bridge extraction against a sparse, partly damaged acquisition.
    bridge = WiffQSessionBridge.__new__(WiffQSessionBridge)
    bridge.get_extraction_window = lambda index: ExtractionWindow(
        period=0, experiment=3, mz_center=0.5, mz_half_window=0.5
    )
    bridge._resolve_wiff = lambda index: (reader, 4)
    bridge._qsession = None
    with reader:
        xic = bridge.extract_xic(0, 0)
        assert xic.times == [2.0, 7.0, 11.0]
        assert xic.intensities == [0.0, 0.0, 30.0]
        assert "missing_tof_marker" in {issue.code for issue in xic.issues}


def test_zero_only_compressed_stream_is_legitimately_empty(acquisition):
    with acquisition(stream=packed(b"\x00\xff"), first_tic=0) as reader:
        spectrum = reader.get_spectrum(4, 3, 2)
        assert spectrum.read_status == "empty" and spectrum.issues == ()


def test_profile_xics_filters_and_bpc_preserve_sparse_cycles(acquisition):
    with acquisition() as reader:
        xics = reader.get_scan_xics([(0,1),(2,3)],4,3,cycle_range=(3,11))
        assert xics[0].times == [7,11]
        assert xics[0].intensities == [0,30]
        assert xics[1].intensities == [0,0]
        assert reader.get_experiment_bpc(4,3).intensities == [20,0,20]
        spectra = list(reader.iter_spectra(4,3,time_range=(3,12),limit=1))
        assert [s.cycle_index for s in spectra] == [7]
        framed = reader.get_spectrum(4,3,2,framing_zeros=1)
        assert framed.intensities == [0,10,20,0]


def test_xic_corruption_flags_and_continues(acquisition):
    with acquisition(stream=b'bad') as reader:
        trace = reader.get_xic(0,1,4,3)
        assert trace.times == [2,7,11]
        assert trace.intensities[-1] == 30
        assert trace.has_errors
        assert trace.read_status == 'partial'


def test_precursor_index_uses_actual_sample_ids(acquisition,monkeypatch):
    import pyx500r.index as module
    monkeypatch.setattr(module,'decrypt_database',lambda path,password:path.read_bytes())
    with acquisition() as reader:
        index = module.build_precursor_index(reader.wiff_path)
    assert index.indices == [(4,3,2),(4,3,7),(4,3,11)]
