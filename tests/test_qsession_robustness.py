import base64
import sqlite3
import struct
from types import SimpleNamespace

import numpy as np
import pytest

from pyx500r import open_qsession


@pytest.fixture
def session(tmp_path, monkeypatch):
    import pyx500r.qsession as module

    path = tmp_path / "synthetic.qsession"
    with sqlite3.connect(path) as db:
        db.executescript("""
          CREATE TABLE XicRawTable (ID TEXT PRIMARY KEY,SampleKey TEXT,Xdata BLOB,Ydata BLOB,status INTEGER);
          CREATE TABLE extra (zero INTEGER, opaque BLOB, nullable TEXT);
          INSERT INTO extra VALUES (0,X'00ff',NULL);
        """)
        for name, x, y in [
            (
                "300.000000-301.000000",
                struct.pack("<3d", 1, 2, 3),
                struct.pack("<3d", 4, 5, 6),
            ),
            (
                "4e2-4.01e2",
                struct.pack("<3d", 1, 2, 3) + b"x",
                struct.pack("<2d", 8, 9),
            ),
            ("unknown", struct.pack("<d", 1), struct.pack("<d", float("nan"))),
        ]:
            db.execute(
                "INSERT INTO XicRawTable VALUES (?,?,?,?,?)",
                (f"[0:0]_X XicScan sample {name}", "sample", x, y, 0),
            )
    attempts = []

    def decrypt(path, password, *, page_size):
        attempts.append(page_size)
        return b"garbage" if page_size == 4096 else path.read_bytes()

    monkeypatch.setattr(module, "decrypt_database", decrypt)
    with open_qsession(path) as reader:
        yield reader, attempts


def test_page_probe_validates_before_acceptance(session):
    _, attempts = session
    assert attempts == [4096, 1024]


def test_failure_is_an_oserror_not_uninitialized_connection(tmp_path, monkeypatch):
    import pyx500r.qsession as module

    path = tmp_path / "bad.qsession"
    path.write_bytes(b"bad")
    monkeypatch.setattr(module, "decrypt_database", lambda *a, **kw: b"bad")
    with pytest.raises(OSError, match="Cannot open qsession"):
        open_qsession(path)


def test_xic_prefix_recovery_cache_types_and_unknown_ids(session):
    reader, _ = session
    assert len(reader.list_xics()) == 3
    arrays = list(reader.iter_xics(return_arrays=True))
    lists = list(reader.iter_xics())
    assert all(isinstance(x.times, np.ndarray) for x in arrays)
    assert all(isinstance(x.times, list) for x in lists)
    partial = next(x for x in lists if x.mz_lower == 400)
    assert partial.times == [1, 2]
    assert partial.intensities == [8, 9]
    assert partial.read_status == "partial"
    assert {i.code for i in partial.issues} == {
        "truncated_xdata",
        "xic_length_mismatch",
    }
    unknown = next(x for x in lists if x.xic_id.endswith("unknown"))
    assert unknown.read_status == "error"
    assert unknown.has_errors
    assert len(reader.get_xic(partial.xic_id).times) == 2


def test_metadata_preserves_unknown_tables_null_zero_and_blobs(session):
    reader, _ = session
    result = reader.export_metadata(include_blobs=True)
    row = result["tables"]["extra"][0]
    assert row["zero"] == 0 and row["nullable"] is None
    assert base64.b64decode(row["opaque"]["data"]) == b"\x00\xff"


def test_v1_chromatogram_uses_tolerant_lookup(session, monkeypatch):
    reader, _ = session
    monkeypatch.setattr(
        reader,
        "_load_multidata",
        lambda: {
            "samples": [{"sample_signature": "sample"}],
            "compounds": [
                {"extraction_values1": [300.0], "extraction_values2": [301.0]}
            ],
        },
    )
    chrom = reader.get_chromatogram(0, 0)
    assert chrom.times == [1, 2, 3]


def test_v2_chromatogram_does_not_use_v1_rtparts(session, monkeypatch):
    reader, _ = session
    reader._is_v2 = True
    monkeypatch.setattr(
        reader, "get_sample", lambda index: SimpleNamespace(sample_signature="sample")
    )
    monkeypatch.setattr(
        reader,
        "_v2_xic_result",
        lambda *args: {"_extractionMass": 300.5, "_extractionWidth": 1},
    )
    monkeypatch.setattr(
        reader, "_load_multidata", lambda: pytest.fail("V2 must not request RTParts")
    )
    assert reader.get_chromatogram(7, 12).times == [1, 2, 3]


def test_v2_sparse_matrix_and_duplicate_compound_revisions(session, monkeypatch):
    reader, _ = session
    reader._is_v2 = True
    reader._conn.executescript("""CREATE TABLE QualPeak (PeakIndex INTEGER, QuantResultId INTEGER,
        QuantSampleId INTEGER, CompoundName TEXT, Formula TEXT, BaseMass REAL, ExtractionMass REAL, ExtractionWidth REAL);
        INSERT INTO QualPeak VALUES (4,1,2,'old','C',100,100,1);
        INSERT INTO QualPeak VALUES (4,2,2,'new','C',101,101,2);
        INSERT INTO QualPeak VALUES (4,2,8,'duplicate','C',101,101,2);
        INSERT INTO QualPeak VALUES (9,2,8,'second','C',201,201,2);""")
    monkeypatch.setattr(
        reader,
        "list_samples",
        lambda: [SimpleNamespace(index=1), SimpleNamespace(index=7)],
    )
    peaks = [
        SimpleNamespace(sample_index=1, compound_index=4),
        SimpleNamespace(sample_index=7, compound_index=9),
    ]
    monkeypatch.setattr(reader, "iter_peaks", lambda: iter(peaks))
    compounds = reader.list_compounds()
    assert [c.name for c in compounds] == ["new", "second"]
    assert compounds[0].precursor_mass == 101
    matrix = reader.results_matrix()
    assert matrix == [[peaks[0], None], [None, peaks[1]]]


def test_session_recalculation_excludes_qc_and_preserves_bad_samples(
    session, monkeypatch
):
    reader, _ = session
    definition = SimpleNamespace(
        regression_type=0,
        regression_weighting=0,
        regression_area=True,
        use_auto_regression=False,
        internal_std_name=None,
    )
    monkeypatch.setattr(reader, "list_compounds", lambda: [definition])
    samples = [
        SimpleNamespace(index=i, sample_type=t, dilution_factor=1)
        for i, t in [(0, 1), (3, 1), (7, 2), (8, 0), (9, 0)]
    ]
    monkeypatch.setattr(reader, "list_samples", lambda: samples)

    def peak(si, ci):
        return SimpleNamespace(
            valid_integration=si != 8,
            corrected_area={0: 2, 3: 6, 7: 999, 8: 3, 9: 8}[si],
            use_for_calibration=True,
            actual_concentration={0: 1, 3: 3, 7: 4, 8: 0, 9: 0}[si],
        )

    monkeypatch.setattr(reader, "get_peak", peak)
    result = reader.recalculate_compound(0)
    assert result.calibrator_sample_indices == (0, 3)
    assert result.results[-1].concentration == pytest.approx(4)
    assert not result.results[-2].is_good


def test_xic_result_mapping_rejects_ambiguous_partitions():
    from pyx500r.xic_gap import build_xic_index

    with pytest.raises(ValueError, match="ambiguous"):
        build_xic_index([{"_index": 0}], 2)
    with pytest.raises(ValueError, match="indices"):
        build_xic_index([{"_index": 0}, {"_index": 0}], 1, num_compounds=2)
    assert build_xic_index([], 0) == {}
    blobs = [{"_index": 0}, {"__decode_error__": "bad"}, {"_index": 0}, {"_index": 1}]
    mapped = build_xic_index(blobs, 2, num_compounds=2)
    assert set(mapped) == {(0, 0), (1, 0), (1, 1)}


def test_corrupt_rtparts_does_not_abort_other_xic_reads(session):
    reader, _ = session
    reader._conn.executescript(
        "CREATE TABLE RTParts (ATRecordTimeStamp INTEGER,PartId INTEGER,PartContent BLOB); INSERT INTO RTParts VALUES (1,0,X'0000');"
    )
    assert reader.list_compounds() == []
    assert list(reader.iter_samples()) == []
    assert {i.code for i in reader.read_issues} >= {
        "rtparts_compound_decode_error",
        "rtparts_decode_error",
    }
    assert len(list(reader.iter_xics())) == 3


def test_window_fallback_respects_period_and_ambiguity(session):
    reader, _ = session
    blob = struct.pack("<d", 1)
    reader._conn.execute(
        "INSERT INTO XicRawTable VALUES (?,?,?,?,?)",
        ("[1:2]_X XicScan sample 300.0-301.0", "sample", blob, blob, 0),
    )
    assert reader.get_xic_by_mz_range("sample", 300, 301, require_unique=True) is None
    match = reader.get_xic_by_mz_range(
        "sample", 300, 301, group_index=1, replicate_index=2, require_unique=True
    )
    assert match.xic_id.startswith("[1:2]")


def test_session_manual_reintegration_returns_new_peaks_and_scaled_concentrations(
    session, monkeypatch
):
    reader, _ = session
    definition = SimpleNamespace(
        regression_type=0,
        regression_weighting=0,
        regression_area=True,
        use_auto_regression=False,
        internal_std_name=None,
    )
    monkeypatch.setattr(reader, "list_compounds", lambda: [definition])
    samples = [
        SimpleNamespace(index=i, sample_type=1 if i < 2 else 0, dilution_factor=1)
        for i in range(3)
    ]
    monkeypatch.setattr(reader, "list_samples", lambda: samples)
    concentrations = [1, 3, 4]

    def peak(si, ci):
        return SimpleNamespace(
            start_rt=0,
            end_rt=2,
            start_y=0,
            end_y=0,
            use_for_calibration=True,
            actual_concentration=concentrations[si],
        )

    monkeypatch.setattr(reader, "get_peak", peak)
    monkeypatch.setattr(
        reader,
        "get_chromatogram",
        lambda si, ci: SimpleNamespace(
            times=[0, 1, 2], intensities=[0, 2 * concentrations[si], 0], issues=()
        ),
    )
    result = reader.recalculate_compound(0, integration="manual", area_scale_factor=60)
    assert result.records[-1].integrated_peak.area == 8
    assert result.records[-1].response == 480
    assert result.results[-1].concentration == pytest.approx(4)


@pytest.mark.parametrize(
    "bounds,lower,upper", [("1e-3-2e-3", 0.001, 0.002), ("1.2E+04-2E+04", 12000, 20000)]
)
def test_scientific_notation_xic_bounds(session, bounds, lower, upper):
    reader, _ = session
    info = reader._parse_xic_id("[0:0]_X XicScan sample " + bounds, "sample", 0)
    assert info.mz_lower == lower and info.mz_upper == upper


def test_session_stored_automatic_flag_and_sample_ids(session, monkeypatch):
    reader, _ = session
    definition = SimpleNamespace(
        regression_type=0,
        regression_weighting=0,
        regression_area=True,
        use_auto_regression=True,
        internal_std_name=None,
    )
    monkeypatch.setattr(reader, "list_compounds", lambda: [definition])
    ids = [10, 20, 30, 40, 50, 99]
    values = dict(zip(ids, [2, 4, 100, 8, 10, 14]))
    samples = [
        SimpleNamespace(index=i, sample_type=0 if i == 99 else 1, dilution_factor=1)
        for i in ids
    ]
    monkeypatch.setattr(reader, "list_samples", lambda: samples)
    monkeypatch.setattr(
        reader, "_load_multidata", lambda: {"auto_regression_options": None}
    )
    monkeypatch.setattr(
        reader,
        "get_peak",
        lambda si, ci: SimpleNamespace(
            valid_integration=True,
            corrected_area=values[si],
            use_for_calibration=True,
            actual_concentration=ids.index(si) + 1,
        ),
    )
    result = reader.recalculate_compound(0)
    assert result.calibrator_sample_indices == (10, 20, 40, 50)
    assert result.excluded_calibrator_sample_indices == (30,)
    assert result.results[-1].concentration == pytest.approx(7)


def test_session_stored_method_replay_scales_area_and_isolates_failure(
    session, monkeypatch
):
    reader, _ = session
    parameters = dict(
        fManuallyIntegrated=True,
        fSmoothingType=2,
        fSmoothingHalfWindow=0,
        fManualXStart=0,
        fManualXEnd=2,
        fManualYStart=0,
        fManualYEnd=0,
    )
    definition = SimpleNamespace(
        regression_type=0,
        regression_weighting=0,
        regression_area=True,
        use_auto_regression=False,
        internal_std_name=None,
        integration_parameters=parameters,
    )
    monkeypatch.setattr(reader, "list_compounds", lambda: [definition])
    samples = [
        SimpleNamespace(index=i, sample_type=1 if i < 2 else 0, dilution_factor=1)
        for i in range(4)
    ]
    monkeypatch.setattr(reader, "list_samples", lambda: samples)
    monkeypatch.setattr(
        reader,
        "get_peak",
        lambda si, ci: SimpleNamespace(
            use_for_calibration=True,
            actual_concentration=si + 1,
            integration_parameters={"unsupported": True} if si == 2 else None,
        ),
    )
    monkeypatch.setattr(
        reader,
        "get_chromatogram",
        lambda si, ci: SimpleNamespace(
            times=[0, 1, 2],
            intensities=[0, 2 * (si + 1), 0],
            issues=(),
        ),
    )
    result = reader.recalculate_compound(0, integration="method")
    assert len(result.results) == 4
    assert not result.results[2].is_good
    assert result.results[-1].concentration == pytest.approx(4)
    assert result.records[-1].integrated_peak.area == 8
    assert result.records[-1].response == 480
    assert result.records[-1].area_scale_factor == 60
