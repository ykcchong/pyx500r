import base64
import sqlite3
import struct

from pyx500r import open_timeseries


def test_scalar_channels_recovery_units_metadata(tmp_path, monkeypatch):
    import pyx500r.timeseries as module

    path = tmp_path / "run.timeseries.data"
    with sqlite3.connect(path) as db:
        db.executescript("""CREATE TABLE trace_Header(sampleId INTEGER,traceId TEXT,traceTypeId TEXT,
            storageFormat INTEGER,storageFormatVersion INTEGER,unitOfMeasure TEXT,deviceRuntimeDescriptorId TEXT);
            CREATE TABLE trace_Detail(traceOID TEXT,sampleId INTEGER,timeOffsetMs REAL,timeOffsetDataInBinary BLOB);
            INSERT INTO trace_Header VALUES (4,'trace','Pressure',1,1,'bar','pump');
            INSERT INTO trace_Header VALUES (4,'unsupported','Voltage',8,1,'V','device');""")
        for t, blob in [
            (60000, struct.pack("<d", 12)),
            (120000, b"bad"),
            (180000, struct.pack("<d", 14)),
        ]:
            db.execute(
                "INSERT INTO trace_Detail VALUES (?,?,?,?)", ("trace", 4, t, blob)
            )
    monkeypatch.setattr(
        module, "decrypt_database", lambda path, password: path.read_bytes()
    )
    with open_timeseries(path) as reader:
        channels = reader.list_channels(4)
        assert channels[0].units == "bar"
        trace = reader.get_channel("trace", sample_id=4)
        assert trace.times == [1, 3] and trace.intensities == [12, 14]
        assert trace.read_status == "partial"
        assert reader.get_channel("unsupported", sample_id=4).read_status == "error"
        exported = reader.export_metadata(include_blobs=True)
        assert base64.b64decode(
            exported["tables"]["trace_Detail"][0]["timeOffsetDataInBinary"]["data"]
        ) == struct.pack("<d", 12)
