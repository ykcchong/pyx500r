"""Validated SQLite snapshots without leaving decrypted temporary files behind."""

import sqlite3
import tempfile
from pathlib import Path


def connect_snapshot(raw: bytes) -> sqlite3.Connection:
    conn = sqlite3.connect(":memory:")
    try:
        if hasattr(conn, "deserialize"):
            conn.deserialize(raw)
            conn.execute("SELECT name FROM sqlite_master").fetchall()
            return conn
    except sqlite3.Error:
        pass
    conn.close()
    # Some SQLite builds cannot deserialize databases with reserved page bytes.
    with tempfile.TemporaryDirectory(prefix="pyx500r-") as directory:
        path = Path(directory) / "snapshot.db"
        path.write_bytes(raw)
        source = sqlite3.connect(path)
        target = sqlite3.connect(":memory:")
        try:
            source.execute("SELECT name FROM sqlite_master").fetchall()
            source.backup(target)
        except BaseException:
            target.close()
            raise
        finally:
            source.close()
    return target
