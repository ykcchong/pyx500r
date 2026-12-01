"""Lossless JSON encoding for stored SQLite metadata, including opaque BLOBs."""

import base64
import hashlib
import math


def json_value(value, include_blobs=False):
    if isinstance(value, bytes):
        result = {
            "encoding": "base64" if include_blobs else "omitted",
            "size_bytes": len(value),
            "sha256": hashlib.sha256(value).hexdigest(),
        }
        if include_blobs:
            result["data"] = base64.b64encode(value).decode("ascii")
        return result
    if isinstance(value, float) and not math.isfinite(value):
        return {"encoding": "nonfinite", "value": repr(value)}
    if isinstance(value, dict):
        return {key: json_value(item, include_blobs) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_value(item, include_blobs) for item in value]
    return value
