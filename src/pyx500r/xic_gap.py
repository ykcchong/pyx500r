"""Parser for XicManagerXic blobs embedded in the RTParts gap.

Each blob is a .NET BinaryFormatter serialised object.  Parsing is
delegated to the pure-Python ``nrbf`` library (``pip install nrbf``),
which implements the full MS-NRBF specification.
"""

from __future__ import annotations

import struct
from typing import Any

import nrbf


def parse_xic_blobs(raw: bytes | bytearray, *, errors: list[str] | None = None) -> list[dict[str, Any]]:
    """Parse all ``XicManagerXic`` blobs from the raw RTParts stream.

    Returns one dict per blob (Sample × Compound).  Field names use
    the original .NET conventions (e.g. ``_compoundName``,
    ``_foundAtMass``, ``_librarySearchResults``).
    """
    if isinstance(raw, bytearray):
        raw = bytes(raw)

    pattern = b"XicManagerXic"
    blobs: list[dict[str, Any]] = []
    scan_pos = 0

    while True:
        idx = raw.find(pattern, scan_pos)
        if idx == -1:
            break
        scan_pos = idx + 1

        # Backtrack to the BinaryFormatter Header (0x00).
        # First find the ClassWithMembersAndTypes (0x05) record.
        rec_start = idx
        for back in range(1, 200):
            p = idx - back
            if p < 0:
                break
            if raw[p] == 0x05:
                rec_start = p
                break
        # Then find the Header.
        header_start = rec_start
        for back in range(1, 500):
            p = rec_start - back
            if p < 0:
                break
            if raw[p] == 0x00 and p + 17 <= rec_start and raw[p + 1] == 1 and raw[p + 2] == 0:
                header_start = p
                break

        # nrbf.loads() consumes exactly one top-level object, so we
        # don't need to know the blob size in advance.
        size = min(65536, len(raw)-header_start)
        while True:
            try:
                obj = nrbf.loads(raw[header_start:header_start+size])
                break
            except (ValueError, EOFError, IndexError, UnicodeDecodeError, struct.error, NotImplementedError) as error:
                if size < len(raw)-header_start:
                    size = min(size*2,len(raw)-header_start)
                    continue
                if errors is None:
                    raise
                errors.append(f"Cannot decode XicManagerXic at byte {header_start}: {error}")
                obj = {"__decode_error__":str(error)}
                break
        if isinstance(obj, dict):
            blobs.append(obj)

    return blobs


def build_xic_index(
    blobs: list[dict[str, Any]],
    num_samples: int = 2,
    *, num_compounds: int | None = None,
) -> dict[tuple[int, int], dict[str, Any]]:
    """Build a ``(sample_index, compound_index)`` lookup table.

    The blobs are ordered by sample first, then by compound: indices
    0 … *N*−1 belong to sample 0, *N* … 2*N*−1 to sample 1, etc.
    """
    if num_samples < 0 or (num_samples == 0 and blobs):
        raise ValueError("Invalid sample count for XIC result mapping")
    if num_samples == 0:
        return {}
    if num_compounds is None:
        if len(blobs) % num_samples:
            raise ValueError("XIC result count is not divisible by the sample count; association is ambiguous")
        num_compounds = len(blobs)//num_samples
    if len(blobs) != num_compounds*num_samples:
        raise ValueError("XIC result count differs from samples × compounds; association is ambiguous")
    index = {}
    for sample in range(num_samples):
        for position in range(num_compounds):
            blob = blobs[sample*num_compounds+position]
            if "__decode_error__" in blob:
                continue
            ci = blob.get("_index",-1)
            if ci != position:
                raise ValueError("XIC result indices do not match the stored sample/compound layout")
            index[(sample,ci)] = blob
    return index
