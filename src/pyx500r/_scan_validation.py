"""Bound TOF token reads before handing a possibly damaged stream to Numba."""

try:
    from numba import njit
except ImportError:

    def njit(**kwargs):
        return lambda function: function


@njit(cache=True)
def safe_tof_prefix(stream):
    """Return (safe end, error): 0=ok, 1=short header, 2=short token, 3=reserved token.

    A complete stream may end at a token boundary without a stop marker.
    Bytes after a stop marker are record padding and are not interpreted.
    """
    size = len(stream)
    if size < 8:
        return 0, 1
    position = 8
    while position < size:
        token_start = position
        byte = stream[position]
        position += 1
        if byte == 255:
            return position, 0
        token = byte & 127
        if token == 127:
            return token_start, 3
        width = (
            1 if token == 124 else (2 if token == 125 else (4 if token == 126 else 0))
        )
        if position + width > size:
            return token_start, 2
        position += width
    return position, 0
