"""Read rows of a remote FITS binary table with HTTP range requests.

The DESI catalogues are 1-13 GB each. Streaming them in chunks means nothing
large has to be stored on disk.
"""
import re
import threading
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import requests
from astropy.io import fits

BLOCK = 2880
_TYPES = {"L": "S1", "B": "u1", "I": ">i2", "J": ">i4", "K": ">i8", "E": ">f4", "D": ">f8"}
_local = threading.local()


def _get(url, start, stop, tries=5):
    """Return bytes start..stop-1 of url, retrying on any failure."""
    for attempt in range(tries):
        try:
            if not hasattr(_local, "session"):
                _local.session = requests.Session()
            r = _local.session.get(url, headers={"Range": f"bytes={start}-{stop - 1}"}, timeout=120)
            r.raise_for_status()
            return r.content
        except requests.RequestException:
            if attempt == tries - 1:
                raise
            time.sleep(2**attempt)


def table_dtype(header):
    fields = []
    for i in range(1, header["TFIELDS"] + 1):
        count, code = re.match(r"(\d*)([A-Z])", header[f"TFORM{i}"]).groups()
        count, name = int(count or 1), header[f"TTYPE{i}"]
        if code == "A":
            fields.append((name, f"S{count}"))
        elif count == 1:
            fields.append((name, _TYPES[code]))
        else:
            fields.append((name, _TYPES[code], (count,)))
    dtype = np.dtype(fields)
    if dtype.itemsize != header["NAXIS1"]:
        raise ValueError("row size does not match the FITS header")
    return dtype


class RemoteTable:
    """One binary-table extension of a remote FITS file."""

    def __init__(self, url, extname):
        self.url = url
        pos = 0
        while True:
            header, data_start = self._header(pos)
            size = 0
            if header["NAXIS"]:
                size = abs(header["BITPIX"]) // 8
                for i in range(1, header["NAXIS"] + 1):
                    size *= header[f"NAXIS{i}"]
                size += header.get("PCOUNT", 0)
            if header.get("EXTNAME") == extname:
                break
            pos = data_start + -(-size // BLOCK) * BLOCK
        self.start, self.nrows, self.dtype = data_start, header["NAXIS2"], table_dtype(header)

    def _header(self, pos):
        raw = _get(self.url, pos, pos + 100 * BLOCK)
        for i in range(0, len(raw) - 79, 80):
            if raw[i : i + 80].rstrip() == b"END":
                n = -(-(i + 80) // BLOCK) * BLOCK
                return fits.Header.fromstring(raw[:n].decode("latin1")), pos + n
        raise ValueError(f"no FITS header at byte {pos} of {self.url}")

    def rows(self, first, count):
        size = self.dtype.itemsize
        begin = self.start + first * size
        raw = _get(self.url, begin, begin + count * size)
        if len(raw) != count * size:
            raise IOError("short read")
        return np.frombuffer(raw, self.dtype)

    def map(self, func, chunk=60000, workers=10):
        """Apply func(rows, first_row_number) to every chunk, in order."""
        starts = range(0, self.nrows, chunk)
        with ThreadPoolExecutor(workers) as pool:
            yield from pool.map(lambda s: func(self.rows(s, min(chunk, self.nrows - s)), s), starts)


def to_native(values):
    if values.dtype.kind == "S":
        return np.char.strip(values.astype("U"))
    return values.astype(values.dtype.newbyteorder("="))
