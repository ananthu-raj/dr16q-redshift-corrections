"""Read single DESI DR1 spectra over HTTP and join the three cameras."""
import numpy as np
from astropy.io import fits

from zcheck.fitsstream import _get

BASE = "https://desidata.s3.amazonaws.com/dr1/spectro/redux/iron/healpix"
FIRST = {"B": 0, "R": 2700, "Z": 4900}  # first pixel of each camera on the common grid
WAVE = 3600 + 0.8 * np.arange(7781)  # vacuum angstrom


def coadd_url(program, healpix):
    """`program` is survey-program, for example main-dark; healpix is nside 64, nested."""
    survey, prog = program.split("-")
    return f"{BASE}/{survey}/{prog}/{healpix // 100}/{healpix}/coadd-{survey}-{prog}-{healpix}.fits"


def read_cameras(url, targetids):
    """Flux and inverse variance per camera, reading only the rows of these targets."""
    out, row, pos, seen = {t: {} for t in targetids}, None, 0, 0
    while seen < 6:
        raw = _get(url, pos, pos + 40 * 2880)
        end = next(i for i in range(0, len(raw) - 79, 80) if raw[i:i + 80].rstrip() == b"END")
        n = -(-(end + 80) // 2880) * 2880
        h = fits.Header.fromstring(raw[:n].decode("latin1"))
        shape = [h[f"NAXIS{k}"] for k in range(1, h["NAXIS"] + 1)]
        width = abs(h["BITPIX"]) // 8
        size = width * int(np.prod(shape)) if shape else 0
        name, start = h.get("EXTNAME") or "", pos + n
        if name == "FIBERMAP":
            table = _get(url, start, start + shape[0] * shape[1])
            ids = np.frombuffer(table, np.dtype([("id", ">i8"), ("rest", f"V{shape[0] - 8}")]))["id"]
            row = {t: int(np.flatnonzero(ids == t)[0]) for t in targetids}
        elif name.endswith(("_FLUX", "_IVAR")):
            seen += 1
            for t in targetids:
                a = start + row[t] * width * shape[0]
                out[t][name] = np.frombuffer(_get(url, a, a + width * shape[0]), ">f4").astype("f4")
        pos = start + -(-(size + h.get("PCOUNT", 0)) // 2880) * 2880
    return out


def join_cameras(spec):
    """Average the cameras where they overlap. Returns flux and inverse variance on WAVE."""
    top, ivar = np.zeros(WAVE.size), np.zeros(WAVE.size)
    for cam, i in FIRST.items():
        f, v = spec[f"{cam}_FLUX"].astype(float), spec[f"{cam}_IVAR"].astype(float)
        top[i:i + f.size] += f * v
        ivar[i:i + f.size] += v
    return top / np.where(ivar > 0, ivar, 1), ivar
