"""Keep the wrong DR16Q redshifts that later catalogues have not corrected (about 3 minutes).

Downloads 1.4 GB from the University of Illinois (Wu & Shen 2022).
"""
import gzip
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from zcheck.common import agrees_with, chord, unit
from zcheck.fitsstream import table_dtype, to_native
from zcheck.vizier import query

WU_SHEN = "https://ariel.astro.illinois.edu/qsofit/DR16Q/dr16q_prop_May01_2024.fits.gz"


def header(f):
    raw = b""
    while True:
        raw += f.read(2880)
        if any(raw[i:i + 80].rstrip() == b"END" for i in range(len(raw) - 2880, len(raw), 80)):
            return fits.Header.fromstring(raw.decode("latin1"))


def wu_shen():
    """Redshift columns of the first table, read from the compressed file without unpacking it."""
    saved = Path("work/wu_shen.pkl")
    if not saved.exists():
        big = Path("work/wu_shen.fits.gz")
        with requests.get(WU_SHEN, stream=True, timeout=120) as r, open(big, "wb") as f:
            r.raise_for_status()
            for block in r.iter_content(1 << 20):
                f.write(block)
        with gzip.open(big, "rb") as f:
            header(f)
            h, rows = header(f), []
            dtype, left = table_dtype(h), h["NAXIS2"]
            while left:
                n = min(20000, left)
                a = np.frombuffer(f.read(n * dtype.itemsize), dtype)
                rows.append(pd.DataFrame({c: to_native(a[c]) for c in ("PLATE", "MJD", "FIBERID", "Z_SYS")}))
                left -= n
        pd.concat(rows, ignore_index=True).to_pickle(saved)
        big.unlink()
    return pd.read_pickle(saved)


def milliquas(d):
    """Redshift in Milliquas v8 within 1.5 arcsec, and whether the source is listed at all."""
    pos, parts = d[["RAJ2000", "DEJ2000"]].to_numpy(), []
    for i in range(0, len(pos), 100):
        lines = "\n".join(f"{a:.6f} {b:+.6f}" for a, b in pos[i:i + 100])
        parts.append(query({"-source": "VII/294/catalog", "-c.eq": "J2000", "-c.rs": "1.5", "-out.max": "unlimited",
                            "-out": "RAJ2000,DEJ2000,z", "-c": f"<<\n{lines}\n"}))
    q = pd.concat(parts, ignore_index=True).apply(pd.to_numeric, errors="coerce").dropna(subset=["RAJ2000", "DEJ2000"])
    dist, i = cKDTree(unit(q.RAJ2000, q.DEJ2000)).query(unit(*pos.T))
    near = dist < chord(1.5)
    return np.where(near, q.z.values[i], np.nan), near


def main():
    d = pd.read_pickle("work/judged.pkl")
    d = d.merge(wu_shen(), left_on=["Plate", "MJD", "Fiber"], right_on=["PLATE", "MJD", "FIBERID"], how="left", validate="1:1")
    d["milliquas_z"], listed = milliquas(d)
    third = {"wu_shen": d.Z_SYS, "milliquas": d.milliquas_z, "quasarnet": d.zQN}
    for name, z in third.items():
        d[name] = agrees_with(z, d.desi_z, d.z)
    d.loc[~listed, "milliquas"] = "not_listed"

    s = json.loads(Path("work/line_test.json").read_text())
    m = pd.read_pickle("work/matched.pkl")
    s = {"dr16q": len(pd.read_pickle("work/dr16q.pkl")), "with_good_desi_spectrum": len(m),
         "quasar_in_both": int((m.SPECTYPE == "QSO").sum()), **s}
    wrong = d[d.verdict == "desi"]
    s["corrected_by_wu_shen"] = int((wrong.wu_shen == "desi").sum())
    s["corrected_by_milliquas"] = int((wrong.milliquas == "desi").sum())
    other = d[d.verdict == "dr16q"]
    s["dr16q_right_but_later_catalogue_has_desi_z"] = int(((other.wu_shen == "desi") | (other.milliquas == "desi")).sum())
    left = wrong[(wrong.wu_shen != "desi") & (wrong.milliquas != "desi")]
    eye = pd.read_csv("review/eye_check.csv").set_index("desi_targetid").verdict
    left = left.assign(eye_check=left.TARGETID.map(eye))
    if left.eye_check.isna().any():
        raise SystemExit(f"not yet checked by eye: {left.TARGETID[left.eye_check.isna()].tolist()}")
    s["uncorrected"], s["removed_by_eye"] = len(left), int((left.eye_check == "doubtful").sum())
    left = left.sort_values("RAJ2000")
    c, weak = left[left.eye_check == "clear"], left[left.eye_check == "weak"]
    s["weak_candidates"] = len(weak)
    s["listed"] = len(c)
    for k in ("wu_shen", "milliquas", "quasarnet"):
        s[f"listed_{k}"] = c[k].value_counts().to_dict()
    s["listed_redshift_source"] = c.r_z.value_counts().to_dict()
    # ZWARNING: 0 is no warning, above 0 a warning, -1 no value (older SDSS spectra)
    s["listed_sdss_warning"] = {"warning": int((c.q_zPipe > 0).sum()), "no_warning": int((c.q_zPipe == 0).sum()),
                                "no_value": int((c.q_zPipe < 0).sum())}
    cols = {"SDSS": "sdss_name", "RAJ2000": "ra", "DEJ2000": "dec", "Plate": "sdss_plate", "MJD": "sdss_mjd",
            "Fiber": "sdss_fiber", "z": "dr16q_z", "r_z": "dr16q_z_source", "q_zPipe": "sdss_zwarning",
            "desi_z": "desi_z", "TARGETID": "desi_targetid", "program": "desi_program", "DELTACHI2": "desi_deltachi2",
            "lines_desi_z": "lines_at_desi_z", "only_desi_z": "lines_only_desi_z_explains",
            "Z_SYS": "wu_shen_z", "wu_shen": "wu_shen_agrees_with", "milliquas_z": "milliquas_z",
            "milliquas": "milliquas_agrees_with", "zQN": "quasarnet_z", "quasarnet": "quasarnet_agrees_with"}
    out = Path("catalogue")
    out.mkdir(exist_ok=True)
    for table, name in ((c, "dr16q_redshift_corrections.csv"), (weak, "weak_candidates.csv")):
        table[list(cols)].rename(columns=cols).round({"desi_z": 5, "desi_deltachi2": 1, "wu_shen_z": 5}).to_csv(
            out / name, index=False)
    (out / "summary.json").write_text(json.dumps(s, indent=2) + "\n")
    print(json.dumps(s, indent=2))


if __name__ == "__main__":
    main()
