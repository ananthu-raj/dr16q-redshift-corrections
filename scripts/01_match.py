"""Download the SDSS DR16 quasar catalogue and match it to DESI DR1 (about 4 minutes)."""
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from zcheck.common import BASE, PROGRAMS, chord, unit
from zcheck.fitsstream import RemoteTable, to_native
from zcheck.vizier import query

COLS = "RAJ2000,DEJ2000,SDSS,Plate,MJD,Fiber,z,r_z,q_zPipe,zQN"
KEEP = ["TARGETID", "TARGET_RA", "TARGET_DEC", "Z", "DELTACHI2", "SPECTYPE", "FLUX_R"]


def strip(ra):
    return query({"-source": "VII/289/dr16q", "RAJ2000": f"{ra}..{ra + 2}", "-out.max": "unlimited", "-out": COLS})


def main():
    out = Path("work")
    out.mkdir(exist_ok=True)
    with ThreadPoolExecutor(3) as pool:
        q = pd.concat(list(pool.map(strip, range(0, 360, 2))), ignore_index=True)
    for c in set(q) - {"r_z", "SDSS"}:
        q[c] = pd.to_numeric(q[c], errors="coerce")
    q = q.drop_duplicates(["Plate", "MJD", "Fiber", "RAJ2000"]).reset_index(drop=True)
    if len(q) != 750414:
        raise SystemExit(f"expected 750,414 quasars, got {len(q)}")
    q.to_pickle(out / "dr16q.pkl")

    tree, parts = cKDTree(unit(q.RAJ2000, q.DEJ2000)), []
    for name in PROGRAMS:
        def work(x, _first, name=name):
            x = x[(x["ZWARN"] == 0) & (x["OBJTYPE"] == b"TGT") & (x["COADD_FIBERSTATUS"] == 0)
                  & np.isfinite(x["TARGET_RA"]) & np.isfinite(x["TARGET_DEC"])]
            dist, idx = tree.query(unit(x["TARGET_RA"], x["TARGET_DEC"]), distance_upper_bound=chord(1.0))
            hit = np.isfinite(dist)
            m = pd.DataFrame({c: to_native(x[c][hit]) for c in KEEP})
            m["row"], m["program"] = idx[hit], name
            return m
        parts += list(RemoteTable(f"{BASE}zpix-{name}.fits", "ZCATALOG").map(work))
        print(name, "done", flush=True)
    m = pd.concat(parts, ignore_index=True).rename(columns={"Z": "desi_z"})
    m = m.sort_values(["DELTACHI2", "TARGETID"], ascending=False).drop_duplicates("row").join(q, on="row")
    m.sort_values("row").reset_index(drop=True).to_pickle(out / "matched.pkl")
    print(len(m), "DR16 quasars with a good DESI spectrum")


if __name__ == "__main__":
    main()
