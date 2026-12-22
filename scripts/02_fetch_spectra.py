"""Download the DESI spectra of the disagreements and of 2,000 control quasars (about 3 minutes)."""
import pickle
import sys
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

import astropy.units as u
import numpy as np
import pandas as pd
from astropy_healpix import lonlat_to_healpix

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from zcheck.common import DV_LIST, velocity
from zcheck.spectra import coadd_url, read_cameras


def one(job):
    (program, pixel), ids = job
    return read_cameras(coadd_url(program, pixel), ids)


def batch(jobs):
    with ThreadPoolExecutor(16) as pool:
        return [s for part in pool.map(one, jobs) for s in part.items()]


def main():
    m = pd.read_pickle("work/matched.pkl")
    m = m[m.SPECTYPE == "QSO"]
    dv = velocity(m.z, m.desi_z)
    bad, same = m[dv > DV_LIST], m[dv < 2000]
    # controls: both surveys agree, with the same spread of brightness as the disagreements
    edges = np.quantile(bad.FLUX_R, np.linspace(0, 1, 11))
    edges[0], edges[-1] = -np.inf, np.inf
    control = pd.concat([same[(same.FLUX_R >= a) & (same.FLUX_R < b)].sample(200, random_state=i)
                         for i, (a, b) in enumerate(zip(edges[:-1], edges[1:]))])
    t = pd.concat([bad.assign(set="disagree"), control.assign(set="control")], ignore_index=True)
    t["pixel"] = lonlat_to_healpix(t.TARGET_RA.values * u.deg, t.TARGET_DEC.values * u.deg, 64, order="nested")
    jobs = [((p, int(h)), g.TARGETID.tolist()) for (p, h), g in t.groupby(["program", "pixel"])]
    with ProcessPoolExecutor(4) as pool:
        spectra = dict(s for part in pool.map(batch, [jobs[i::4] for i in range(4)]) for s in part)
    t.to_pickle("work/targets.pkl")
    with open("work/spectra.pkl", "wb") as f:
        pickle.dump(spectra, f)
    print(t["set"].value_counts().to_dict(), len(spectra), "spectra")


if __name__ == "__main__":
    main()
