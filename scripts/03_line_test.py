"""Test the method on control quasars, then apply it to the disagreements (under a minute)."""
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
import json
import pickle
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from zcheck.common import DV_LIST, velocity
from zcheck.linetest import BROAD, compare
from zcheck.spectra import join_cameras


def judge(job):
    spec, z_a, z_b = job
    verdict, e = compare(*join_cameras(spec), z_a, z_b)
    return verdict, *("+".join(sorted(e[k][s])) for k in ("found", "own") for s in "ab")


def confused(z, rng):
    """A wrong redshift that mistakes one strong line of this quasar for another."""
    options = []
    for name, rest in BROAD.items():
        seen = rest * (1 + z)
        if 3700 < seen < 9700:
            options += [seen / other - 1 for n, other in BROAD.items() if n != name and 0.05 < seen / other - 1 < 7]
    return rng.choice(options) if options else np.nan


def main():
    t = pd.read_pickle("work/targets.pkl")
    with open("work/spectra.pkl", "rb") as f:
        spectra = pickle.load(f)
    rng, summary, tried = np.random.default_rng(5), {}, []
    bad, good = t[t["set"] == "disagree"].reset_index(drop=True), t[t["set"] == "control"]
    wrong = {"random": rng.permutation(np.resize(bad.z.values, len(good))),
             "line_confusion": np.array([confused(z, rng) for z in good.desi_z])}
    names = ["verdict", "lines_desi_z", "lines_dr16q_z", "only_desi_z", "only_dr16q_z"]
    with ProcessPoolExecutor(4) as pool:
        for kind, z_wrong in wrong.items():
            use = np.isfinite(z_wrong) & (velocity(z_wrong, good.desi_z) > DV_LIST)
            jobs = [(spectra[i], a, b) for i, a, b in zip(good.TARGETID[use], good.desi_z[use], z_wrong[use])]
            v = pd.Series([r[0] for r in pool.map(judge, jobs, chunksize=25)])
            tried.append(good[use].assign(kind=kind, z_wrong=z_wrong[use], verdict=v.values))
            summary[f"control_{kind}"] = {"tried": len(v), "right": int((v == "a").sum()),
                                          "wrong": int((v == "b").sum()), "undecided": int((v == "unclear").sum())}
        jobs = [(spectra[i], a, b) for i, a, b in zip(bad.TARGETID, bad.desi_z, bad.z)]
        r = pd.DataFrame(list(pool.map(judge, jobs, chunksize=25)), columns=names)
    r["verdict"] = r.verdict.map({"a": "desi", "b": "dr16q", "unclear": "undecided"})
    pd.concat([bad, r], axis=1).to_pickle("work/judged.pkl")
    pd.concat(tried).to_pickle("work/controls.pkl")
    summary["disagreements"] = r.verdict.value_counts().to_dict()
    Path("work/line_test.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
