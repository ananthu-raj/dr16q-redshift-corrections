"""Draw figures/overview.png from the catalogue and the saved spectra."""
import pickle
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from zcheck.linetest import BROAD, rebin
from zcheck.spectra import join_cameras

BLUE, RED, GREY = "#1f5fa8", "#c0392b", "#6b6b6b"
NAMES = {"Lya": "Lyα", "CIV": "C IV", "CIII": "C III]", "MgII": "Mg II", "Hb": "Hβ", "Ha": "Hα"}
MIXUPS = [("CIV", "MgII"), ("CIV", "Lya"), ("MgII", "CIII"), ("CIII", "MgII"), ("CIV", "CIII"),
          ("MgII", "Lya"), ("Lya", "MgII")]


def main():
    plt.rcParams.update({"font.size": 8, "axes.titlesize": 9, "axes.labelsize": 9, "axes.spines.top": False,
                         "axes.spines.right": False, "axes.titlelocation": "left"})
    c = pd.read_csv("catalogue/dr16q_redshift_corrections.csv")
    with open("work/spectra.pkl", "rb") as f:
        spectra = pickle.load(f)
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.3), gridspec_kw={"width_ratios": [1, 1.35]}, layout="constrained")

    x = np.linspace(0.4, 3.6, 50)
    a.plot(x, x, color="k", lw=0.8)
    for true, taken in MIXUPS:
        a.plot(x, (1 + x) * BROAD[true] / BROAD[taken] - 1, color=GREY, lw=0.7, ls="--", zorder=1)
    a.scatter(c.desi_z, c.dr16q_z, s=9, color=BLUE, alpha=0.7, lw=0, zorder=2)
    a.set(xlim=(0.4, 3.6), ylim=(0, 7.1), xlabel="Redshift from DESI", ylabel="Redshift in DR16Q",
          title=f"{len(c)} candidate corrections")
    a.text(3.55, 3.75, "equal", ha="right", fontsize=7)

    # a well exposed example of the most common mix-up: C IV taken for Mg II
    d = c[(c.lines_only_desi_z_explains == "CIII+MgII") & c.desi_z.between(1.8, 2.2) & c.dr16q_z.between(0.5, 0.8)]
    r = d.sort_values("desi_deltachi2").iloc[-1]
    wave, flux, ivar = rebin(*map(np.nan_to_num, join_cameras(spectra[r.desi_targetid])), 12)
    flux = np.where(ivar > 0, flux, np.nan)
    b.plot(wave, flux, color="k", lw=0.6)
    top = np.nanpercentile(flux[wave > 3900], 99.9) * 1.45
    for z, colour, height, style in ((r.desi_z, BLUE, 0.97, "-"), (r.dr16q_z, RED, 0.89, "--")):
        for name, rest in BROAD.items():
            if 3700 < rest * (1 + z) < 9750:
                b.axvline(rest * (1 + z), color=colour, lw=0.8, ls=style, zorder=0)
                b.text(rest * (1 + z) + 40, top * height, NAMES[name], color=colour, fontsize=7, va="top")
    b.set(xlim=(3600, 9800), ylim=(0, top), xlabel="Wavelength (Å)", ylabel="Flux (10⁻¹⁷ erg s⁻¹ cm⁻² Å⁻¹)",
          title=f"Example: {r.desi_z:.2f} (DESI, solid) or {r.dr16q_z:.2f} (DR16Q, dashed)")
    Path("figures").mkdir(exist_ok=True)
    fig.savefig("figures/overview.png", dpi=300)
    print("example", r.sdss_name, r.desi_targetid)


if __name__ == "__main__":
    main()
