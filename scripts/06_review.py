"""Draw the spectra that need a second look and write review/README.md."""
import pickle
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from zcheck.linetest import BROAD, NARROW, rebin
from zcheck.spectra import join_cameras

SAMPLE, PER_PAGE = 30, 6
LABELS = {"Lya": "Lyα", "CIV": "C IV", "CIII": "C III]", "MgII": "Mg II", "Hb": "Hβ", "Ha": "Hα", "OII": "[O II]",
          "OIII": "[O III]"}
INTRO = """# Spectra that need a second look

No person has reviewed this list yet. If you know quasar spectra, checking even a few of these helps.

Each plot shows a DESI spectrum with the expected lines for both redshifts: **blue, solid: DESI; red, dashed: DR16Q**.
The question is always the same: which redshift do the lines support, or can't you tell?

- **W1 to W{weak}** are all the weak candidates in [`weak_candidates.csv`](../catalogue/weak_candidates.csv).
- **S1 to S{sample}** are a random sample of the {main} entries in the main list.

To report a result, [open an issue](../../../issues/new/choose) with the number or SDSS name and what you see.
Reports that an entry is right are as useful as reports that it is wrong.

Verdicts of the first, automated look at all {all} candidates are in [`eye_check.csv`](eye_check.csv).
"""


def draw(ax, r, spectrum):
    wave, flux, ivar = rebin(*map(np.nan_to_num, join_cameras(spectrum)), 14)
    flux = np.where(ivar > 0, flux, np.nan)
    ax.plot(wave, flux, color="k", lw=0.6)
    low, high = np.nanpercentile(flux[wave > 3800], [0.5, 99.7])
    ax.set(xlim=(3600, 9820), ylim=(min(0, low), high * 1.5))
    for z, colour, height, style in ((r.desi_z, "#1f5fa8", 0.98, "-"), (r.dr16q_z, "#c0392b", 0.87, "--")):
        for name, rest in {**BROAD, **NARROW}.items():
            if 3650 < rest * (1 + z) < 9700:
                ax.axvline(rest * (1 + z), color=colour, lw=0.7, ls=style, zorder=0)
                ax.text(rest * (1 + z) + 15, height, LABELS[name], color=colour, fontsize=7, va="top",
                        transform=ax.get_xaxis_transform())
    ax.set_title(f"{r.number}   SDSS J{r.sdss_name}   DESI {r.desi_z:.3f}   DR16Q {r.dr16q_z:.3f}", fontsize=9, loc="left")


def main():
    main_list = pd.read_csv("catalogue/dr16q_redshift_corrections.csv")
    weak = pd.read_csv("catalogue/weak_candidates.csv")
    sample = main_list.sample(SAMPLE, random_state=2026).sort_values("ra")
    weak["number"] = [f"W{i + 1}" for i in range(len(weak))]
    sample["number"] = [f"S{i + 1}" for i in range(len(sample))]
    with open("work/spectra.pkl", "rb") as f:
        spectra = pickle.load(f)
    text = INTRO.format(weak=len(weak), sample=len(sample), main=len(main_list),
                        all=len(pd.read_csv("review/eye_check.csv")))
    for title, table, stem in (("Weak candidates", weak, "weak"), ("Random sample of the main list", sample, "sample")):
        text += f"\n## {title}\n"
        for page, start in enumerate(range(0, len(table), PER_PAGE), 1):
            rows = list(table.iloc[start:start + PER_PAGE].itertuples())
            fig, axes = plt.subplots(len(rows), 1, figsize=(9, 2 * len(rows)), layout="constrained")
            for ax, r in zip(axes, rows):
                draw(ax, r, spectra[r.desi_targetid])
                ax.tick_params(labelsize=7)
            axes[-1].set_xlabel("Wavelength (Å)", fontsize=8)
            fig.supylabel("Flux (10⁻¹⁷ erg s⁻¹ cm⁻² Å⁻¹)", fontsize=8)
            fig.savefig(f"review/{stem}_{page}.png", dpi=130)
            plt.close(fig)
            text += f"\n![{rows[0].number} to {rows[-1].number}]({stem}_{page}.png)\n"
    Path("review/README.md").write_text(text)


if __name__ == "__main__":
    main()
