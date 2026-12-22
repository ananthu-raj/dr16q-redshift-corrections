"""Make the figures, table and numbers of the paper. Run from the top folder, after scripts 01 to 04."""
import itertools
import json
import pickle
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from zcheck.common import velocity
from zcheck.linetest import BROAD, NARROW, SHARED, rebin
from zcheck.spectra import join_cameras

HERE = Path(__file__).resolve().parent
BLUE, RED, GREY, LIGHT = "#1f5fa8", "#c0392b", "#6b6b6b", "#c9ced4"
NAMES = {"Lya": "Lyα", "CIV": "C IV", "CIII": "C III]", "MgII": "Mg II", "Hb": "Hβ", "Ha": "Hα", "OII": "[O II]",
         "OIII": "[O III]"}
TEX = {"Lya": r"Ly$\alpha$", "CIV": r"C\,\textsc{iv}", "CIII": r"C\,\textsc{iii}]", "MgII": r"Mg\,\textsc{ii}",
       "Hb": r"H$\beta$", "Ha": r"H$\alpha$", "OII": r"[O\,\textsc{ii}]", "OIII": r"[O\,\textsc{iii}]"}
plt.rcParams.update({"font.size": 8, "axes.labelsize": 9, "axes.titlesize": 9, "axes.titlelocation": "left",
                     "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42, "legend.frameon": False})


def mixup(z_desi, z_dr16q):
    """The line pair (true, taken for) that best turns one redshift into the other, or None."""
    miss, *pair = min((abs((1 + z_dr16q) * BROAD[b] / ((1 + z_desi) * BROAD[a]) - 1), a, b)
                      for a, b in itertools.permutations(BROAD, 2))
    return tuple(pair) if miss < SHARED else None


def redshift_figure(c):
    count = c.mixup.value_counts()
    top = list(count.index[:8])
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.1, 3.5), layout="constrained", gridspec_kw={"width_ratios": [1.45, 1]})
    x = np.linspace(0.4, 3.45, 50)
    a.plot(x, x, color="k", lw=0.9)
    a.text(3.5, 3.45, "equal", fontsize=7, va="center")
    for n, (true, taken) in enumerate(top, 1):
        y = (1 + x) * BROAD[true] / BROAD[taken] - 1
        a.plot(x, y, color=GREY, lw=0.7, ls="--", zorder=1)
        end = np.argmin(np.abs(y - 7.0)) if y[-1] > 7.0 else -1
        nudge = {("CIV", "Lya"): 0.08, ("CIII", "CIV"): -0.08}.get((true, taken), 0)
        a.text(x[end] + 0.05, min(y[end], 7.0) + nudge, str(n), fontsize=7, color=GREY, va="center")
    fits = c.mixup.notna()
    a.scatter(c.desi_z[fits], c.dr16q_z[fits], s=10, color=BLUE, alpha=0.75, lw=0, label=f"fits a line mix-up ({fits.sum()})")
    a.scatter(c.desi_z[~fits], c.dr16q_z[~fits], s=14, facecolors="none", edgecolors=RED, lw=0.8, marker="s",
              label=f"does not ({(~fits).sum()})")
    a.set(xlim=(0.3, 3.8), ylim=(0, 7.4), xlabel="DESI redshift", ylabel="DR16Q redshift")
    a.set_title("(a)", pad=18)
    a.legend(loc="lower left", bbox_to_anchor=(0, 1), ncol=2, fontsize=7, handletextpad=0.2, borderaxespad=0.1)
    labels = [f"{n}  {NAMES[t]} as {NAMES[k]}" for n, (t, k) in enumerate(top, 1)] + ["other pairs", "no pair fits"]
    values = [*count.iloc[:8], count.iloc[8:].sum(), (~fits).sum()]
    bars = b.barh(range(len(values)), values, color=[BLUE] * 8 + [LIGHT, "white"], edgecolor=[BLUE] * 8 + [GREY, RED], lw=0.8)
    b.bar_label(bars, fontsize=7, padding=2)
    b.set_yticks(range(len(values)), labels)
    b.invert_yaxis()
    b.set(xlabel="Number of quasars", xlim=(0, max(values) * 1.12))
    b.set_title("(b)", pad=18)
    b.tick_params(axis="y", length=0)
    fig.savefig(HERE / "redshifts.pdf")
    return top


def example_figure(c, spectra, pairs):
    fig, axes = plt.subplots(len(pairs), 1, figsize=(7.1, 1.5 * len(pairs) + 0.3), sharex=True, layout="constrained")
    for ax, pair in zip(axes, pairs):
        r = c[c.mixup == pair].sort_values("desi_deltachi2").iloc[-1]
        wave, flux, ivar = rebin(*map(np.nan_to_num, join_cameras(spectra[r.desi_targetid])), 12)
        flux = np.where(ivar > 0, flux, np.nan)
        ax.plot(wave, flux, color="k", lw=0.6)
        ax.set(xlim=(3600, 9820), ylim=(0, np.nanpercentile(flux[wave > 3750], 99.9) * 1.55))
        for z, colour, height, style in ((r.desi_z, BLUE, 0.99, "-"), (r.dr16q_z, RED, 0.86, "--")):
            for name, rest in {**BROAD, **NARROW}.items():
                if 3650 < rest * (1 + z) < 9550:
                    ax.axvline(rest * (1 + z), color=colour, lw=0.7, ls=style, zorder=0)
                    ax.text(rest * (1 + z) + 20, height, NAMES[name], color=colour, fontsize=7, va="top",
                            transform=ax.get_xaxis_transform())
        ax.set_title(f"SDSS J{r.sdss_name}: DESI z = {r.desi_z:.3f}, DR16Q z = {r.dr16q_z:.3f} "
                     f"({NAMES[pair[0]]} taken for {NAMES[pair[1]]})", fontsize=8)
    axes[-1].set_xlabel("Observed wavelength (Å)")
    fig.supylabel("Flux density (10⁻¹⁷ erg s⁻¹ cm⁻² Å⁻¹)", fontsize=9)
    fig.savefig(HERE / "examples.pdf")


def outcome_figure(judged, controls):
    edges = np.array([15, 20.5, 21, 21.5, 22, 22.5, 26])
    ticks = ["<20.5", "20.5–21", "21–21.5", "21.5–22", "22–22.5", ">22.5"]
    mag = lambda t: 22.5 - 2.5 * np.log10(t.FLUX_R.clip(lower=1e-3))
    fig, axes = plt.subplots(1, 2, figsize=(7.1, 2.9), layout="constrained", sharey=True)
    sets = ((axes[0], controls, "(a) Known cases", {"a": ("right", BLUE, ""), "unclear": ("undecided", LIGHT, ""),
                                                   "b": ("wrong", RED, "")}),
            (axes[1], judged, "(b) Disagreements", {"desi": ("DESI right", BLUE, ""), "undecided": ("undecided", LIGHT, ""),
                                                    "dr16q": ("DR16Q right", "#e0a030", "////")}))
    missing = []
    for ax, t, title, parts in sets:
        t = t.reset_index(drop=True)
        bins = pd.cut(mag(t), edges, labels=ticks)
        table = pd.crosstab(bins, t.verdict).reindex(columns=list(parts), fill_value=0)
        share, base = table.div(table.sum(axis=1), axis=0), np.zeros(len(table))
        for key, (label, colour, hatch) in parts.items():
            total = int((t.verdict == key).sum())  # includes quasars without an r magnitude
            ax.bar(range(len(table)), share[key], bottom=base, color=colour, width=0.8, hatch=hatch, edgecolor="white", lw=0.4,
                   label=f"{label} ({total:,})")
            base += share[key].to_numpy()
        for i, n in enumerate(table.sum(axis=1)):
            ax.text(i, 1.01, f"{n:,}", ha="center", va="bottom", fontsize=7, color=GREY)
        ax.set_xticks(range(len(table)), ticks, fontsize=7)
        ax.set(xlabel="DESI r magnitude (AB)", ylim=(0, 1.08))
        ax.set_title(title, pad=22)
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, fontsize=7, columnspacing=1, handlelength=1.2)
        missing.append(int(bins.isna().sum()))
        print(title, missing[-1], "without a magnitude;", mag(t)[bins.isna()].round(1).value_counts().to_dict(), table.assign(n=table.sum(axis=1)).to_string())
    axes[0].set_ylabel("Fraction")
    fig.savefig(HERE / "outcomes.pdf")
    return missing


def main():
    c = pd.read_csv("catalogue/dr16q_redshift_corrections.csv")
    c["mixup"] = [mixup(a, b) for a, b in zip(c.desi_z, c.dr16q_z)]
    with open("work/spectra.pkl", "rb") as f:
        spectra = pickle.load(f)
    judged, controls = pd.read_pickle("work/judged.pkl"), pd.read_pickle("work/controls.pkl")
    top = redshift_figure(c)
    example_figure(c, spectra, top[:5])
    no_mag = outcome_figure(judged, controls)

    s = json.loads(Path("catalogue/summary.json").read_text())
    m = pd.read_pickle("work/matched.pkl")
    same = m[(m.SPECTYPE == "QSO") & (velocity(m.z, m.desi_z) < 2000)]
    left = judged[(judged.verdict == "desi")].merge(pd.read_csv("review/eye_check.csv")[["desi_targetid", "verdict"]],
                                                   left_on="TARGETID", right_on="desi_targetid", suffixes=("", "_eye"))
    assert (left.verdict_eye == "clear").sum() == len(c)
    # how often a line pair fits by chance: shuffle the DR16Q redshifts among the listed quasars
    rng = np.random.default_rng(7)
    shuffled = [np.mean([mixup(a, b) is not None for a, b in zip(c.desi_z, rng.permutation(c.dr16q_z)) if velocity(b, a) > 10000])
                for _ in range(200)]
    print("chance fraction", np.mean(shuffled), np.std(shuffled))
    high = int((c.dr16q_z > 5).sum())
    numbers = {
        "Total": s["dr16q"], "Matched": s["with_good_desi_spectrum"], "Both": s["quasar_in_both"],
        "Disagree": len(judged), "DesiRight": s["disagreements"]["desi"], "SdssRight": s["disagreements"]["dr16q"],
        "Undecided": s["disagreements"]["undecided"], "FixedWu": s["corrected_by_wu_shen"],
        "FixedMq": s["corrected_by_milliquas"], "FixedAny": s["disagreements"]["desi"] - s["uncorrected"],
        "Left": s["uncorrected"], "Listed": s["listed"], "Weak": s["weak_candidates"], "Dropped": s["removed_by_eye"],
        "RandomTried": s["control_random"]["tried"], "RandomRight": s["control_random"]["right"],
        "RandomUndecided": s["control_random"]["undecided"], "ConfusedTried": s["control_line_confusion"]["tried"],
        "ConfusedRight": s["control_line_confusion"]["right"], "ConfusedUndecided": s["control_line_confusion"]["undecided"],
        "Wrong": s["control_random"]["wrong"] + s["control_line_confusion"]["wrong"], "Trials": len(controls),
        "Mixups": int(c.mixup.notna().sum()), "NoMixup": int(c.mixup.isna().sum()),
        "QnDesi": s["listed_quasarnet"]["desi"], "QnSdss": s["listed_quasarnet"]["dr16q"],
        "QnOther": s["listed_quasarnet"]["other"], "QnNone": s["listed_quasarnet"]["none"],
        "WuSame": s["listed_wu_shen"]["dr16q"], "WuOther": s["listed_wu_shen"]["other"],
        "MqSame": s["listed_milliquas"]["dr16q"], "MqAbsent": s["listed_milliquas"]["not_listed"],
        "MqOther": s["listed_milliquas"]["other"], "Warned": s["listed_sdss_warning"]["warning"],
        "Unwarned": s["listed_sdss_warning"]["no_warning"], "NoFlag": s["listed_sdss_warning"]["no_value"],
        "Agreeing": len(same), "AgreeingWarned": int((same.q_zPipe > 0).sum()),
        "Pipe": s["listed_redshift_source"]["PIPE"], "Visual": s["listed_redshift_source"]["VI"], "HighZ": high, "NoMagKnown": no_mag[0],
        "NoMagDisagree": no_mag[1]}
    text = "".join(f"\\newcommand{{\\n{k}}}{{{v:,}}}\n".replace(",", "{,}") for k, v in numbers.items())
    text += f"\\newcommand{{\\nAgreeingPercent}}{{{100 * numbers['AgreeingWarned'] / len(same):.1f}}}\n"
    text += f"\\newcommand{{\\nChancePercent}}{{{100 * np.mean(shuffled):.0f}}}\n"
    text += f"\\newcommand{{\\nMixupPercent}}{{{100 * numbers['Mixups'] / len(c):.0f}}}\n"
    (HERE / "numbers.tex").write_text(text)
    rows = ""
    for r in c.sort_values("ra").head(10).itertuples():
        lines = ", ".join(TEX[k] for k in r.lines_only_desi_z_explains.split("+"))
        qn = f"{r.quasarnet_z:.3f}" if r.quasarnet_z > 0 else r"\nodata"
        rows += (f"J{r.sdss_name.replace('-', '$-$').replace('+', '$+$')} & {r.sdss_plate}-{r.sdss_mjd}-{r.sdss_fiber} & {r.dr16q_z:.3f} & "
                 f"{r.desi_z:.3f} & {r.desi_targetid} & {lines} & {qn} & {r.sdss_zwarning} \\\\\n")
    (HERE / "table.tex").write_text(rows.rstrip("\\\n ") + "\n")
    print(text, rows)


if __name__ == "__main__":
    main()
