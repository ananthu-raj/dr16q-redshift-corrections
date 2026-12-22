# Corrections for wrong redshifts in the SDSS DR16 quasar catalogue

The SDSS DR16 quasar catalogue (DR16Q) gives a redshift for 750,414 quasars. A small number are badly wrong, often because one emission line was taken for another (223 of the 276 below fit such a mix-up to within 1.5% in wavelength). This project uses newer DESI DR1 spectra to find such cases and lists **276 quasars whose DR16Q redshift is wrong by more than 10,000 km/s and which two later catalogues have not corrected**: Wu & Shen (2022) and Milliquas v8.

The list is in [`catalogue/dr16q_redshift_corrections.csv`](catalogue/dr16q_redshift_corrections.csv). All counts below come from [`catalogue/summary.json`](catalogue/summary.json).

![Left: DR16Q redshift against DESI redshift. Right: one example spectrum](figures/overview.png)

*Left: the 276 quasars. Dashed lines show where a point falls if one common emission line is taken for another. Right: DESI spectrum of SDSS J030051.23-075658.7. DR16Q took C IV for Mg II; the other two lines fit only the DESI redshift.*

## Who may need it

Anyone who uses DR16Q redshifts for individual objects, for rare or extreme quasars, or as training labels. For statistics of the whole catalogue the effect is negligible: 276 of 750,414 is 0.04%.

## How a quasar gets on the list

1. DR16Q and DESI DR1 are matched within 1 arcsec. 336,501 quasars have a DESI spectrum without a DESI warning.
2. DESI must also call the object a quasar, and the two redshifts must differ by more than 10,000 km/s. This leaves 1,777.
3. An emission line test on the DESI spectrum compares both redshifts. One wins only if it explains at least two lines, at least one of them is not explained by the other redshift, and the other explains no line of its own. Result: DESI right 682, DR16Q right 158, undecided 937.
4. Of the 682, those that Wu & Shen or Milliquas already corrected are removed (320 and 283, with overlap). This leaves 279.
5. All 279 spectra were looked at. Three were doubtful and removed. The verdicts are in [`review/eye_check.csv`](review/eye_check.csv).

## How far to trust it

- **Test on known cases.** The line test had to choose between the right redshift and a made-up wrong one for 2,000 quasars on which both surveys agree. With random wrong redshifts (1,891 usable cases) it was right 1,550 times, undecided 341 times and never wrong. With wrong redshifts built to mimic a line mix-up it was right 1,659 times, undecided 341 times and never wrong. An earlier run with another random sample gave 1 wrong answer in 3,914.
- **One known mistake on real data.** For SDSS J231613.07+313752.7 the test preferred the DR16Q redshift (4.77), but the light blueward of the line rules that out; the true value is near 1.5. It is an unusual quasar with strong absorption, and it is not on the list. The 158 "DR16Q right" and 937 undecided cases were not checked by eye.
- **Independent support.** QuasarNET, a neural network run on the older SDSS spectra, gives the DESI redshift for 208 of the 276. It gives the DR16Q redshift for 21, a third value for 38 and none for 9.
- **The visual check is one pass by one reader**, who knew both redshifts. It is not an independent review. 12 entries are marked `weak` in the column `eye_check`.

## Limits

- The list is not complete. It covers only quasars that DESI DR1 observed, 937 disagreements stay undecided, and cases where DESI says galaxy or star were not studied.
- SDSS had already set a warning on 196 of the 276 redshifts; 73 have no warning and 7 have no value. Filtering on `ZWARNING` removes most of these errors, at the cost of about 3.5% of the quasars on which both surveys agree (11,319 of 322,151).
- The proof is about which redshift is right, not about its last digits. Where lines are broad or absorbed, the DESI redshift itself can be off by a small amount.
- "Not corrected" refers to Wu & Shen (table of May 2024) and Milliquas v8. Other catalogues were not compared.

## Columns

| Column | Meaning |
|---|---|
| `sdss_name`, `ra`, `dec` | SDSS name and J2000 position in degrees |
| `sdss_plate`, `sdss_mjd`, `sdss_fiber` | SDSS spectrum |
| `dr16q_z`, `dr16q_z_source` | redshift in DR16Q and where it came from (`PIPE` pipeline, `VI` visual inspection, others earlier catalogues) |
| `sdss_zwarning` | SDSS pipeline warning: 0 none, above 0 a warning, -1 no value |
| `desi_z` | **corrected redshift**, from DESI DR1 |
| `desi_targetid`, `desi_program`, `desi_deltachi2` | DESI target, program and fit confidence |
| `lines_at_desi_z` | lines found at the DESI redshift |
| `lines_only_desi_z_explains` | those the DR16Q redshift does not explain |
| `wu_shen_z`, `milliquas_z`, `quasarnet_z` | redshift in the other sources |
| `..._agrees_with` | which redshift that source supports: `desi`, `dr16q`, `other`, `none` or `not_listed` |
| `eye_check` | `clear` or `weak` |

## Run it again

```
pip install -r requirements.txt
python scripts/01_match.py
python scripts/02_fetch_spectra.py
python scripts/03_line_test.py
python scripts/04_catalogue.py
python scripts/05_figure.py
python -m pytest
```

All data are downloaded from public servers. It takes about 10 minutes and needs about 2 GB of disk space.

## Sources

- SDSS DR16Q: Lyke et al. 2020, ApJS 250, 8 (VizieR VII/289)
- DESI Data Release 1: DESI Collaboration, arXiv:2503.14745, licence CC BY 4.0
- Wu & Shen 2022, ApJS 263, 42, arXiv:2209.03987
- Milliquas v8: Flesch 2023, OJAp 6, 49, arXiv:2308.01505 (VizieR VII/294)
- QuasarNET: Busca & Balland 2018, arXiv:1808.09955

Flesch (2021, arXiv:2105.12985) already reported that DR16Q contains wrong pipeline redshifts and replaced many of them in Milliquas.

This research used data obtained with the Dark Energy Spectroscopic Instrument (DESI). DESI is managed by Lawrence Berkeley National Laboratory. The full acknowledgement, which also applies here, is at https://data.desi.lbl.gov/doc/acknowledgments/. Funding for SDSS-IV was provided by the Alfred P. Sloan Foundation, the U.S. Department of Energy Office of Science and the participating institutions. This work is not affiliated with either survey.

## Licence

Code: MIT, © 2026 Ananthu Raj. The redshifts belong to the catalogues above; please cite them.
