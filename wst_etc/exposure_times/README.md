# WST exposure time against magnitude

Exposure time needed by WST (MOS-LR) for each cosmological tracer, as a function of magnitude and Moon phase, computed with the WST exposure time calculator (ETC).

## Quick use

`wst_exptime.py` interpolates the tables. It needs only `numpy`, **not the ETC**:

```python
from wst_exptime import exposure_time

exposure_time(25.0, survey=303)                        # 2032 s (LBGr, dark time)
exposure_time(mag_array, survey='BG', moon='Bright', unit='min')
```

Surveys, with the AB magnitude to give (LSST filters): 301 LBGu (r), 302 LBGg (i), 303 LBGr (z), 305 BG (r), 306 LRG (z), 307 ELG (g). See [`tutorial_wst_exptime.ipynb`](tutorial_wst_exptime.ipynb).

## Contents

| File | Role |
|---|---|
| `wst_exptime.py` | Exposure time for a given magnitude, from the new tables |
| `tutorial_wst_exptime.ipynb` | Tutorial of this function |
| `wst_exptime_tables_new_version.py`, `.pkl`, `.png` | **Current tables**: ETC ≥ 1.7, LSST filters, seeing 1.0″, PWV 3.5 mm, average 90% fibre centering |
| `wst_exptime_tables_old_version.py`, `.pkl` | Previous tables (ETC 1.6, SDSS filters, seeing 1.1″), kept as a reference. **Do not modify the script.** Note: it sets the water vapour with the key `PMW` instead of `PWV`, so the intended 5 mm is ignored and the ETC default (1 mm) is used. |
| `plot_old_vs_new.py`, `wst_exptime_old_vs_new.png` | Comparison of the two |
| `cat303_limit_ETC.png` | Check with the ETC web interface: LBGr at z = 25 in dark time gives 2032 s |

![Old and new exposure times](wst_exptime_old_vs_new.png)

## Recomputing the tables

Only `wst_exptime_tables_*_version.py` need the ETC, and internet access for the ESO sky model. The ETC is not copied here (2 GB); it is the public code of M. Ferro (MIT licence):

```bash
git clone https://github.com/ferromatteo/pyetc_wst.git
cd pyetc_wst && git checkout c565f50          # version used for the current tables
pip install -e .
```

Then `python wst_exptime_tables_new_version.py` (or `--plot` to remake only the figure). The old script writes `wst_exptime_tables.pkl`, renamed here `wst_exptime_tables_old_version.pkl`.

The `.pkl` files are Python pickles: load only files that you trust.
