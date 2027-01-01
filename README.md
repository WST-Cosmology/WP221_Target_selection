# Target selection and survey design for the Wide-Field Spectroscopic Telescope (WST)

**WST Cosmology Work Package 2.2.1, "Target Selection and Survey Design"**
William d'Assignies Doumerg, Aurélien Verdier, Antoine Rocher, Behnood Bandi, Constantin Payerne

This repository collects the target selections of the main WST cosmological tracers (bright galaxies, LRG, ELG, QSO and Lyman-break galaxies, LBG), the survey-design tools that turn them into survey strategies (bright, grey and dark time), and the Fisher forecasts (BAO, RSD, $w_0w_a$, local primordial non-Gaussianity, neutrino mass) used to compare these strategies.

The science case is that of the [WST Science White Paper](https://arxiv.org/abs/2403.05398) (Mainieri et al. 2024). See also the [WST website](https://wstelescope.eu).

## Reference

This repository accompanies

> C. Payerne, A. Rocher, A. Verdier, W. d'Assignies, B. Bandi, et al., *Targeting the future of spectroscopic galaxy surveys – A cosmological study case with the Wide-field Spectroscopic Telescope*, submitted to MNRAS, [arXiv:2611.02828](https://arxiv.org/abs/2611.02828)

Please cite it if you use this code or its outputs:

```bibtex
@ARTICLE{Payerne2026wst,
       author = {{Payerne}, C. and {Rocher}, A. and {Verdier}, A. and {d'Assignies}, W. and {Bandi}, B. and others},
        title = "{Targeting the future of spectroscopic galaxy surveys -- A cosmological study case with the Wide-field Spectroscopic Telescope}",
      journal = {arXiv e-prints},
         year = 2026,
       eprint = {2611.02828},
archivePrefix = {arXiv},
 primaryClass = {astro-ph.CO}
}
```

## Overview

```
photometric_catalogs ──> target_selection ──> redshift distributions n(z), densities
                                                     │
wst_etc (exposure times, S/N) ──> survey_design ─────┤
                                                     v
                         forecasts (Fisher: BAO, RSD, w0wa, fNL, neutrino mass)
                                                     │
                                                     v
                                notebooks_for_paper ──> figures_for_paper
```

## Repository layout

| Folder | Contents |
|---|---|
| [`photometric_catalogs/`](photometric_catalogs) | Parent photometric catalogues (COSMOS, CLAUDS-HSC, XMM): matching to AllWISE, masks and survey areas, degradation of the photometry to shallower depths. |
| [`target_selection/`](target_selection) | Target selection per tracer: [`lyman_break_galaxies/`](target_selection/lyman_break_galaxies) (u-, g- and r-dropouts), [`quasars/`](target_selection/quasars) (selections and n(z) from the quasar luminosity function), and [`photom_redshift_distribution/`](target_selection/photom_redshift_distribution), the resulting redshift distributions (`.npz`). |
| [`redshift_distribution_white_paper/`](redshift_distribution_white_paper) | Baseline n(z) of each tracer (`nz_wst_<tracer>.txt`) used in the [WST Science White Paper](https://arxiv.org/abs/2403.05398) (Mainieri et al. 2024), prior to this work, and a summary notebook ([`wst_tracers_redshift_distributions.ipynb`](redshift_distribution_white_paper/wst_tracers_redshift_distributions.ipynb)): densities, redshift ranges, comoving densities and consistency checks of the files. |
| [`wst_etc/`](wst_etc) | Signal-to-noise and exposure times with the WST exposure time calculator, per tracer and for LBG. [`exposure_times/`](wst_etc/exposure_times) gives the exposure time against magnitude for each tracer and Moon phase (tables and a simple function, see its [README](wst_etc/exposure_times/README.md)). |
| [`survey_design/`](survey_design) | Telescope and science metrics of a survey (`_survey_design_*.py`, `_tracer_spectroscopic_efficiency.py`), the script that computes them for all scenarios ([`generate_telescope_and_science_metrics.py`](survey_design/generate_telescope_and_science_metrics.py)), and the cached results in [`telescope_and_science_metrics/`](survey_design/telescope_and_science_metrics). |
| [`forecasts/`](forecasts) | Fisher forecasts for BAO, RSD, local fNL and neutrino mass, with the bias model, the cosmology module and one example notebook per probe (`Forecasting_*_example.ipynb`). [`bias_measurement/`](forecasts/bias_measurement) calibrates the bias from angular correlations. |
| [`lae_ifs/`](lae_ifs) | Exploratory: blind detection of Lyman-alpha emitters with the WST IFS, from a deep MUSE cube degraded to WST exposures (see its [README](lae_ifs/README.md)). The MUSE data are not included. |
| [`bias_magmax/`](bias_magmax) | Galaxy bias as a function of limiting magnitude and redshift (see its [README](bias_magmax/README.md)). |
| [`notebooks_for_paper/`](notebooks_for_paper) | Analyses behind the figures of the paper, in numerical order: tracer properties (`1.*`), bright, grey and dark-time forecasts and survey time (`2.*`), number of passes and fibre allocation (`3.*`), toy model of the number of passes (`4.*`). |
| [`figures_for_paper/`](figures_for_paper) | Figures of the paper. |
| [`figures/`](figures) | Working figures. |
| `Mag_lim_TS.ipynb` | Magnitude-limited (MagMax) target selection. |
| `authors.ipynb` | Author list and affiliations of the paper. |

## Getting started

Run the notebooks from their own folder: they import the shared modules with relative paths (`../`, `../forecasts/`, `../survey_design/`, `../target_selection/`). Suggested entry points:

- tracer n(z): [`redshift_distribution_white_paper/wst_tracers_redshift_distributions.ipynb`](redshift_distribution_white_paper/wst_tracers_redshift_distributions.ipynb);
- one forecast: [`forecasts/Forecasting_*_example.ipynb`](forecasts);
- one survey scenario: [`survey_design/example_survey_design_science.ipynb`](survey_design/example_survey_design_science.ipynb);
- results of the paper: [`notebooks_for_paper/`](notebooks_for_paper).

## Requirements

- Python 3 with [NumPy](https://numpy.org), [SciPy](https://scipy.org), [Matplotlib](https://matplotlib.org), [Astropy](https://www.astropy.org) and [pandas](https://pandas.pydata.org)
- [CCL](https://ccl.readthedocs.io) (`pyccl`) and [CAMB](https://camb.readthedocs.io), for the cosmology and the forecasts
- [TreeCorr](https://rmjarvis.github.io/TreeCorr) or [pycorr](https://github.com/cosmodesi/pycorr), for the correlation functions (`bias_magmax/`, `forecasts/bias_measurement/`)
- [regions](https://astropy-regions.readthedocs.io), for the catalogue masks (`photometric_catalogs/`)
- [healpy](https://healpy.readthedocs.io) and [fitsio](https://github.com/esheldon/fitsio), for `Mag_lim_TS.ipynb` only
- `pyetc_wst`, the WST exposure time calculator, for `wst_etc/` only

## Known issues

- Four notebooks import `_surveys` or `spectroscopic_efficiency`, which are now in `survey_design/trash/`: `notebooks_for_paper/3.bright_grey_dark_time_passes.ipynb`, `notebooks_for_paper/3.fibre_allocation.ipynb`, `survey_design/bright_grey_dark_time_survey_passes.ipynb` and `survey_design/example_survey_design_science.ipynb`. Add `../survey_design/trash/` to the path to run them, or move these two modules back to `survey_design/`.
- `target_selection/bg_elg_lrg/` and `target_selection/MagMax/` are placeholders.
- In `redshift_distribution_white_paper/`, the third column of the BG, LRG and ELG files is $1/\Delta z = 50$ times the comoving density in $(h/{\rm Mpc})^3$, whereas it is the comoving density itself for the QSO and LBG files (see the summary notebook).
