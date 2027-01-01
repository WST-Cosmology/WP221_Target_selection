# Lyman-alpha emitters with the WST integral field spectrograph

How many Lyα emitters (LAEs) would the WST IFS detect blindly, as a function of the exposure time? We take a deep public MUSE cube, search it for emission lines, degrade it to the depth of a WST exposure, and repeat the search.

**Status: exploratory work, not part of the paper.** The line identification (and so the redshift success rate) of the real detections is not done yet: see [Limits](#limits-and-next-steps).

## Method

1. **Data**: MUSE UDF-10 field (31.7 h, 1 arcmin²) and the MUSE HUDF DR2 catalogue.
2. **Degrade** the cube to an equivalent WST exposure, *T*<sub>MUSE</sub> = *T*<sub>WST</sub> (12 m / 8.2 m)², by adding Gaussian noise.
3. **Blind line search**: running-median continuum subtraction, 3D Gaussian matched filter (0.75″, 300 km/s), peaks with S/N > 6. The sign-inverted cube counts the false detections. Same principle as LSDCat (Herenz & Wisotzki 2017), but an independent implementation.
4. **Match** the detections with the catalogue LAEs (0.8″, 500 km/s).
5. **Inject** simulated Lyα and [OII] lines to measure the completeness against flux, the redshift precision and the Lyα/[OII] confusion.

The equations are in [`docs/muse_voxel.pdf`](docs/muse_voxel.pdf), and a step-by-step tutorial in [`notebooks/handling_muse_data.ipynb`](notebooks/handling_muse_data.ipynb).

## Results

UDF-10, 341 catalogue LAEs in 1.13 arcmin², S/N > 6, mean of 5 noise realisations:

| WST exposure | LAEs detected | Relative to the deep search (181 LAEs) | False detections (inverted cube) |
|---|---|---|---|
| 15 min | 10.8 | 6% | 0 |
| 1 h | 39 | 22% | 0.2 |
| 4 h | 106 | 58% | 0.2 |

At full depth, the search recovers 181 of the 341 catalogue LAEs, and 100 of the 104 brighter than 2×10⁻¹⁸ erg/s/cm².

![Cumulative density of LAEs](outputs/lae_density_mmax.png)

## Contents

| File | Role |
|---|---|
| `download_data.sh` | Downloads the MUSE data (3.1 GB) |
| `run_all.sh` | Recomputes all the results |
| `scripts/blind_search.py` | Degradation and blind line search (`deep`, or WST hours and seed) |
| `scripts/analyse.py` | Catalogue, mask and matching functions; purity and completeness |
| `scripts/summary.py` | LAEs recovered per exposure, averaged over the seeds |
| `scripts/deep_recovery.py` | LAEs missed at full depth; recovery relative to the deep search |
| `scripts/mask_test.py` | Effect of the mask of the brightest spaxels |
| `scripts/inject.py`, `inject_summary.py` | Simulated lines and their summary |
| `scripts/plot_summary.py` | Figure `lae_summary`: completeness and line identification |
| `scripts/density_mmax.py` | Figure `lae_density_mmax`: density against magnitude, with the LBG densities of [`../target_selection/`](../target_selection) |

## Running

Python 3 with `numpy`, `scipy`, `astropy` and `matplotlib`; about 6 GB of memory.

```bash
cd lae_ifs
./download_data.sh          # MUSE data, in lae_ifs/data (ignored by git)
./run_all.sh                # about 15 min ; or: PYTHON=/path/to/python ./run_all.sh
```

To keep the data elsewhere, set `MUSE_UDF_DATA=/path/to/folder` before both commands and before starting Jupyter. **The MUSE data and the intermediate `outputs/*.npz` files are not in the repository.** The notebook only needs the data and `python scripts/blind_search.py deep`.

## Limits and next steps

- WST is treated as a larger MUSE: same throughput, sky, sampling and image quality (0.62″).
- The detections are identified as Lyα with the catalogue. Next step: a blind classifier (line shape, other lines, continuum), to get the fraction of correct redshifts.
- The profile of the simulated Lyα haloes is approximate; the 15 min completeness is the most uncertain.
- The fields are small (1 and 9 arcmin²) and cosmic variance is not included. Lyα at z < 2.9 is not covered by MUSE.

## Data reference

MUSE data: Bacon et al. 2023, A&A 670, A4 ([arXiv:2211.08493](https://arxiv.org/abs/2211.08493)), from [AMUSED](https://amused.univ-lyon1.fr/project/UDF/). Please cite it if you use these results.
