# Lyman-alpha emitters (LAE) with the WST IFS

How many LAEs would the WST integral field spectrograph detect blindly, as a function of exposure time? We take a deep public MUSE cube, degrade it to a WST exposure, and search it for emission lines.

**Exploratory work, not part of the paper.**

```
MUSE cube ──> degrade to WST ──> line search ──> compare with the MUSE catalogue (truth)
(muse_cube)     (muse_cube)     (line_search)          (lae_catalog)
```

## Where to start

Read the notebooks in order:

| Notebook | Question |
|---|---|
| [`1.muse_data_cube`](notebooks/1.muse_data_cube.ipynb) | What is in a MUSE cube? |
| [`2.line_search`](notebooks/2.line_search.ipynb) | How do we find emission lines blindly? |
| [`3.degradation_and_line_search`](notebooks/3.degradation_and_line_search.ipynb) | What do we detect with a WST exposure: LAEs or contaminants? |
| [`4.lae_detections_wst`](notebooks/4.lae_detections_wst.ipynb) | How many LAEs and contaminants in 15 min, 1 h and 4 h, on average? |
| [`5.lae_density_mmax`](notebooks/5.lae_density_mmax.ipynb) | What is the density of LAEs against maximum magnitude? |

Notebooks 1 to 3 only need the MUSE data, and load a part of the cube. Notebooks 4 and 5 read the results of `generate_line_detections.py`.

The equations are in [`docs/muse_voxel.pdf`](docs/muse_voxel.pdf).

## Code

| File | Contents |
|---|---|
| `muse_cube.py` | load the cube, degrade it to a WST exposure, subtract the continuum |
| `line_search.py` | matched filter (3D Gaussian), noise, peaks of S/N |
| `lae_catalog.py` | MUSE catalogue of LAEs, mask, comparison with the detections |
| `simulated_lines.py` | simulated Lya and [OII] lines: completeness, redshift precision, confusion |
| `generate_line_detections.py` | runs everything and saves the results in `outputs/` |

## Running

Needs `numpy`, `scipy`, `astropy`, `matplotlib`, and 6 GB of memory.

```bash
./download_data.sh                          # MUSE data, 3.1 GB, in data/
python generate_line_detections.py          # 15 min, only for notebooks 4 and 5
```

The MUSE data and the intermediate results are not in the repository (see `.gitignore`). To keep the data elsewhere: `export MUSE_UDF_DATA=/path/to/data`.

## Results

UDF-10 field (1.13 arcmin²), S/N > 6, mean of 5 noise realisations:

| WST exposure | 15 min | 1 h | 4 h | full MUSE depth |
|---|---|---|---|---|
| LAEs detected, out of 341 in the MUSE catalogue | 10.8 (3%) | 39 (11%) | 106 (31%) | 181 (53%) |

The MUSE catalogue is the truth. The LAEs missed at full depth are faint: 100 of the 104 LAEs above 2e-18 erg/s/cm² are detected.

What the detections are (2% brightest spaxels masked, before any classification of the lines):

| WST exposure | 15 min | 1 h | 4 h |
|---|---|---|---|
| All detections | 18.8 | 62.6 | 166 |
| LAE | 12.0 | 41.6 | 114.2 |
| [OII] | 2.2 | 7.0 | 20.2 |
| Other galaxy lines | 4.6 | 12.8 | 26.2 |
| Unknown (noise, residuals) | 0 | 1.2 | 5.4 |
| Purity | 64% | 66% | 69% |

The contaminants are lines of bright galaxies, not noise: with 4% of the spaxels masked, the purity is 90 to 100%, for 3 to 10% fewer LAEs.

![Density of LAEs](outputs/lae_density_mmax.png)

## Limits

- WST is a larger MUSE here: same throughput, sky and image quality.
- The MUSE catalogue tells us which lines are Lya. Next step: identify the lines without it, from the cube and the imaging only.
- The halo of the simulated LAEs is approximate: the 15 min density is the most uncertain.
- Small fields (1 and 9 arcmin²), no cosmic variance, and no Lya at z < 2.9 in MUSE.

## Reference

MUSE data: Bacon et al. 2023, A&A 670, A4 ([arXiv:2211.08493](https://arxiv.org/abs/2211.08493)), from [AMUSED](https://amused.univ-lyon1.fr/project/UDF/).
