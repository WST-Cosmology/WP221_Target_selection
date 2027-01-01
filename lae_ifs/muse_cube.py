"""
Load a MUSE cube, degrade it to a WST exposure, and remove the continuum.

A cube has the shape (n_layers, n_y, n_x): data[l, y, x] is the flux density in one voxel,
in 1e-20 erg/s/cm2/Angstrom, and var[l, y, x] is its variance.
"""
import os
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter

path = os.path.dirname(os.path.abspath(__file__)) + '/'
path_data = os.environ.get('MUSE_UDF_DATA', path + 'data') + '/' #MUSE data, not in the repository
path_outputs = path + 'outputs/'
cube_file = path_data + 'cube/DATACUBE_UDF-10.fits'

c_light = 2.99792e5 #km/s
spaxel_size = 0.2 #arcsec
layer_width = 1.25 #Angstrom
t_exp_muse = 114000 #s, exposure time of the UDF-10 cube
D_wst = 12 #m
D_vlt = 8.2 #m
n_threads = 6

def run_in_parallel(function, values):
    #same as [function(value) for value in values], but faster
    with ThreadPoolExecutor(n_threads) as pool:
        return list(pool.map(function, values))

def load_cube(lam_min=0, lam_max=1e5):
    #lam_min, lam_max: load only these wavelengths (Angstrom), to save memory
    with fits.open(cube_file, memmap=True) as cube:
        header = cube['DATA'].header
        wavelength = header['CRVAL3'] + layer_width * np.arange(header['NAXIS3'])
        first, last = np.searchsorted(wavelength, [lam_min, lam_max])
        data = cube['DATA'].data[first:last].astype('f4')
        var = cube['STAT'].data[first:last].astype('f4')

    bad = ~np.isfinite(data) | ~np.isfinite(var) | (var <= 0)
    data[bad] = 0
    var[bad] = np.inf #no weight in the line search
    good_spaxels = np.mean(bad, axis=0) < 0.2

    return data, var, wavelength[first:last], good_spaxels

def variance_ratio(t_exp_wst):
    #how much the variance increases from the MUSE cube to a WST exposure of t_exp_wst (s)
    t_exp_equivalent = t_exp_wst * (D_wst/D_vlt)**2
    return t_exp_muse / t_exp_equivalent

def degrade_to_wst(data, var, noise_ratio, t_exp_wst, seed=1):
    #add Gaussian noise, such that the variance is multiplied by variance_ratio
    #noise_ratio (one value per layer): measured noise / expected noise, see line_search.py
    R = variance_ratio(t_exp_wst)
    data_wst, var_wst = np.empty_like(data), np.empty_like(var)
    seeds = np.random.SeedSequence(seed).spawn(len(data))

    def degrade_layer(l):
        rng = np.random.default_rng(seeds[l])
        sigma_added = np.sqrt(var[l] * noise_ratio[l]**2 * (R - 1))
        noise = rng.standard_normal(var[l].shape, dtype='f4') * sigma_added
        noise[~np.isfinite(noise)] = 0 #bad voxels
        data_wst[l] = data[l] + noise
        var_wst[l] = var[l] * (1 + noise_ratio[l]**2 * (R - 1))

    run_in_parallel(degrade_layer, range(len(data)))
    return data_wst, var_wst

def subtract_continuum(data, block=25, n_blocks=7):
    #running median along the wavelength: median in blocks of 25 layers, then over 7 blocks (219 Angstrom)
    n_layers, n_y, n_x = data.shape
    edges = block * np.arange(n_layers//block + 1)
    edges[-1] = n_layers
    centers = (edges[:-1] + edges[1:] - 1)/2

    #linear interpolation between the centers of the blocks
    layers = np.arange(n_layers)
    left = np.clip(np.searchsorted(centers, layers) - 1, 0, len(centers) - 2)
    w = np.clip((layers - centers[left])/(centers[left+1] - centers[left]), 0, 1).astype('f4')[:,None]

    data_sub = np.empty_like(data)
    continuum_image = np.zeros([n_y, n_x], dtype='f4')

    def subtract_row(y):
        medians = np.array([np.median(data[i:j,y], axis=0) for i, j in zip(edges[:-1], edges[1:])])
        medians = median_filter(medians, size=(n_blocks, 1), mode='nearest')
        data_sub[:,y] = data[:,y] - (medians[left]*(1 - w) + medians[left+1]*w)
        continuum_image[y] = np.mean(medians, axis=0)

    run_in_parallel(subtract_row, range(n_y))
    return data_sub, continuum_image
