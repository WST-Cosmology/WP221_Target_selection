"""
Blind search of emission lines in a cube: matched filter, then peaks of S/N.

S/N(x0, y0, lam0) = sum(G * data/var) / sqrt(sum(G^2/var)),  G = 3D Gaussian centred on (x0, y0, lam0)
"""
import numpy as np
from scipy.ndimage import gaussian_filter1d, maximum_filter
from muse_cube import run_in_parallel, subtract_continuum, c_light, spaxel_size, layer_width

fwhm_sky = 0.75 #arcsec
fwhm_line = 300 #km/s
fwhm_to_sigma = 1/2.3548
sn_min_saved = 4 #peaks below are not saved

def template_width(lam):
    #sigma of the template along the wavelength (in layers) and on the sky (in spaxels)
    sigma_lam = fwhm_line/c_light * lam / layer_width * fwhm_to_sigma
    sigma_sky = fwhm_sky/spaxel_size * fwhm_to_sigma
    return sigma_lam, sigma_sky

def matched_filter(data, var, wavelength, block=150, margin=16):
    #the width of the template is updated every 150 layers ; margin: layers added to avoid edge effects
    n_layers = len(data)
    sn = np.empty_like(data)

    def filter_block(start):
        stop = min(start + block, n_layers)
        first, last = max(0, start - margin), min(n_layers, stop + margin)
        sigma_lam, sigma_sky = template_width(wavelength[(start + stop)//2])

        weight = 1/var[first:last]
        signal = data[first:last] * weight
        #a 3D Gaussian is the product of three 1D Gaussians: one axis at a time
        for axis, sigma in enumerate([sigma_lam, sigma_sky, sigma_sky]):
            signal = gaussian_filter1d(signal, sigma, axis=axis, mode='constant')
            #G^2 is a Gaussian of width sigma/sqrt(2), divided by 2*sqrt(pi)*sigma
            weight = gaussian_filter1d(weight, sigma/np.sqrt(2), axis=axis, mode='constant')
            weight /= 2*np.sqrt(np.pi)*sigma

        sn_block = signal/np.sqrt(np.maximum(weight, 1e-30))
        sn[start:stop] = sn_block[start-first:stop-first]

    run_in_parallel(filter_block, range(0, n_layers, block))
    return sn

def scatter(values):
    #standard deviation, not sensitive to the few spaxels with real sources
    return 1.4826*np.median(np.abs(values - np.median(values)))

def noise_per_layer(cube, good_spaxels):
    return np.array(run_in_parallel(lambda layer: scatter(layer[good_spaxels]), cube))

def find_peaks(sn, good_spaxels, block=300, margin=4):
    #local maxima of S/N, in 7 layers and 5x5 spaxels
    n_layers = len(sn)

    def find_peaks_block(start):
        stop = min(start + block, n_layers)
        first, last = max(0, start - margin), min(n_layers, stop + margin)
        s = sn[first:last]
        mask = s > sn_min_saved
        mask *= s == maximum_filter(s, size=(7, 5, 5))
        mask *= good_spaxels
        mask[:start-first] = False
        mask[stop-first:] = False
        layer, y, x = np.where(mask)
        return np.array([x, y, layer + first, s[mask]])

    x, y, layer, sn_peak = np.hstack(run_in_parallel(find_peaks_block, range(0, n_layers, block)))
    return {'x': x.astype(int), 'y': y.astype(int), 'layer': layer.astype(int), 'sn': sn_peak}

def line_search(data, var, wavelength, good_spaxels):
    #full search: continuum, matched filter, normalisation, peaks
    data_sub, continuum_image = subtract_continuum(data)
    sn = matched_filter(data_sub, var, wavelength)
    noise_ratio = noise_per_layer(sn, good_spaxels) #measured noise / expected noise, after the filter
    sn /= np.maximum(noise_ratio, 1e-6)[:,None,None]

    peaks = find_peaks(sn, good_spaxels)
    peaks['lam'] = wavelength[peaks['layer']]
    peaks_inverted = find_peaks(-sn, good_spaxels) #no real emission line there: false detections
    peaks_inverted['lam'] = wavelength[peaks_inverted['layer']]

    return {'data_sub': data_sub, 'continuum_image': continuum_image, 'sn': sn, 'noise_ratio': noise_ratio,
            'peaks': peaks, 'peaks_inverted': peaks_inverted}
