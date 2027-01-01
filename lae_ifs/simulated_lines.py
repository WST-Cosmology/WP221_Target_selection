"""
Simulated emission lines added to the MUSE cube, to measure the completeness, the redshift precision
and the confusion between Lyman alpha and [OII].

Three types of sources: LAE_point (Lya, point-like), LAE_halo (Lya, with an extended halo), OII (doublet, point-like)
"""
import numpy as np
from astropy.table import Table
from scipy.signal import fftconvolve
from muse_cube import c_light, layer_width, spaxel_size, variance_ratio
from line_search import fwhm_to_sigma, template_width
from lae_catalog import max_distance, max_velocity

source_types = ['LAE_point', 'LAE_halo', 'OII']
half_size = 20 #spaxels, half size of the image of a source
half_length = 30 #layers, half length of the spectrum of a source
halo_fraction = 0.65 #fraction of the flux in the halo, typical of Leclercq et al. 2017 (to be checked)
halo_scale = 0.6 #arcsec, scale length of the halo

########## Spectrum of a line (total flux = 1) ##########
def fwhm_instrument(lam):
    #spectral resolution of MUSE in Angstrom, Bacon et al. 2017
    return 5.866e-8*lam**2 - 9.187e-4*lam + 6.040

def spectrum_single(wavelength, lam0, fwhm, asymmetry=0):
    #Gaussian line, with a red wing if asymmetry > 0 ; fwhm in km/s
    sigma = np.hypot(fwhm/c_light*lam0, fwhm_instrument(lam0)) * fwhm_to_sigma
    u = (wavelength - lam0)/sigma
    profile = np.exp(-0.5*(u/(1 + asymmetry*np.tanh(u)))**2)
    return profile/(np.sum(profile)*layer_width)

def spectrum_oii(wavelength, lam0, fwhm, ratio):
    #doublet 3726, 3729 Angstrom, centred on lam0 ; ratio = flux(3729)/flux(3726)
    separation = 2.78/3728.8*lam0
    line_3726 = spectrum_single(wavelength, lam0 - separation/2, fwhm)
    line_3729 = spectrum_single(wavelength, lam0 + separation/2, fwhm)
    return (line_3726 + ratio*line_3729)/(1 + ratio)

########## Image of a source (total flux = 1) ##########
def image_source(lam, halo=False):
    y, x = np.mgrid[-half_size:half_size+1, -half_size:half_size+1]
    r = np.hypot(x, y)*spaxel_size #arcsec

    #image quality: Moffat function, from the header of the cube
    beta = 2.8
    fwhm = 0.62094 - 0.120267*((lam - 5000)/4000 - 0.5) #arcsec
    r0 = fwhm/(2*np.sqrt(2**(1/beta) - 1))
    point = (1 + (r/r0)**2)**(-beta)
    point /= np.sum(point)
    if not halo: return point

    extended = fftconvolve(np.exp(-r/halo_scale), point, 'same')
    extended /= np.sum(extended)
    return (1 - halo_fraction)*point + halo_fraction*extended

########## Simulation ##########
def draw_sources(n_sources, t_exp_wst, good_spaxels, seed=1):
    #random positions, wavelengths, fluxes and line shapes
    rng = np.random.default_rng(1000*seed + int(t_exp_wst/36))
    y, x = np.where(good_spaxels[half_size:-half_size, half_size:-half_size])
    index = rng.integers(len(y), size=n_sources)

    sources = Table()
    sources['x'] = x[index] + half_size
    sources['y'] = y[index] + half_size
    sources['lam'] = rng.uniform(4800, 9300, n_sources) #Angstrom
    #flux in 1e-18 erg/s/cm2: 0.4 to 25 for one hour, scaled with the noise for the other exposures
    flux = 10**rng.uniform(1.6, 3.4, n_sources)/100
    sources['flux'] = flux * np.sqrt(variance_ratio(t_exp_wst)/14.8)
    sources['fwhm'] = rng.uniform(150, 400, n_sources) #km/s
    sources['asymmetry'] = rng.uniform(0, 0.4, n_sources)
    sources['fwhm_oii'] = rng.uniform(60, 200, n_sources) #km/s
    sources['ratio_oii'] = rng.uniform(0.9, 1.5, n_sources)
    sources['type'] = [source_types[i % 3] for i in range(n_sources)]
    return sources

def add_sources(data, wavelength, sources):
    data = data.copy()
    for s in sources:
        l = int((s['lam'] - wavelength[0])/layer_width)
        layers = slice(max(0, l - half_length), l + half_length + 1)
        if s['type'] == 'OII': spectrum = spectrum_oii(wavelength[layers], s['lam'], s['fwhm_oii'], s['ratio_oii'])
        else: spectrum = spectrum_single(wavelength[layers], s['lam'], s['fwhm'], s['asymmetry'])
        image = image_source(s['lam'], halo=(s['type'] == 'LAE_halo'))

        rows = slice(s['y'] - half_size, s['y'] + half_size + 1)
        columns = slice(s['x'] - half_size, s['x'] + half_size + 1)
        data[layers, rows, columns] += 100*s['flux'] * spectrum[:,None,None] * image #cube in 1e-20
    return data

########## Measurement ##########
def extract_spectrum(data_sub, var, x, y, layers, half_width=6):
    #spectrum at the position of a detection, weighted by the template on the sky
    rows = slice(max(0, y - half_width), y + half_width + 1)
    columns = slice(max(0, x - half_width), x + half_width + 1)
    data_cut, weight = data_sub[layers, rows, columns], 1/var[layers, rows, columns]

    y_grid, x_grid = np.mgrid[:data_sub.shape[1], :data_sub.shape[2]]
    r2 = (x_grid - x)**2 + (y_grid - y)**2
    sigma_sky = template_width(5000)[1]
    G = np.exp(-0.5*r2/sigma_sky**2)[rows, columns]
    G /= np.sum(G)

    norm = np.sum(G**2*weight, axis=(1, 2))
    return np.sum(G*data_cut*weight, axis=(1, 2))/norm, 1/norm

def chi2(spectrum, variance, model):
    #best amplitude of the model is analytical, and must be positive
    amplitude = np.sum(spectrum*model/variance)/np.sum(model**2/variance)
    if amplitude <= 0: return np.inf
    return np.sum((spectrum - amplitude*model)**2/variance)

def fit_line(wavelength, spectrum, variance, lam_detection):
    #compare a single line (Lya) and a doublet ([OII]) ; delta_chi2 > 0: [OII] is preferred
    lam_grid = lam_detection + np.arange(-6, 6.1, 0.5)
    chi2_lya, lam_lya = [], []
    chi2_oii = []
    for lam0 in lam_grid:
        for fwhm in [100, 200, 300, 450]:
            for asymmetry in [0, 0.3]:
                chi2_lya.append(chi2(spectrum, variance, spectrum_single(wavelength, lam0, fwhm, asymmetry)))
                lam_lya.append(lam0)
        for fwhm in [60, 130, 200]:
            for ratio in [0.9, 1.2, 1.5]:
                chi2_oii.append(chi2(spectrum, variance, spectrum_oii(wavelength, lam0, fwhm, ratio)))
    best = np.argmin(chi2_lya)
    return lam_lya[best], chi2_lya[best] - np.min(chi2_oii)

def measure_sources(sources, search, var, wavelength):
    #S/N, velocity error and delta_chi2 of each simulated source ; S/N = 0 if it is not detected
    sources = sources.copy()
    for name in ['sn', 'velocity_error', 'delta_chi2']: sources[name] = 0.
    peaks = search['peaks']

    for s in sources:
        distance = np.hypot(peaks['x'] - s['x'], peaks['y'] - s['y'])
        velocity = c_light*(peaks['lam']/s['lam'] - 1)
        candidates = np.where((distance < max_distance) & (np.abs(velocity) < max_velocity))[0]
        if len(candidates) == 0: continue
        best = candidates[np.argmax(peaks['sn'][candidates])]

        l = peaks['layer'][best]
        layers = slice(max(0, l - 16), l + 17)
        spectrum, variance = extract_spectrum(search['data_sub'], var, peaks['x'][best], peaks['y'][best], layers)
        lam_fit, delta_chi2 = fit_line(wavelength[layers], spectrum, variance, peaks['lam'][best])
        s['sn'] = peaks['sn'][best]
        s['velocity_error'] = c_light*(lam_fit/s['lam'] - 1)
        s['delta_chi2'] = delta_chi2
    return sources
