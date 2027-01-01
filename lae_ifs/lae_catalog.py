"""
Catalogue of Lyman-alpha emitters (LAE) of the MUSE HUDF DR2 (Bacon et al. 2023), and comparison with the detections.
"""
import numpy as np
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS
from muse_cube import path_data, path_outputs, cube_file, c_light

lam_lya = 1215.67 #Angstrom
area_hudf = 8.952/3600 #deg2, full MUSE HUDF field
sn_min = 6 #detection threshold
max_distance = 4 #spaxels (0.8 arcsec)
max_velocity = 500 #km/s

def vacuum_to_air(lam):
    #MUSE wavelengths are in air
    return lam/(1 + 2.735182e-4 + 131.4182/lam**2 + 2.76249e8/lam**4)

def load_lae_catalog():
    #all LAEs of the full field
    cat = Table.read(path_data + 'catalog/dr2_main_09.fits')
    lae = Table()
    lae['ID'] = cat['ID']
    lae['ra'] = cat['RA']
    lae['dec'] = cat['DEC']
    lae['z'] = cat['Z']
    lae['z_systemic'] = cat['ZSYS']
    lae['z_confidence'] = np.array(cat['ZCONF']).astype(int) #1: low, 3: secure
    lae['flux'] = cat['LYALPHA_EMI_FLUX']/100 #1e-18 erg/s/cm2
    lae['flux_sn'] = cat['LYALPHA_EMI_SNR']
    lae['lam'] = vacuum_to_air(lam_lya*(1 + lae['z']))
    #continuum magnitude, redward of Lyman alpha
    lae['mag_continuum'] = np.where(lae['z'] < 4.6, cat['MAG_F775W'], cat['MAG_F850LP'])

    mask = (lae['z'] > 2.8) & (lae['z'] < 6.8)
    mask &= np.isfinite(lae['flux']) & (lae['flux'] > 0) & (lae['flux'] < 1e8)
    return lae[mask]

def select_in_cube(lae, good_spaxels, lam_min=4760, lam_max=9350):
    #LAEs inside the UDF-10 cube, with their position in spaxels
    header = fits.getheader(cube_file, 'DATA')
    lae = lae.copy()
    lae['x'], lae['y'] = WCS(header).celestial.all_world2pix(lae['ra'], lae['dec'], 0)

    n_y, n_x = good_spaxels.shape
    mask = (lae['x'] > 3) & (lae['x'] < n_x - 4)
    mask &= (lae['y'] > 3) & (lae['y'] < n_y - 4)
    mask &= (lae['lam'] > lam_min) & (lae['lam'] < lam_max)
    mask &= lae['flux_sn'] > 2
    lae = lae[mask]

    x, y = np.round(lae['x']).astype(int), np.round(lae['y']).astype(int)
    return lae[good_spaxels[y, x]]

def mask_bright_spaxels(continuum_image, good_spaxels, fraction=0.02):
    #remove the brightest spaxels, where the continuum subtraction leaves residuals
    #a larger fraction also removes the bright LAEs: 10% is too much
    return good_spaxels & (continuum_image < np.quantile(continuum_image[good_spaxels], 1 - fraction))

def load_detections(name, inverted=False, fraction_masked=0.02, sn_min=sn_min):
    #detections saved by generate_line_detections.py ; name: 'deep', '900s_seed1'...
    #inverted: detections in the sign-inverted cube, which are all false
    file = np.load(path_outputs + f'detections_{name}.npz')
    suffix = '_inverted' if inverted else ''
    peaks = {key: file[key + suffix] for key in ['x', 'y', 'layer', 'lam', 'sn']}
    return select_detections(peaks, load_good_spaxels(fraction_masked), sn_min=sn_min)

def load_good_spaxels(fraction_masked=0.02):
    #the same mask for all the cubes, from the deep cube
    file = np.load(path_outputs + 'detections_deep.npz')
    return mask_bright_spaxels(file['continuum_image'], file['good_spaxels'], fraction=fraction_masked)

def select_detections(peaks, good_spaxels, sn_min=sn_min):
    mask = (peaks['sn'] > sn_min) & good_spaxels[peaks['y'], peaks['x']]
    return {key: peaks[key][mask] for key in peaks.keys()}

def match(lae, detections):
    #for each LAE: index of the detection with the highest S/N at the same position and wavelength, or -1
    index = np.full(len(lae), -1)
    for i in range(len(lae)):
        distance = np.hypot(detections['x'] - lae['x'][i], detections['y'] - lae['y'][i])
        velocity = c_light*(detections['lam']/lae['lam'][i] - 1)
        candidates = np.where((distance < max_distance) & (np.abs(velocity) < max_velocity))[0]
        if len(candidates) > 0:
            index[i] = candidates[np.argmax(detections['sn'][candidates])]
    return index

########## What are the detections? LAEs and contaminants ##########
#main emission lines of galaxies, wavelengths in vacuum (Angstrom)
galaxy_lines = {'Lya': 1215.67, 'CIV': 1549.5, 'HeII': 1640.4, 'OIII]': 1663.5, 'CIII]': 1907.7, 'MgII': 2799.1,
                'OII': 3728.8, 'NeIII': 3869.9, 'Hd': 4102.9, 'Hg': 4341.7, 'Hb': 4862.7, 'OIII4959': 4960.3,
                'OIII5007': 5008.2, 'HeI': 5877.2, 'OI': 6302.0, 'Ha': 6564.6, 'NII': 6585.3, 'SII': 6725.0}
labels = ['LAE', 'OII', 'other line', 'unknown']
max_distance_galaxy = 8 #spaxels (1.6 arcsec): galaxies are more extended than LAEs

def load_all_sources():
    #all the sources of the MUSE catalogue (not only LAEs), with their position in the cube
    cat = Table.read(path_data + 'catalog/dr2_main_09.fits')
    x, y = WCS(fits.getheader(cube_file, 'DATA')).celestial.all_world2pix(cat['RA'], cat['DEC'], 0)
    return {'x': x, 'y': y, 'z': np.array(cat['Z'])}

def identify_detections(detections, sources):
    #for each detection: 'LAE', 'OII', 'other line' (of a galaxy at known redshift), or 'unknown' (noise, residuals)
    names = list(galaxy_lines.keys())
    label = []
    for x, y, lam in zip(detections['x'], detections['y'], detections['lam']):
        distance = np.hypot(sources['x'] - x, sources['y'] - y)
        nearest, line = max_distance_galaxy, 'unknown'
        for name in names:
            lam_line = vacuum_to_air(galaxy_lines[name]*(1 + sources['z']))
            velocity = c_light*(lam/lam_line - 1)
            candidates = np.abs(velocity) < max_velocity
            if np.any(candidates) and np.min(distance[candidates]) < nearest:
                nearest, line = np.min(distance[candidates]), name

        if line == 'Lya': label.append('LAE')
        elif line in ['OII', 'unknown']: label.append(line)
        else: label.append('other line')
    return np.array(label)
