"""
Run the line search on the deep cube, on the cubes degraded to WST exposures, and on simulated lines.
Takes about 15 min and 6 GB of memory. Results in outputs/, read by the notebooks 4 and 5.

    python generate_line_detections.py
"""
import time
import numpy as np
import muse_cube
import line_search
import lae_catalog
import simulated_lines

t_exp_list = [900, 3600, 14400] #s, WST exposures
seed_list = [1, 2, 3, 4, 5] #noise realisations
seed_list_simulated = [1, 2, 3, 4]
n_sources = 400 #simulated lines per realisation
path = muse_cube.path_outputs

def save_detections(name, search, good_spaxels):
    results = {'noise_ratio': search['noise_ratio'], 'continuum_image': search['continuum_image'], 'good_spaxels': good_spaxels}
    for key in search['peaks'].keys():
        results[key] = search['peaks'][key]
        results[key + '_inverted'] = search['peaks_inverted'][key]
    np.savez_compressed(path + f'detections_{name}.npz', **results)

def generate_deep(data, var, wavelength, good_spaxels):
    search = line_search.line_search(data, var, wavelength, good_spaxels)
    save_detections('deep', search, good_spaxels)
    return search['noise_ratio'], search['continuum_image']

def generate_wst(data, var, wavelength, good_spaxels, noise_ratio, t_exp, seed):
    data_wst, var_wst = muse_cube.degrade_to_wst(data, var, noise_ratio, t_exp, seed=seed)
    search = line_search.line_search(data_wst, var_wst, wavelength, good_spaxels)
    save_detections(f'{t_exp}s_seed{seed}', search, good_spaxels)

def generate_simulated_lines(data, var, wavelength, good_spaxels, noise_ratio, continuum_image, t_exp, seed):
    empty_spaxels = lae_catalog.mask_bright_spaxels(continuum_image, good_spaxels, fraction=0.10)
    sources = simulated_lines.draw_sources(n_sources, t_exp, empty_spaxels, seed=seed)
    data_sim = simulated_lines.add_sources(data, wavelength, sources)
    data_wst, var_wst = muse_cube.degrade_to_wst(data_sim, var, noise_ratio, t_exp, seed=[seed, 77])
    del data_sim #memory
    search = line_search.line_search(data_wst, var_wst, wavelength, good_spaxels)
    sources = simulated_lines.measure_sources(sources, search, var_wst, wavelength)
    sources.write(path + f'simulated_lines_{t_exp}s_seed{seed}.ecsv', overwrite=True)

if __name__ == '__main__':

    cube = muse_cube.load_cube() #data, var, wavelength, good_spaxels
    noise_ratio, continuum_image = generate_deep(*cube)
    print('deep cube: done')

    for t_exp in t_exp_list:
        for seed in seed_list:
            t0 = time.time()
            generate_wst(*cube, noise_ratio, t_exp, seed)
            print(f'WST {t_exp} s, seed {seed}: done in {time.time() - t0:.0f} s')
        for seed in seed_list_simulated:
            t0 = time.time()
            generate_simulated_lines(*cube, noise_ratio, continuum_image, t_exp, seed)
            print(f'simulated lines, WST {t_exp} s, seed {seed}: done in {time.time() - t0:.0f} s')
