import numpy as np
import matplotlib.pyplot as plt

import pyccl as ccl
import sys
sys.path.append('../forecasts/')
import fisher_matrix_bao_SuEisenstein

import _tracer_spectroscopic_efficiency
import _survey_design_telescope_metrics
import _survey_design_science_metrics

import pickle
def save_pickle(dat, filename, **kwargs):
    file = open(filename,'wb')
    pickle.dump(dat, file)
    file.close()
def load(filename, **kwargs):
    with open(filename, 'rb') as fin:
        return pickle.load(fin, **kwargs)

h=0.677
deltac=1.686
H0=100*h
c_ls=300*10**3
nlim=10000
n_s=0.968
cosmo = ccl.Cosmology(Omega_c=0.27, Omega_b=0.045, h=h, A_s=2.1e-9, n_s=n_s,transfer_function='boltzmann_camb')

path = '../target_selection/photom_redshift_distribution/'

f_good_obs_condition = 0.8
f_night_hours_per_24_bours = 9.5/24
f_bright_time = 0.33
f_grey_time = 0.15
f_dark_time = 0.52
t_exp_bright = 100
t_exp_grey = 600
t_exp_dark = 1000

config_survey_bright_desilike = {'survey_type': 'Bright_desilike',
                 'N_fibres': 30000,
                  'S_FoV': 2.5,
                 'S_survey': 18000,
                 'exposure_time': t_exp_bright, 
                 'observation_fraction': f_good_obs_condition * f_night_hours_per_24_bours * f_bright_time,
                 'tracer_N_zm_file' : [path+f'LS_BG_BRIGHT_WST.npz'],
                 'tracers' : ['BG_bright'],
                 'limiting_mag_band': ['r'],
                 'color' : ['gold']}

config_survey_bright_desilike_bao = {'survey_type': 'Bright_desilike_bao',
                 'N_fibres': 30000,
                  'S_FoV': 2.5,
                 'S_survey': 18000,
                 'exposure_time': t_exp_bright, 
                 'observation_fraction': f_good_obs_condition * f_night_hours_per_24_bours * f_bright_time,
                 'tracer_N_zm_file' : [path+f'LS_BG_BRIGHT_WST.npz'],
                 'tracers' : ['BG_bright'],
                 'limiting_mag_band': ['r'],
                 'color' : ['gold']}

config_survey_grey_desilike = {'survey_type': 'Grey_desilike',
                 'N_fibres': 30000,
                      'S_FoV': 2.5,
                 'S_survey': 18000,
                 'exposure_time': t_exp_grey, 
                 'observation_fraction': f_good_obs_condition * f_night_hours_per_24_bours * f_grey_time,
                 'tracer_N_zm_file' : [path+f'LS_BG_FAINT_WST.npz', 
                                       path+f'LS_LRG_WST.npz',
                                       path+f'LS_ELG_WST.npz'],
                 'tracers' : ['BG_grey', 'LRG', 'ELG'],
                 'limiting_mag_band': ['r', 'z', 'g'],
                 'color' : ['darkorange', 'brown','peru']}

config_survey_grey_desilike_bao = {'survey_type': 'Grey_desilike_bao',
                 'N_fibres': 30000,
                      'S_FoV': 2.5,
                 'S_survey': 18000,
                 'exposure_time': t_exp_grey, 
                 'observation_fraction': f_good_obs_condition * f_night_hours_per_24_bours * f_grey_time,
                 'tracer_N_zm_file' : [path+f'LS_BG_FAINT_WST.npz', 
                                       path+f'LS_LRG_WST.npz',
                                       path+f'LS_ELG_WST.npz'],
                 'tracers' : ['BG_grey', 'LRG', 'ELG'],
                 'limiting_mag_band': ['r', 'z', 'g'],
                 'color' : ['darkorange', 'brown','peru']}

config_survey_grey_magmax = {'survey_type': 'Grey_MagMax',
                 'N_fibres': 30000,
                      'S_FoV': 2.5,
                 'S_survey': 18000,
                 'exposure_time': t_exp_grey, 
                 'observation_fraction': f_good_obs_condition * f_night_hours_per_24_bours * f_grey_time,
                 'tracer_N_zm_file' : [path+f'COSMOS_H_MagLim_WST.npz',
                                       path+f'COSMOS_H_MagLim_WST.npz',
                                       path+f'COSMOS_H_MagLim_WST.npz',
                                       path+f'COSMOS_H_MagLim_WST.npz'],
                 'tracers' : ['MagMax',
                              'MagMax_lowz', 'MagMax_midz', 'MagMax_highz'],
                 'limiting_mag_band': [ 'H','H', 'H', 'H'],
                 'color' : ['cyan',
                            'b', 'darkblue', 'dodgerblue']}

config_survey_dark_qso_only = {'survey_type': 'Dark_qso_only',
                 'N_fibres': 30000,
                      'S_FoV': 2.5,
                 'S_survey': 18000,
                 'exposure_time': t_exp_dark, 
                 'observation_fraction': f_good_obs_condition * f_night_hours_per_24_bours * f_dark_time,
                 'tracer_N_zm_file' : [None],
                 'tracers' : ['QSO_qlf'],
                 'limiting_mag_band': ['r'],
                    'color' : ['k']}

config_survey_dark_qso_only_bao = {'survey_type': 'Dark_qso_only_bao',
                 'N_fibres': 30000,
                      'S_FoV': 2.5,
                 'S_survey': 18000,
                 'exposure_time': t_exp_dark, 
                 'observation_fraction': f_good_obs_condition * f_night_hours_per_24_bours * f_dark_time,
                 'tracer_N_zm_file' : [None],
                 'tracers' : ['QSO_qlf'],
                 'limiting_mag_band': ['r'],
                    'color' : ['k']}

config_survey_dark_lbg_only = {'survey_type': 'Dark_lbg_only',
                 'N_fibres': 30000,
                      'S_FoV': 2.5,
                 'S_survey': 18000,
                 'exposure_time': t_exp_dark, 
                 'observation_fraction': f_good_obs_condition * f_night_hours_per_24_bours * f_dark_time,
                 'tracer_N_zm_file' : [path+f'COSMOS_LBG_udropout_highz.npz',
                                       path+f'COSMOS_LBG_gdropout.npz', 
                                       path+f'COSMOS_LBG_rdropout.npz'],
                 'tracers' : ['LBGu', 
                              'LBGg', 'LBGr'],
                 'limiting_mag_band': ['r', 'i', 'z'],
                    'color' : ['m','g','r']}

config_survey_dark_lbg_only_bao = {'survey_type': 'Dark_lbg_only_bao',
                 'N_fibres': 30000,
                      'S_FoV': 2.5,
                 'S_survey': 18000,
                 'exposure_time': t_exp_dark, 
                 'observation_fraction': f_good_obs_condition * f_night_hours_per_24_bours * f_dark_time,
                 'tracer_N_zm_file' : [path+f'COSMOS_LBG_udropout_highz.npz',
                                       path+f'COSMOS_LBG_gdropout.npz', 
                                       path+f'COSMOS_LBG_rdropout.npz'],
                 'tracers' : ['LBGu', 'LBGg', 'LBGr'],
                 'limiting_mag_band': ['r', 'i', 'z'],
                    'color' : ['m','g','r']}

mag_max_eval_range = {'Bright_desilike': [[19, 20.42+0.2/2]],
                      'Grey_desilike'  : [[20.42, 21.1+0.2/2], [20, 22.6+0.2/2], [23,25.06+0.2/2]],
                      'Bright_desilike_bao': [[19, 20.42+0.2/2]],
                      'Grey_desilike_bao'  : [[20.42, 21.1+0.2/2], [20, 22.6+0.2/2], [23,25.06+0.2/2]],
                      'Grey_MagMax': [[19, 22], [19, 22], [19, 22], [19, 22]], 
                      'Dark_lbg_only'  : [[24.2, 26], [24.2, 26], [24.2, 26]],
                      'Dark_lbg_only_bao'  : [[24.2, 26], [24.2, 26], [24.2, 26]],
                      'Dark_qso_only'  : [[23, 25]],
                      'Dark_qso_only_bao'  : [[23, 25]]}

redshift_eval_range = {'Bright_desilike': [[0, 1.55]],
                      'Grey_desilike'  :  [[0, 1.55], [0, 1.55], [0, 1.55]],
                      'Bright_desilike_bao': [[0, 0.4]],
                      'Grey_desilike_bao'  :  [[0.4, 0.7], [0.7, 1.1], [1.1, 1.55]],
                      'Grey_MagMax': [[0., 1.55],[0., 0.7], [0.7, 1.1], [1.1, 1.55]], 
                      'Dark_lbg_only'  :  [[2.5, 4], 
                                           [3, 4.5], 
                                           [4.5, 5.5]],
                       'Dark_lbg_only_bao'  :  [[2.5, 3.5], [3.5, 4.5], [4.5, 5.5]],
                      'Dark_qso_only'  : [[0.8, 3.1]],
                      'Dark_qso_only_bao'  : [[1.55, 2.1]]}

multi_mag_bin_approach = {'Bright_desilike': [False],
                          'Grey_desilike'  :  [False, False, False, False],
                          'Bright_desilike_bao': [False],
                          'Grey_desilike_bao'  :  [False, False, False, False],
                          'Grey_MagMax': [False,False,False,False], 
                          'Dark_lbg_only'  : [True, True, True],
                           #  'Dark_lbg_only'  : [False, False, False],
                          'Dark_lbg_only_bao'  : [True, True, True],
                         'Dark_qso_only'  : [False],
                         'Dark_qso_only_bao'  : [False]}

#config_surveys = [config_survey_bright_desilike, config_survey_grey_desilike,config_survey_grey_desilike_bao, config_survey_bright_desilike_bao]
#config_surveys = [config_survey_dark_qso_only, config_survey_dark_qso_only_bao]
config_surveys = [config_survey_dark_lbg_only]

which_param=['fnl','neutrinos']

for i, config_survey in enumerate(config_surveys):

    survey = config_survey['survey_type']

    #if survey != 'Dark': continue

    config_survey_update = _survey_design_telescope_metrics.Survey_design_telescope_metrics(config_survey,mag_max_eval_range=mag_max_eval_range[survey], max_mag=None)   

    per_tracer_forecasts = _survey_design_science_metrics.Survey_design_science_metrics(config_survey_update, cosmo, 
                                                                               redshift_eval_range =redshift_eval_range[survey], 
                                                                               mag_max_eval_range=mag_max_eval_range[survey],
                                                                                multi_mag_bin_approach=multi_mag_bin_approach[survey],
                                                                                       which_param=which_param)

    total_Informations = _survey_design_science_metrics.build_total_survey_information_metrics(config_survey_update, per_tracer_forecasts, which_param=which_param)

    file_to_save = {}
    file_to_save['config_survey'] = config_survey_update
    file_to_save['per_tracer_forecasts'] = per_tracer_forecasts
    file_to_save['total_survey_Informations'] = total_Informations

    params = ''
    for p in which_param:
        params += p + '_'

    save_pickle(file_to_save, './telescope_and_science_metrics/'+'survey_design_' + survey + '_' + params + 'forecast.pkl')

    