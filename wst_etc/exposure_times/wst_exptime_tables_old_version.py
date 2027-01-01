from pyetc_wst import WST
from pyetc_wst.etc import snr_in_window
import numpy as np
import matplotlib.pyplot as plt
import pickle
import os

wst = WST(log='DEBUG', skip_dataload=False)
wst.info()

# ---------------------------------------------------------------- ETC wrapper
def wst_ect(tracer, detection_band, channel, exposure_time, Lam_Ref, max_mag, fli, obj_sed, redshift):
    temp = 'uniform' if obj_sed == 'uniform' else 'template'
    base_obs = {"INS": 'moslr', "CH": channel, "NDIT": 1, "DIT": exposure_time, "SNR": 0.,
                "Lam_Ref": Lam_Ref, "OBJ_FIB_DISP": 0, "SEE": 1.1, "GLAO": False, "SKYCALC": True,
                "FLI": fli, "MOON_SEP": 45, "AM": 1.2, "PMW": 5,
                "Obj_SED": temp, "SED_Name": obj_sed, "OBJ_MAG": max_mag, "MAG_SYS": "AB",
                "MAG_FIL": detection_band + "SDSS", "Z": redshift,
                "BB_Temp": 9000.0, "PL_Index": -2, "SEL_FLUX": None, "SEL_CWAV": None, "SEL_FWHM": None,
                "Obj_Spat_Dis": "ps", "IMA": 'sersic', "IMA_FWHM": 1.1, "IMA_BETA": None,
                "Sersic_Reff": 0.3, "Sersic_Ind": 1, "COADD_WL": 1, "COADD_XY": 1,
                "SNR_RANGE": False, "LAM_WIN1": 3000, "LAM_WIN2": 10500}
    return wst.build_obs_full(base_obs)

# ---------------------------------------------------------------- tracers
tracer = ['BG', 'LRG', 'ELG', 'LBGu', 'LBGg', 'LBGr']
detection_band = ['r', 'z', 'g', 'r', 'i', 'z']
obj_sed = ['Kinney_ell', 'Kinney_ell', 'Kinney_starb2', 'uniform', 'uniform', 'uniform']
redshift = [0.3, 0.8, 1.2, 0, 0, 0]
max_mag_desi = [19.5, 21.5, 24.1, 24.2, 24.2, 24.2]
max_mag_wst = [21.7, 22.8, 25.2, 25.1, 24.6, 25]
desi_exposure_time = [180, 1000, 1000, 2*60*60, 0, 0]
Sdesi, Swst = 3.8**2, 12**2
desi_to_wst_exposure_time = np.array(desi_exposure_time) * Sdesi / Swst
channel = ["yellow", "red", "green", "yellow", "yellow", "red"]
Lam_Ref = 0 * np.array([7000, 6500, 5500, 7000, 7000, 6500])

# approximate SDSS passband ranges (FWHM), Angstrom
band_range = {'u': (3250, 3850), 'g': (4080, 5460), 'r': (5545, 6920),
              'i': (6860, 8390), 'z': (8660, 9610)}

# manual target-SNR overrides
SNR_OVERRIDE = {'BG': 1.0, 'ELG': 0.1, 'LBGg': 0.4, 'LBGr': 0.13}

# reference FLI per tracer: the DESI observing condition at which the target SNR is defined
fli_ref = ['0.8', '0.5', '0.5', '0.', '0.', '0.']

# moon conditions for the WST exposure times (fraction of lunar illumination) -- edit as needed
moon_fli = {'Bright': '0.8', 'Grey': '0.5', 'Dark': '0.'}

# ---------------------------------------------------------------- which tracers to run
RUN_TRACERS = ['LBGr']          # e.g. ['LBGr'], ['LBGg', 'LBGr'], or None for all tracers
OUTFILE = 'wst_exptime_tables.pkl'
MERGE_INTO_EXISTING = True      # True: update only these tracers in OUTFILE, keep the others

run_idx = list(range(len(tracer))) if RUN_TRACERS is None else [tracer.index(t) for t in RUN_TRACERS]
print('running on:', [tracer[i] for i in run_idx])

# ---------------------------------------------------------------- target SNR per tracer
def target_snr(i, verbose=True):
    lam1, lam2 = band_range[detection_band[i]]
    con, ob, spe, im, _ = wst_ect(tracer[i], detection_band[i], channel[i],
                                  desi_to_wst_exposure_time[i], Lam_Ref[i],
                                  max_mag_desi[i], fli_ref[i], obj_sed[i], redshift[i])
    med = snr_in_window(wst.snr_from_source(con, im, spe, debug=False), lam1=lam1, lam2=lam2)
    if verbose:
        print(f'{tracer[i]}: {desi_exposure_time[i]/60:.2f} min DESI ({desi_to_wst_exposure_time[i]/60:.2f} min WST) '
              f'at {detection_band[i]} = {max_mag_desi[i]}, FLI = {fli_ref[i]} '
              f'=> median SNR in {lam1}-{lam2} A = {med:.3f}')
    med = SNR_OVERRIDE.get(tracer[i], med)
    if verbose:
        print(f'   target SNR used = {med:.3f}')
    return med

# ---------------------------------------------------------------- t(mag) per tracer and moon condition
def make_exptime_function(i, snr, fli):
    lam1, lam2 = band_range[detection_band[i]]
    def exptime(mag):                                     # minutes
        con, ob, spe, im, _ = wst_ect(tracer[i], detection_band[i], channel[i],
                                      desi_to_wst_exposure_time[i], Lam_Ref[i],
                                      mag, fli, obj_sed[i], redshift[i])
        res = wst.time_from_source_window(con, im, spe, lam1=lam1, lam2=lam2,
                                          target_snr=snr, compute='dit', debug=False)
        return res['dit'] / 60.
    exptime.tracer, exptime.target_snr, exptime.band, exptime.fli = tracer[i], snr, detection_band[i], fli
    return exptime

# target SNR is fixed per tracer (DESI reference condition), independent of the WST moon condition
snr_target = {tracer[i]: target_snr(i) for i in run_idx}
print()

# ---------------------------------------------------------------- tabulate: tables[condition][tracer][...]
mag_step = 0.1
if MERGE_INTO_EXISTING and os.path.exists(OUTFILE):
    with open(OUTFILE, 'rb') as fh:
        tables = pickle.load(fh)
    print(f'loaded existing {OUTFILE}: will update {[tracer[i] for i in run_idx]} only')
else:
    tables = {}

for cond, fli_c in moon_fli.items():
    print(f'===== {cond} (FLI = {fli_c}) =====')
    tables.setdefault(cond, {})
    for i in run_idx:
        tr = tracer[i]
        f = make_exptime_function(i, snr_target[tr], fli_c)
        mags = np.round(np.arange(max_mag_wst[i] - 3, max_mag_wst[i] + 1.0 + 1e-9, mag_step), 2)
        t = np.array([f(m) for m in mags])               # minutes
        tables[cond][tr] = {'mag': mags,
                            'tmin': t,
                            'band': detection_band[i],
                            'channel': channel[i],
                            'target_snr': float(snr_target[tr]),
                            'max_mag_wst': max_mag_wst[i],
                            'fli': float(fli_c)}
        t_lim = np.interp(max_mag_wst[i], mags, t)       # max_mag_wst is on the grid
        print(f'{tr}: tabulated {len(mags)} points, '
              f'WST time at {detection_band[i]}-max = {max_mag_wst[i]:.2f}: {t_lim:.2f} min')
    print()

with open(OUTFILE, 'wb') as fh:
    pickle.dump(tables, fh)
print(f'saved -> {OUTFILE}')
for cond in tables:
    print(f'  {cond}: {list(tables[cond])}')
