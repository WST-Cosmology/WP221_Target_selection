"""
WST exposure time versus magnitude for all tracers, with the current ETC and one common setup.

Same recipe as wst_exptime_tables_old_version.py (time to reach a target median SNR per pixel in the detection
band), with, for every tracer:
  - pyetc_wst >= 1.7 (updated MOS-LR throughputs and channel ranges)
  - LSST filters (the zSDSS curve of the ETC wrongly extends to 13500 A)
  - Marco's observing conditions: seeing 1.0", PWV 3.5 mm, average 90 % fibre centering
  - SNR window = detection band, cut to the range of the spectrograph channel

    python wst_exptime_tables_new_version.py          # compute the tables and make the figure
    python wst_exptime_tables_new_version.py --plot   # only remake the figure

Output: wst_exptime_tables_new_version.pkl, tables[condition][survey] = {'tracer', 'mag', 'tmin' (minutes), ...}
        where survey is the WST subsurvey number: 301 LBGu, 302 LBGg, 303 LBGr, 305 BG, 306 LRG, 307 ELG
        e.g. tables['Dark'][303]['tmin']
        wst_exptime_tables_new_version.png (seconds)
Needs the wst_etc environment and internet access (ESO sky model).
"""
import os
import pickle
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUTFILE = os.path.join(HERE, 'wst_exptime_tables_new_version.pkl')
FIGFILE = OUTFILE.replace('.pkl', '.png')

# ---------------------------------------------------------------- setup common to all tracers
FILTERS = 'LSST'                                  # magnitude system of the detection bands
CONDITIONS = {'SEE': 1.0,                         # seeing [arcsec]
              'PWV': 3.5,                         # precipitable water vapour [mm]
              'AM': 1.2,                          # airmass
              'MOON_SEP': 45,                     # moon-target separation [deg]
              'OBJ_FIB_DISP': None,               # None: average 90 % centering; 0: perfect; else offset [arcsec]
              'GLAO': False, 'SKYCALC': True}
MOON_FLI = {'Bright': 0.8, 'Grey': 0.5, 'Dark': 0.}   # fraction of lunar illumination

# SNR windows [A], cut to the channel range below
BAND_RANGE = {'g': (4080, 5460), 'r': (5545, 6920), 'i': (6860, 8390), 'z': (8660, 9610)}   # used by Marco for z
# BAND_RANGE = {'g': (4016, 5518), 'r': (5520, 6910), 'i': (6910, 8180), 'z': (8181, 9234)}   # LSST half-maximum

# ---------------------------------------------------------------- tracers
# survey: WST subsurvey number, key of the saved tables
# snr: target median SNR per pixel. None: SNR reached by a DESI exposure (t_desi, m_desi, moon fli_ref),
#      with the time scaled by the collecting areas and computed with the setup above.
TRACERS = {
    'BG':   dict(survey=305, band='r', channel='yellow', sed='Kinney_ell',    z=0.3, m_wst=21.7, snr=1.0),
    'LRG':  dict(survey=306, band='z', channel='red',    sed='Kinney_ell',    z=0.8, m_wst=22.8, snr=None,
                 m_desi=21.5, t_desi=1000, fli_ref=0.5),
    'ELG':  dict(survey=307, band='g', channel='green',  sed='Kinney_starb2', z=1.2, m_wst=25.2, snr=0.1),
    'LBGu': dict(survey=301, band='r', channel='yellow', sed='uniform',       z=0,   m_wst=25.1, snr=None,
                 m_desi=24.2, t_desi=7200, fli_ref=0.),
    'LBGg': dict(survey=302, band='i', channel='yellow', sed='uniform',       z=0,   m_wst=24.6, snr=0.4),
    'LBGr': dict(survey=303, band='z', channel='red',    sed='uniform',       z=0,   m_wst=25.0, snr=0.13),
}
AREA_RATIO = 3.8**2 / 12**2                       # DESI / WST
MAG_BELOW, MAG_ABOVE, MAG_STEP = 3., 1., 0.1      # grid around m_wst


# ---------------------------------------------------------------- computation
def compute_condition(cond):
    """Tables of all tracers for one moon condition."""
    warnings.filterwarnings('ignore')
    from pyetc_wst import WST, __version__
    from pyetc_wst.etc import snr_in_window
    if tuple(map(int, __version__.split('.')[:2])) < (1, 7):
        raise RuntimeError(f'pyetc_wst {__version__} is too old, 1.7 or later is needed')
    wst = WST(log='ERROR', skip_dataload=False)

    def build(t, mag, dit, fli):
        con, _, spe, im, _ = wst.build_obs_full({
            'INS': 'moslr', 'CH': t['channel'], 'NDIT': 1, 'DIT': dit, 'FLI': fli, **CONDITIONS,
            'Obj_SED': 'uniform' if t['sed'] == 'uniform' else 'template', 'SED_Name': t['sed'], 'Z': t['z'],
            'OBJ_MAG': mag, 'MAG_SYS': 'AB', 'MAG_FIL': t['band'] + FILTERS,
            'Obj_Spat_Dis': 'ps', 'COADD_WL': 1, 'COADD_XY': 1,
            # required by the ETC but not used here
            'SNR': 0., 'Lam_Ref': 0, 'SNR_RANGE': False, 'LAM_WIN1': 0, 'LAM_WIN2': 0,
            'BB_Temp': 9000., 'PL_Index': -2, 'SEL_FLUX': None, 'SEL_CWAV': None, 'SEL_FWHM': None,
            'IMA': 'sersic', 'IMA_FWHM': 1., 'IMA_BETA': None, 'Sersic_Reff': 0.3, 'Sersic_Ind': 1})
        return con, im, spe

    table = {}
    for name, t in TRACERS.items():
        ins = wst.moslr[t['channel']]
        lam1, lam2 = max(BAND_RANGE[t['band']][0], ins['lbda1']), min(BAND_RANGE[t['band']][1], ins['lbda2'])
        snr = t['snr']
        if snr is None:
            res = wst.snr_from_source(*build(t, t['m_desi'], t['t_desi'] * AREA_RATIO, t['fli_ref']), debug=False)
            snr = snr_in_window(res, lam1, lam2)
        mags = np.round(np.arange(t['m_wst'] - MAG_BELOW, t['m_wst'] + MAG_ABOVE + 1e-9, MAG_STEP), 2)
        tsec, dit = [], 60.
        for mag in mags:                          # start from the previous solution (faster, same result)
            r = wst.time_from_source_window(*build(t, mag, dit, MOON_FLI[cond]), lam1=lam1, lam2=lam2,
                                            target_snr=snr, unit='pixel', compute='dit', debug=False)
            dit = float(r['dit'])
            if abs(r['median_snr'] / snr - 1) > 1e-3 and not r.get('dit_at_min_floor'):
                raise RuntimeError(f'{cond} {name} mag = {mag}: SNR = {r["median_snr"]:.4f}, target {snr:.4f}')
            tsec.append(dit)
        table[t['survey']] = {
            'tracer': name, 'mag': mags, 'tmin': np.array(tsec) / 60., 'band': t['band'], 'channel': t['channel'],
            'target_snr': float(snr), 'max_mag_wst': t['m_wst'], 'fli': MOON_FLI[cond],
            'filter': t['band'] + FILTERS, 'window': (lam1, lam2),
            'conditions': dict(CONDITIONS), 'etc_version': __version__}
    return table


def time_at_limit(d):
    """Exposure time [s] at the WST limiting magnitude (a point of the grid)."""
    return 60 * np.interp(d['max_mag_wst'], d['mag'], d['tmin'])


# ---------------------------------------------------------------- figure
def plot(tables):
    import matplotlib.pyplot as plt
    conds = list(tables)
    colors = plt.cm.tab10(np.arange(10))
    fig, axes = plt.subplots(1, len(conds), figsize=(16, 5.4), sharey=True)
    for ax, cond in zip(axes, conds):
        for color, (survey, d) in zip(colors, tables[cond].items()):
            sel = d['mag'] <= d['max_mag_wst'] + 0.5 + 1e-9
            ax.plot(d['mag'][sel], 60 * d['tmin'][sel], color=color, lw=2,
                    label=f"{survey} {d['tracer']}: {d['filter']} ({d['window'][0]}-{d['window'][1]} A), SNR/pixel = {d['target_snr']:.2f}")
            ax.plot(d['max_mag_wst'], time_at_limit(d), 'o', color=color, ms=6)
        ax.set_yscale('log')
        ax.set_title(f"{cond} (FLI = {d['fli']:g})")
        ax.set_xlabel('magnitude in detection band (AB)')
        ax.grid(alpha=0.3, which='both')
    axes[0].set_ylabel('WST exposure time [s]')
    c = d['conditions']
    centering = '90% centering' if c['OBJ_FIB_DISP'] is None else f"fibre offset {c['OBJ_FIB_DISP']}\""
    fig.suptitle(f"ETC {d['etc_version']}, seeing {c['SEE']}\", PWV {c['PWV']} mm, airmass {c['AM']}, {centering} "
                 "(dots: WST limiting magnitude)", fontsize=11)
    fig.legend(*axes[0].get_legend_handles_labels(), loc='lower center', ncol=3, fontsize=9, frameon=False)
    fig.tight_layout(rect=(0, 0.09, 1, 1))
    fig.savefig(FIGFILE, dpi=150)
    print('saved ->', FIGFILE)
    plt.show()


if __name__ == '__main__':
    if '--plot' in sys.argv:
        with open(OUTFILE, 'rb') as fh:
            tables = pickle.load(fh)
    else:
        with ProcessPoolExecutor(len(MOON_FLI)) as pool:      # one process per moon condition
            tables = dict(zip(MOON_FLI, pool.map(compute_condition, MOON_FLI)))
        with open(OUTFILE, 'wb') as fh:
            pickle.dump(tables, fh)
        print('saved ->', OUTFILE)

    print(f'\nWST exposure time [s] at the limiting magnitude\n{"survey":10s}{"filter":>7s}{"window [A]":>12s}{"SNR/pix":>9s}{"mag":>6s}'
          + ''.join(f'{c:>8s}' for c in tables))
    for survey, d in next(iter(tables.values())).items():
        print(f'{survey} {d["tracer"]:6s}{d["filter"]:>7s}{"%d-%d" % d["window"]:>12s}{d["target_snr"]:9.3f}{d["max_mag_wst"]:6.1f}'
              + ''.join(f'{time_at_limit(tables[c][survey]):8.0f}' for c in tables))
    plot(tables)
