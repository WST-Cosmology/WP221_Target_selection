"""
Exposure times from the old code (wst_exptime_tables_old_version.py, run with ETC 1.6: wst_exptime_tables_old_version.pkl)
and from the new code (wst_exptime_tables_new_version.py), for each tracer.  -> wst_exptime_old_vs_new.png
"""
import os
import pickle

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

from wst_exptime import load_tables

HERE = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(HERE, 'wst_exptime_tables_old_version.pkl'), 'rb') as fh:
    old = pickle.load(fh)                         # old[moon][tracer]
new = load_tables()                               # new[moon][survey]
MOONS = {'Bright': '#D98200', 'Grey': '#7F7F7F', 'Dark': '#0B3C6F'}


def t_lim(d):
    """Time [s] at the survey magnitude limit."""
    return 60 * np.interp(d['max_mag_wst'], d['mag'], d['tmin'])


plt.rcParams.update({'font.size': 11, 'axes.spines.top': False, 'axes.spines.right': False})
fig, axes = plt.subplots(2, 3, figsize=(14, 9.4), sharey=True)
for ax, survey in zip(axes.flat, sorted(new['Dark'])):
    name = new['Dark'][survey]['tracer']
    ref = new['Dark'][survey]
    for k, (moon, color) in enumerate(MOONS.items()):
        o, n = old[moon][name], new[moon][survey]
        assert o['max_mag_wst'] == n['max_mag_wst']
        for d, style in ((o, dict(ls=(0, (4, 2)), lw=1.6)), (n, dict(ls='-', lw=2.4))):
            sel = d['mag'] <= d['max_mag_wst'] + 0.5 + 1e-9
            ax.plot(d['mag'][sel], 60 * d['tmin'][sel], color=color, **style)
            ax.plot(d['max_mag_wst'], t_lim(d), 'o', ms=6, color=color, mfc='white' if d is o else color, zorder=3)
        ax.text(0.03, 0.90 - 0.06 * k, f"{moon}: {t_lim(o):.0f} → {t_lim(n):.0f}  (×{t_lim(n) / t_lim(o):.2f})",
                transform=ax.transAxes, va='top', fontsize=10, color=color, fontweight='bold')
    ax.text(0.03, 0.965, f"Time at {ref['band']} = {ref['max_mag_wst']} [s]:  old → new", transform=ax.transAxes,
            va='top', fontsize=10)
    ax.axvline(ref['max_mag_wst'], color='0.8', lw=1, zorder=0)
    ax.set(yscale='log', ylim=(2, 3e5), xlabel=f"{ref['band']} magnitude (AB)")
    ax.set_title(f"{survey}  {name}", loc='left', fontweight='bold')
    ax.grid(alpha=0.25)
for ax in axes[:, 0]:
    ax.set_ylabel('WST exposure time [s]')

handles = [Line2D([], [], color=c, lw=3, label=f"{m} (FLI = {new[m][303]['fli']:g})") for m, c in MOONS.items()]
handles += [Line2D([], [], color='k', ls=(0, (4, 2)), lw=1.6, marker='o', mfc='white', label='old code'),
            Line2D([], [], color='k', lw=2.4, marker='o', label='new code')]
fig.legend(handles=handles, loc='upper center', bbox_to_anchor=(0.5, 0.96), ncol=5, frameon=False)
fig.suptitle('WST exposure times: old and new code', fontsize=15, fontweight='bold', y=0.985)

d = new['Dark'][303]
c = d['conditions']
snr = {t: (old['Dark'][t]['target_snr'], new['Dark'][s]['target_snr']) for t, s in (('LRG', 306), ('LBGu', 301))}
fig.text(0.5, 0.012,
         'Old:  ETC 1.6, SDSS filters, seeing 1.1", PWV 1 mm, perfect fibre centering\n'
         f"New:  ETC {d['etc_version']}, LSST filters, seeing {c['SEE']}\", PWV {c['PWV']} mm, 90% fibre centering\n"
         'Dots and vertical lines: survey magnitude limits. Same target SNR per pixel in both codes, except '
         + ' and '.join(f'{t} ({a:.2f} → {b:.2f})' for t, (a, b) in snr.items()) + ', recomputed from DESI.',
         ha='center', va='bottom', fontsize=10, linespacing=1.5)
fig.tight_layout(rect=(0, 0.085, 1, 0.925))
fig.savefig(os.path.join(HERE, 'wst_exptime_old_vs_new.png'), dpi=180)
