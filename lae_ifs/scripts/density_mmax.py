"""
Cumulative LAE surface density n(<m_max), as in the density figure of the WST target-selection paper (Payerne et al. 2026).

Sample : all catalogue LAEs (2.9 < z < 6.7) of the MUSE HUDF DR2 catalogue (Bacon et al. 2023), 8.95 arcmin2.
Left   : continuum magnitude next to Lya: F775W (i-like) for z < 4.6, F850LP (z-like) above.
Right  : line magnitude = AB magnitude of the Lya flux spread over a DL = 100 A filter,
         m = -2.5 log10( F lambda^2 / (c DL) ) - 48.6
WST    : each LAE is weighted by C(F, exposure), the S/N > 6 completeness of the injections (inject.py): a mix
         w*point-like + (1-w)*halo, with w set for each exposure to reproduce the direct searches in UDF-10 (mask_test.py). Run: python density_mmax.py
"""
import glob
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.table import Table
from scipy.optimize import curve_fit
from scipy.special import erf
import analyse as an

P, DATA = an.P, an.DATA; AREA = 8.9524/3600; DL = 100.          # deg2, A
m = Table.read(DATA+'catalog/dr2_main_09.fits')
col = lambda c: np.array(m[c], float)
z, F = col('Z'), col('LYALPHA_EMI_FLUX')
g = (z > 2.9) & (z < 6.7) & np.isfinite(F) & (F > 0) & (F < 1e10)
ID, z, F = np.array(m['ID'])[g], z[g], F[g]
cont = np.where(z < 4.6, col('MAG_F775W')[g], col('MAG_F850LP')[g]); cont[~((cont > 10) & (cont < 40))] = np.inf
lam = 1215.67*(1+z); line = -2.5*np.log10(F*1e-20*lam**2/(2.99792e18*DL)) - 48.6


def completeness(h):
    """S/N > 6 completeness against log10 flux: mean of two error functions (point-like, halo)."""
    fs = glob.glob(P+f'outputs/inject_{h}h_s*.npz'); D = {k: np.concatenate([np.load(f)[k] for f in fs]) for k in ('typ', 'flux', 'sn')}
    fun = lambda x, a, s: 0.5*(1+erf((x-a)/s)); par = []
    for t in (0, 1):
        q = D['typ'] == t; par.append(curve_fit(fun, np.log10(D['flux'][q]), (D['sn'][q] > 6)*1., p0=[np.median(np.log10(D['flux'][q])), .2])[0])
    return lambda f: [fun(np.log10(f), *p) for p in par]


C = {h: completeness(h) for h in ('0.25', '1', '4')}
# check on UDF-10 against the direct searches
t = an.truth(); dp = np.load(P+'outputs/peaks_deep.npz'); ok = an.mask_ok(dp)
u = t[(t['line'] == 'LYALPHA') & ok[np.round(t['y']).astype(int), np.round(t['x']).astype(int)] & (t['lam'] > 4760)]
MIX = {}
for h, n in (('0.25', 10.8), ('1', 39.2), ('4', 105.8)):
    a, b = C[h](np.array(u['flux'])); MIX[h] = float(np.clip((n-b.sum())/(a.sum()-b.sum()), 0, 1)); print(f'w = {MIX[h]:.2f}', f'UDF-10 check {h}h: predicted point {a.sum():.1f}, halo {b.sum():.1f}, mean {(a+b).sum()/2:.1f} ; measured {n}')
W = {h: MIX[h]*C[h](F)[0] + (1-MIX[h])*C[h](F)[1] for h in C}


def cumul(mag, w, grid):
    k = mag[:, None] < grid
    return (w[:, None]*k).sum(0)/AREA, np.sqrt((w[:, None]**2*k).sum(0))/AREA


INK, SEC, GRID = '#191919', '#666666', '#e7e7e7'
plt.rcParams.update({'font.size': 11, 'text.color': INK, 'axes.labelcolor': INK, 'xtick.color': SEC, 'ytick.color': SEC, 'axes.edgecolor': SEC})
fig, ax = plt.subplots(1, 2, figsize=(12, 5), sharey=True)
sets = [(None, '#9c9c9c', 'all MUSE LAEs')] + [(h, c, f'WST IFS, {n}') for h, c, n in (('4', '#0f4482', '4 h'), ('1', '#257de0', '1 h'), ('0.25', '#7fb2f0', '15 min'))]
for a, mag, gr in ((ax[0], cont, np.arange(24.3, 30.01, .1)), (ax[1], line, np.arange(24, 30.01, .1))):
    for h, c, n in sets:
        y, e = cumul(mag, np.ones(len(F)) if h is None else W[h], gr); k = y > 1/AREA
        a.plot(gr[k], y[k], color=c, lw=2, label=n); a.fill_between(gr[k], (y-e)[k], (y+e)[k], color=c, alpha=.2, lw=0)
        print('cont' if a is ax[0] else 'line', n, {float(q): int(round(cumul(mag, np.ones(len(F)) if h is None else W[h], np.array([q]))[0][0])) for q in (25.5, 26, 27, 28, 29, 30)})
    a.axhline(30000/3.1, color=SEC, ls=':', lw=1.5); a.text(gr[-1], 30000/3.1*1.08, 'WST fibre density', ha='right', color=SEC, fontsize=9)
    a.set(yscale='log', ylim=(200, 1e6), xlabel=r'$m_{\rm max}$'); a.grid(color=GRID, lw=.8); a.set_axisbelow(True); a.spines[['top', 'right']].set_visible(False)
TS = P+'../target_selection/photom_redshift_distribution/COSMOS_LBG_'   # read only
for t_, c, b in (('LBGu', '#b000b0', 'r'), ('LBGg', '#008000', 'i'), ('LBGr', '#e00000', 'z')):
    f = np.load(TS+{'LBGu': 'udropout_highz', 'LBGg': 'gdropout', 'LBGr': 'rdropout'}[t_]+'.npz')
    n = np.cumsum((f['object_count']/f['surface_deg2']).sum(0)); q = (f['mag_center'] > 24.2) & (f['mag_center'] <= 25.8)
    print(t_, f['mag_center'][q][-1], int(n[q][-1]))
    ax[0].plot(f['mag_center'][q], n[q], '--', color=c, lw=2, label=f'{t_} ({b}-band, WST paper)')
ax[0].set_xlim(24.2, 30); ax[0].set_ylabel(r'Density ($<m_{\rm max}$) [deg$^{-2}$]')
ax[0].set_title('Continuum magnitude (i or z band)', loc='left'); ax[1].set_title(r'Ly$\alpha$ line magnitude (100 Å filter)', loc='left'); ax[1].set_xlim(24, 30)
ax[0].legend(frameon=False, fontsize=9, loc='upper left')
fig.tight_layout(); fig.savefig(P+'outputs/lae_density_mmax.png', dpi=170); fig.savefig(P+'outputs/lae_density_mmax.pdf')
print('total', {h: int(W[h].sum()/AREA) for h in W}, len(F)/AREA, 'no continuum mag', np.isinf(cont).sum())
print('m_line at F=1e-17, z=3,4.5,6:', [round(-2.5*np.log10(1e-17*(1215.67*(1+q))**2/(2.99792e18*DL))-48.6, 2) for q in (3, 4.5, 6)])
