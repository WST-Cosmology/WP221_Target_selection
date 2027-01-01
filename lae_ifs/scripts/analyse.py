"""
Compare the blind-search peaks with the published MUSE HUDF DR2 catalogue (truth).
Run: python analyse.py deep 1h_s1 ...   Prints purity, completeness and Lya wavelength shifts.
"""
import os
import sys
import numpy as np
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS

P = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + '/'          # lae_ifs/
DATA = os.path.join(os.environ.get('MUSE_UDF_DATA', P+'data'), '')       # MUSE data, not in the repository
R_XY, DV_MAX = 4.0, 500.      # pix (0.8"), km/s
C = 2.99792e5


def truth():
    """Catalogue LAEs and all emission lines in the UDF-10 footprint; pixel positions, observed wavelengths."""
    with open(DATA+'cube/DATACUBE_UDF-10.fits', 'rb') as f:
        fits.Header.fromfile(f); h = fits.Header.fromfile(f)
    w = WCS(h).celestial
    m = Table.read(DATA+'catalog/dr2_main_09.fits'); l = Table.read(DATA+'catalog/dr2_lines_09.fits')
    x, y = w.all_world2pix(m['RA'], m['DEC'], 0)
    pos = {int(i): (a, b, int(c), float(z), str(d).strip()) for i, a, b, c, z, d in zip(m['ID'], x, y, m['ZCONF'], m['Z'], m['DATASET'])
           if 3 < a < h['NAXIS1']-4 and 3 < b < h['NAXIS2']-4}
    lines = []
    for r in l[np.isin(l['ID'], list(pos))]:
        i = int(r['ID']); name = r['LINE'].decode() if isinstance(r['LINE'], bytes) else str(r['LINE'])
        ds = r['DATASET'].decode() if isinstance(r['DATASET'], bytes) else str(r['DATASET'])
        if ds.strip() != pos[i][4] or not (np.isfinite(r['FLUX']) and 0 < r['FLUX'] < 1e10 and r['SNR'] > 2 and r['SNR'] < 1e10):
            continue
        lam = r['PEAK_OBS'] if name.strip() == 'LYALPHA' and 4000 < r['PEAK_OBS'] < 1e4 else r['LBDA_OBS']
        lines.append((i, *pos[i][:4], name.strip(), float(lam), float(r['FLUX']), float(r['SNR'])))
    t = Table(rows=lines, names=['ID', 'x', 'y', 'zconf', 'z', 'line', 'lam', 'flux', 'snr'])
    # LAEs fitted with a double-peaked profile have no LYALPHA row: take the total flux and redshift of the main table
    have = set(t['ID'][t['line'] == 'LYALPHA'])
    for r in m[np.isin(m['ID'], list(pos))]:
        i, F, S, z = int(r['ID']), float(r['LYALPHA_EMI_FLUX']), float(r['LYALPHA_EMI_SNR']), float(r['Z'])
        if i not in have and 2.8 < z < 6.8 and 0 < F < 1e10 and 2 < S < 1e10:
            vac = 1215.67*(1+z); air = vac/(1+2.735182e-4+131.4182/vac**2+2.76249e8/vac**4)
            t.add_row((i, *pos[i][:4], 'LYALPHA', air, F, S))
    t.sort('snr'); t.reverse()
    _, k = np.unique([f'{a}_{b}' for a, b in zip(t['ID'], t['line'])], return_index=True)
    return t[np.sort(k)]


def mask_ok(peakfile, frac=0.02):
    """Spaxels kept: good exposure and not among the `frac` brightest in the deep continuum image.
    Keep frac small: 10% removes many bright LAEs, which have a bright continuum (see mask_test.py)."""
    im = peakfile['continuum']; g = peakfile['good']
    return g & (im < np.quantile(im[g], 1-frac))


def match(px, py, plam, psn, t):
    """Index of the highest-S/N peak matching each line of t, or -1."""
    out = np.full(len(t), -1)
    for i, r in enumerate(t):
        k = np.nonzero((np.hypot(px-r['x'], py-r['y']) < R_XY) & (np.abs(plam/r['lam']-1)*C < DV_MAX))[0]
        if len(k): out[i] = k[np.argmax(psn[k])]
    return out


if __name__ == '__main__':
    t = truth(); deep = np.load(P+'outputs/peaks_deep.npz'); ok = mask_ok(deep)
    t = t[ok[np.round(t['y']).astype(int), np.round(t['x']).astype(int)]]
    lae = t[t['line'] == 'LYALPHA']
    print(f'unmasked area {ok.sum()*0.04/3600:.2f} arcmin2 ; {len(lae)} catalogue LAEs')
    for tag in sys.argv[1:]:
        p = np.load(P+f'outputs/peaks_{tag}.npz'); wave = p['wave']
        k = ok[p['y'].astype(int), p['x'].astype(int)]; kn = ok[p['y_neg'].astype(int), p['x_neg'].astype(int)]
        x, y, lam, sn = p['x'][k], p['y'][k], wave[p['l'][k].astype(int)], p['sn'][k]; snn = p['sn_neg'][kn]
        print('==', tag)
        for thr in (4.5, 5, 5.5, 6, 7):
            s = sn > thr; X, Y, L, S = x[s], y[s], lam[s], sn[s]
            m = match(X, Y, L, S, lae); allm = match(X, Y, L, S, t)
            known = np.zeros(len(S), bool)
            for r in t: known |= (np.hypot(X-r['x'], Y-r['y']) < R_XY) & (np.abs(L/r['lam']-1)*C < DV_MAX)
            nn = (snn > thr).sum(); d = m >= 0; dv = (L[m[d]]/lae['lam'][d]-1)*C
            c = [f"{d[(lae['flux']>=a)&(lae['flux']<b)].mean():.2f}" for a, b in ((0, 50), (50, 100), (100, 200), (200, 400), (400, 1e9))]
            print(f'thr {thr}: peaks {len(S):5d}, known lines {known.sum():4d}, unknown {(~known).sum():5d}, negative {nn:5d} | LAE {d.sum():3d}/{len(lae)}'
                  f' by flux {c} | dv median {np.median(dv):.0f}, scatter {1.4826*np.median(abs(dv-np.median(dv))):.0f} km/s')
