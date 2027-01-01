"""
Blind emission-line search in the MUSE UDF-10 cube, at full depth or degraded to a WST exposure.

Method (same principle as LSDCat, Herenz & Wisotzki 2017; this is an independent implementation):
  1. degrade   : d' = d + N(0, v f^2 (R-1)),  v' = v [1 + f^2 (R-1)],  R = T_deep / T_equiv
                 T_equiv = T_WST (D_WST/D_VLT)^2 ; f(lambda) = ratio of the measured to the propagated noise in the
                 *filtered* deep cube, so that the filtered noise scales as sqrt(R) despite correlated voxels.
  2. continuum : running median along wavelength, per spaxel (blocks of 25 layers, then 7 blocks = 219 A)
  3. filter    : S/N = sum(G d/v) / sqrt(sum(G^2/v)), G = 3D Gaussian (0.75" FWHM ; 300 km/s FWHM)
  4. normalise : divide each wavelength layer by the robust scatter (MAD) of its S/N
  5. peaks     : 3D local maxima above THR ; same on the sign-inverted cube, to count false detections
Assumes for WST the throughput, sky, image quality and sampling of the MUSE data.

Run: python blind_search.py deep
     python blind_search.py 0.25 1        (WST hours, random seed)
Output: outputs/peaks_<tag>.npz (x, y [pix, 0-based], l [layer], sn ; and *_neg for the inverted cube)
"""
import sys, os, time
import numpy as np
from concurrent.futures import ThreadPoolExecutor
from astropy.io import fits
from scipy.ndimage import median_filter, gaussian_filter1d, maximum_filter

P = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + '/'          # lae_ifs/
DATA = os.path.join(os.environ.get('MUSE_UDF_DATA', P+'data'), '')       # MUSE data, not in the repository
T_DEEP = 114000.           # s, header EXPTIME
D_WST, D_VLT = 12.0, 8.2   # m
FWHM_XY, FWHM_V = 0.75/0.2, 300.   # pix, km/s
THR = 4.0
NT = 6
pool = ThreadPoolExecutor(NT)


def subtract_continuum(d, nb=25, nm=7):
    """In place running-median subtraction along axis 0; returns the mean continuum image."""
    nl, ny, nx = d.shape
    nbin = nl//nb
    cen = (np.arange(nbin)+0.5)*nb - 0.5
    cen[-1] = 0.5*((nbin-1)*nb + nl-1)
    lay = np.arange(nl)
    i0 = np.clip(np.searchsorted(cen, lay)-1, 0, nbin-2)
    t = np.clip((lay-cen[i0])/(cen[i0+1]-cen[i0]), 0, 1).astype('f4')[:, None]
    img = np.zeros((ny, nx), 'f4')

    def row(y):
        s = d[:, y, :]
        c = np.stack([np.median(s[i*nb:(i+1)*nb if i < nbin-1 else nl], axis=0) for i in range(nbin)])
        c = median_filter(c, size=(nm, 1), mode='nearest')
        img[y] = c.mean(0)
        d[:, y, :] = s - (c[i0]*(1-t) + c[i0+1]*t)
    list(pool.map(row, range(ny)))
    return img


def matched_filter(d, iv, wave, block=150, pad=16):
    """S/N cube (not normalised). d: continuum subtracted, iv: inverse variance (0 = bad)."""
    out = np.empty_like(d)
    sxy = FWHM_XY/2.3548
    nl = d.shape[0]

    def one(a):
        b = min(a+block, nl); lo, hi = max(0, a-pad), min(nl, b+pad)
        sl = FWHM_V/2.99792e5*wave[(a+b)//2]/1.25/2.3548
        n, w = d[lo:hi]*iv[lo:hi], iv[lo:hi].copy()
        for ax, s in ((0, sl), (1, sxy), (2, sxy)):
            n = gaussian_filter1d(n, s, axis=ax, mode='constant', truncate=4)
            w = gaussian_filter1d(w, s/np.sqrt(2), axis=ax, mode='constant', truncate=4)
            w /= 2*np.sqrt(np.pi)*s        # G^2 = Gaussian(s/sqrt2) / (2 sqrt(pi) s)
        out[a:b] = (n/np.sqrt(np.maximum(w, 1e-30)))[a-lo:b-lo]
    list(pool.map(one, range(0, nl, block)))
    return out


def layer_scatter(sn, good):
    def one(i):
        v = sn[i][good]; m = np.median(v)
        return 1.4826*np.median(np.abs(v-m))
    return np.array(list(pool.map(one, range(sn.shape[0]))))


def peaks(sn, good, thr=THR, block=300, pad=4):
    nl = sn.shape[0]

    def one(a):
        b = min(a+block, nl); lo, hi = max(0, a-pad), min(nl, b+pad)
        s = sn[lo:hi]
        k = (s > thr) & (s == maximum_filter(s, size=(7, 5, 5))) & good
        l, y, x = np.nonzero(k); v = s[k]; l = l+lo
        q = (l >= a) & (l < b)
        return np.stack([x[q], y[q], l[q], v[q]])
    return np.concatenate(list(pool.map(one, range(0, nl, block))), axis=1)


def load():
    with fits.open(DATA+'cube/DATACUBE_UDF-10.fits', memmap=True) as h:
        d = h['DATA'].data.astype('f4'); v = h['STAT'].data.astype('f4')
        hd = h['DATA'].header
        wave = hd['CRVAL3'] + (np.arange(hd['NAXIS3'])+1-hd['CRPIX3'])*hd['CD3_3']
    bad = ~np.isfinite(d) | ~np.isfinite(v) | (v <= 0)
    d[bad] = 0; v[bad] = np.inf
    good = bad.mean(0) < 0.2
    return d, v, wave, good


if __name__ == '__main__':
    t0 = time.time()
    tag = 'deep' if sys.argv[1] == 'deep' else f'{float(sys.argv[1]):g}h_s{int(sys.argv[2])}'
    d, v, wave, good = load()
    if tag != 'deep':
        R = T_DEEP/(float(sys.argv[1])*3600*(D_WST/D_VLT)**2)
        f = np.load(P+'outputs/peaks_deep.npz')['f']
        ss = np.random.SeedSequence(int(sys.argv[2])).spawn(len(wave))

        def noisy(i):
            v2 = v[i]*f[i]**2*(R-1)
            n = np.random.default_rng(ss[i]).standard_normal(v[i].shape, dtype='f4')
            d[i] += np.where(np.isfinite(v2), n*np.sqrt(np.where(np.isfinite(v2), v2, 0)), 0)
            v[i] *= 1+f[i]**2*(R-1)
        list(pool.map(noisy, range(len(wave))))
        print(f'R = {R:.1f}, noise x {np.sqrt(R):.2f}')
    img = subtract_continuum(d)
    sn = matched_filter(d, 1/v, wave)
    fl = layer_scatter(sn, good)
    print('noise ratio f percentiles', np.percentile(fl, [5, 50, 95]).round(2))
    sn /= np.maximum(fl, 1e-6)[:, None, None]
    pos = peaks(sn, good); neg = peaks(-sn, good)
    np.savez_compressed(P+f'outputs/peaks_{tag}.npz', x=pos[0], y=pos[1], l=pos[2], sn=pos[3], x_neg=neg[0], y_neg=neg[1],
                        l_neg=neg[2], sn_neg=neg[3], f=fl, wave=wave, good=good, continuum=img)
    print(tag, 'peaks >4,5,6,7:', [(int((pos[3] > t).sum()), int((neg[3] > t).sum())) for t in (4, 5, 6, 7)],
          f'{time.time()-t0:.0f}s')
