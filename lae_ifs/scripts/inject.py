"""
Completeness, redshift accuracy and line identification from fake lines injected in the UDF-10 cube before degrading it.

Three types: 0 = LAE point-like ; 1 = LAE with halo (65% of the flux in an exponential halo of 0.6" scale length, values
typical of Leclercq et al. 2017, to be checked) ; 2 = [OII] 3726,3729 doublet (contaminant), point-like.
Line identification: chi2 of a single (a)symmetric line against an [OII] doublet, on the PSF-weighted *degraded* spectrum.
Single realisation per seed. Run: python inject.py <WST hours> <seed> ; output outputs/inject_<tag>.npz
"""
import sys, time
import numpy as np
from blind_search import *

N, HALF = 400, 20       # fakes per run ; half-size of the stamps (pix)
C = 2.99792e5
hours, seed = float(sys.argv[1]), int(sys.argv[2])
rng = np.random.default_rng(1000*seed + int(hours*100))


def lsf(l):             # MUSE UDF-10 line spread function, FWHM in A (Bacon et al. 2017)
    return 5.866e-8*l**2 - 9.187e-4*l + 6.040


def line(wave, l0, fwhm_v, asym, l_obs):
    """Unit-flux asymmetric Gaussian (red wing for asym > 0), convolved with the LSF in quadrature."""
    s = np.hypot(fwhm_v/C*l_obs, lsf(l_obs))/2.3548
    x = wave-l0; y = np.exp(-0.5*(x/(s*(1+asym*np.tanh(x/s))))**2)
    return y/(y.sum()*1.25)


def oii(wave, l0, fwhm_v, ratio):
    """Doublet centred on l0 ; ratio = F(3729)/F(3726)."""
    d = 2.78/3728.8*l0
    return (line(wave, l0-d/2, fwhm_v, 0, l0) + ratio*line(wave, l0+d/2, fwhm_v, 0, l0))/(1+ratio)


def images(l0, x0, y0, halo):
    yy, xx = np.mgrid[-HALF:HALF+1, -HALF:HALF+1]
    fw = (-0.120267*((l0-5000)/4000-0.5) + 0.62094)/0.2; b = 2.8      # FSF of the cube header
    a = fw/(2*np.sqrt(2**(1/b)-1)); r2 = (xx-x0)**2+(yy-y0)**2
    p = (1+r2/a**2)**-b; p /= p.sum()
    if halo:
        from scipy.signal import fftconvolve
        e = np.exp(-np.sqrt(r2)/3.0); e = fftconvolve(e/e.sum(), (1+(xx**2+yy**2)/a**2)**-b, 'same')
        p = 0.35*p + 0.65*e/e.sum()
    return p


if __name__ == '__main__':
    t0 = time.time()
    deep = np.load(P+'outputs/peaks_deep.npz'); f = deep['f']
    im, g = deep['continuum'], deep['good']; ok = g & (im < np.quantile(im[g], 0.9))
    d, v, wave, good = load(); nl, ny, nx = d.shape
    R = T_DEEP/(hours*3600*(D_WST/D_VLT)**2)
    yy, xx = np.nonzero(ok[HALF:ny-HALF, HALF:nx-HALF]); k = rng.integers(len(yy), size=N)
    x, y = xx[k]+HALF, yy[k]+HALF; l0 = rng.uniform(4800, 9300, N); typ = np.arange(N) % 3
    flux = 10**rng.uniform(1.6, 3.4, N)*np.sqrt(R/14.8)           # 1e-20 erg/s/cm2
    fwhm = rng.uniform(150, 400, N); asym = rng.uniform(0, 0.4, N); fo = rng.uniform(60, 200, N); ratio = rng.uniform(0.9, 1.5, N)
    peak = np.zeros(N)
    for i in range(N):
        a = int((l0[i]-wave[0])/1.25); lo, hi = max(0, a-30), min(nl, a+31); w = wave[lo:hi]
        s = oii(w, l0[i], fo[i], ratio[i]) if typ[i] == 2 else line(w, l0[i], fwhm[i], asym[i], l0[i])
        q = d[lo:hi, y[i]-HALF:y[i]+HALF+1, x[i]-HALF:x[i]+HALF+1]
        q += (flux[i]*s[:, None, None]*images(l0[i], 0, 0, typ[i] == 1)).astype('f4')
    ss = np.random.SeedSequence([seed, 77]).spawn(nl)

    def noisy(i):
        v2 = v[i]*f[i]**2*(R-1); fin = np.isfinite(v2)
        d[i] += np.where(fin, np.random.default_rng(ss[i]).standard_normal(v2.shape, dtype='f4')*np.sqrt(np.where(fin, v2, 0)), 0)
        v[i] *= 1+f[i]**2*(R-1)
    list(pool.map(noisy, range(nl)))
    subtract_continuum(d); iv = 1/v
    sn = matched_filter(d, iv, wave); sn /= np.maximum(layer_scatter(sn, good), 1e-6)[:, None, None]
    px, py, pl, ps = peaks(sn, good); lam = wave[pl.astype(int)]
    out = np.zeros((N, 4))                                         # sn, dv [km/s], dchi2 (single - doublet), offset
    for i in range(N):
        m = np.nonzero((np.hypot(px-x[i], py-y[i]) < 4) & (np.abs(lam/l0[i]-1)*C < 500))[0]
        if not len(m): continue
        j = m[np.argmax(ps[m])]; X, Y, L = int(px[j]), int(py[j]), int(pl[j])
        h = 6; sl = np.s_[max(0, L-16):min(nl, L+17), max(0, Y-h):Y+h+1, max(0, X-h):X+h+1]
        yy2, xx2 = np.mgrid[sl[1], sl[2]]
        p = np.exp(-0.5*((xx2-X)**2+(yy2-Y)**2)/(FWHM_XY/2.3548)**2); p /= p.sum()
        w = wave[sl[0]]; den = (p**2*iv[sl]).sum((1, 2)); S = (p*d[sl]*iv[sl]).sum((1, 2))/den; e2 = 1/den

        def best(tpl):
            a = (S*tpl/e2).sum()/(tpl**2/e2).sum()
            return ((S-a*tpl)**2/e2).sum() if a > 0 else np.inf
        cen = lam[j]+np.arange(-6, 6.1, 0.5)
        c1 = [(best(line(w, c, fw, q, c)), c) for c in cen for fw in (100, 200, 300, 450) for q in (0, 0.3)]
        c2 = [best(oii(w, c, fw, q)) for c in cen for fw in (60, 130, 200) for q in (0.9, 1.2, 1.5)]
        c1b = min(c1); out[i] = ps[j], (c1b[1]/l0[i]-1)*C, c1b[0]-min(c2), np.hypot(X-x[i], Y-y[i])
    np.savez(P+f'outputs/inject_{hours:g}h_s{seed}.npz', x=x, y=y, l0=l0, typ=typ, flux=flux, fwhm=fwhm, sn=out[:, 0], dv=out[:, 1],
             dchi2=out[:, 2], off=out[:, 3])
    print(f'{hours:g}h s{seed}: detected >6: {[int(((out[:,0]>6)&(typ==k)).sum()) for k in range(3)]} of {np.bincount(typ)}, {time.time()-t0:.0f}s')
