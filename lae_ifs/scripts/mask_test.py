"""Effect of the bright-spaxel mask on the number of LAEs recovered in UDF-10 (S/N > 6, mean over seeds)."""
import glob
from analyse import *
dp=np.load(P+'outputs/peaks_deep.npz'); w=dp['wave']; T=truth(); T=T[(T['lam']>4760)]
for frac in (0.10,0.05,0.02,0.0):
    ok=mask_ok(dp,frac) if frac else dp['good']; t=T[ok[np.round(T['y']).astype(int),np.round(T['x']).astype(int)]]; l=t[t['line']=='LYALPHA']; A=ok.sum()*.04/3600
    s=f'mask {frac:.0%} area {A:.2f}: LAE {len(l)}, F>5e-18 {np.sum(l["flux"]>500)} |'
    for h in ('0.25','1','4'):
        n=[];ng=[];un=[]
        for f in glob.glob(P+f'outputs/peaks_{h}h_s*.npz'):
            p=np.load(f); k=ok[p['y'].astype(int),p['x'].astype(int)]&(p['sn']>6); kn=ok[p['y_neg'].astype(int),p['x_neg'].astype(int)]&(p['sn_neg']>6)
            X,Y,L,S=p['x'][k],p['y'][k],w[p['l'][k].astype(int)],p['sn'][k]; n.append((match(X,Y,L,S,l)>=0).sum()); ng.append(kn.sum())
        s+=f' {h}h: {np.mean(n):.1f} LAE = {np.mean(n)/A*3600:.0f}/deg2, neg {np.mean(ng):.1f};'
    print(s)
m=Table.read(DATA+'catalog/dr2_main_09.fits'); mf={int(i):float(f) for i,f in zip(m['ID'],m['LYALPHA_EMI_FLUX'])}; l=T[T['line']=='LYALPHA']; r=np.array([mf[int(i)] for i in l['ID']])/np.array(l['flux']); print('main/lines flux ratio pct',np.percentile(r,[5,50,95]))
