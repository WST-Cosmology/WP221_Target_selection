"""Real catalogue LAEs recovered per WST exposure (mean over 5 noise seeds), purity, and shifts against the deep search."""
import glob
from analyse import *
t=truth(); deep=np.load(P+'outputs/peaks_deep.npz'); ok=mask_ok(deep); w=deep['wave']
t=t[ok[np.round(t['y']).astype(int),np.round(t['x']).astype(int)]&(t['lam']>w[0]+10)]; lae=t[t['line']=='LYALPHA']; area=ok.sum()*0.04/3600
def get(f,thr):
    p=np.load(f); k=ok[p['y'].astype(int),p['x'].astype(int)]&(p['sn']>thr); kn=ok[p['y_neg'].astype(int),p['x_neg'].astype(int)]&(p['sn_neg']>thr)
    return p['x'][k],p['y'][k],w[p['l'][k].astype(int)],p['sn'][k],kn.sum()
X,Y,L,S,_=get(P+'outputs/peaks_deep.npz',5); md=match(X,Y,L,S,lae)
print(f'{len(lae)} LAEs in the cube range, area {area:.2f} arcmin2')
if __name__=='__main__':
  for thr in (5.5,6):
    for h in ('0.25','1','4'):
        n=[];neg=[];un=[];dv=[];fl=[];z=[]
        for f in sorted(glob.glob(P+f'outputs/peaks_{h}h_s*.npz')):
            x,y,l,s,q=get(f,thr); m=match(x,y,l,s,lae); d=m>=0; n.append(d.sum()); neg.append(q)
            kn=np.zeros(len(s),bool)
            for r in t: kn|=(np.hypot(x-r['x'],y-r['y'])<R_XY)&(abs(l/r['lam']-1)*C<DV_MAX)
            un.append((~kn).sum()); b=d&(md>=0); dv+=list((l[m[b]]/L[md[b]]-1)*C); fl+=list(lae['flux'][d]); z+=list(lae['z'][d])
        dv=np.array(dv); print(f'thr {thr} {h}h: LAE {np.mean(n):.1f} (seeds {n}) = {np.mean(n)/area*3600:.0f}/deg2; unknown {np.mean(un):.1f}, negative {np.mean(neg):.1f}; median flux {np.median(fl)/100:.1f}e-18, z range {min(z):.2f}-{max(z):.2f}; dv vs deep scatter {1.4826*np.median(abs(dv-np.median(dv))):.0f} km/s, |dv|>200: {np.mean(abs(dv)>200):.2f}')
