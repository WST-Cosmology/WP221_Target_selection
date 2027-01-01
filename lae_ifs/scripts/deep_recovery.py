"""Which catalogue LAEs does the blind search miss at full depth (UDF-10), and recovery of the WST cubes relative to the deep search."""
import glob
from analyse import *
dp=np.load(P+'outputs/peaks_deep.npz'); w=dp['wave']; ok=mask_ok(dp); t=truth()
l=t[(t['line']=='LYALPHA')&(t['lam']>4760)]; l=l[ok[np.round(l['y']).astype(int),np.round(l['x']).astype(int)]]
m=Table.read(DATA+'catalog/dr2_main_09.fits'); ix={int(i):k for k,i in enumerate(m['ID'])}; r=m[[ix[int(i)] for i in l['ID']]]
ds=np.char.strip(np.array(r['DATASET']).astype(str)); fr=np.char.strip(np.array(r['FROM']).astype(str)); zc=np.array(l['zconf']); F=np.array(l['flux'])/100
def rec(f,thr=6):
    p=np.load(f); k=ok[p['y'].astype(int),p['x'].astype(int)]&(p['sn']>thr); return match(p['x'][k],p['y'][k],w[p['l'][k].astype(int)],p['sn'][k],l)>=0
d=rec(P+'outputs/peaks_deep.npz'); print(f'deep: {d.sum()}/{len(l)}; S/N>5: {rec(P+"outputs/peaks_deep.npz",5).sum()}')
for n,a in (('dataset',ds),('found by',fr),('zconf',zc)): print(n,{str(v):f'{d[a==v].sum()}/{(a==v).sum()}' for v in np.unique(a)})
e=[0,.5,1,2,3,5,1e9]; B=[(F>=a)&(F<b) for a,b in zip(e[:-1],e[1:])]
print('flux edges',e); print('deep',[f'{d[b].sum()}/{b.sum()}' for b in B]); print('median flux found/missed',np.median(F[d]),np.median(F[~d]))
print('missed with F>2:',[(int(i),float(round(f,1)),str(a),str(b),int(c)) for i,f,a,b,c in zip(l['ID'][~d&(F>2)],F[~d&(F>2)],ds[~d&(F>2)],fr[~d&(F>2)],zc[~d&(F>2)])])
for h in ('0.25','1','4'):
    R=[rec(f) for f in sorted(glob.glob(P+f'outputs/peaks_{h}h_s*.npz'))]
    print(h,'h: vs catalogue',round(np.mean([x.sum() for x in R])/len(l),3),'vs deep',round(np.mean([(x&d).sum() for x in R])/d.sum(),3),'found but not in deep',np.mean([(x&~d).sum() for x in R]),
      'by flux vs deep',[round(float(np.mean([(x&d&b).sum() for x in R])/max((d&b).sum(),1)),2) for b in B])
