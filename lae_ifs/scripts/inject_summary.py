"""Summary of the injection runs: completeness, wavelength accuracy, line identification."""
import os, sys, glob, numpy as np
P=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/outputs/'
for h in sys.argv[1:]:
    fs=sorted(glob.glob(P+f'inject_{h}h_s*.npz')); D={k:np.concatenate([np.load(f)[k] for f in fs]) for k in np.load(fs[0]).files}
    e=np.logspace(np.log10(D['flux'].min()),np.log10(D['flux'].max()*1.001),9); print('==',h,'h',len(fs),'runs; flux edges 1e-18',(e/100).round(2))
    for t,n in enumerate(('LAE point','LAE halo','[OII]')):
        q=D['typ']==t; det=D['sn']>6
        print(f'{n:10s} C(SN>6)',[f"{det[q&(D['flux']>=a)&(D['flux']<b)].mean():.2f}" for a,b in zip(e[:-1],e[1:])])
        for a,b in ((6,8),(8,12),(12,1e9)):
            s=q&(D['sn']>a)&(D['sn']<=b); dv=D['dv'][s]
            if s.sum()>2: print(f"   S/N {a}-{b}: n={s.sum()}, dv median {np.median(dv):.0f} scatter {1.4826*np.median(abs(dv-np.median(dv))):.0f} km/s, called [OII]: {np.mean(D['dchi2'][s]>0):.2f}, dchi2>4: {np.mean(D['dchi2'][s]>4):.2f}")
