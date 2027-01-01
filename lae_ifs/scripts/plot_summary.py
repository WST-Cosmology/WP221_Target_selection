"""Figure: LAE completeness and line identification against exposure, from injections in MUSE UDF-10 degraded to WST."""
import os, glob, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
P=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/outputs/'
INK,SEC,GRID='#191919','#666666','#e7e7e7'
plt.rcParams.update({'font.size':10,'text.color':INK,'axes.labelcolor':SEC,'xtick.color':SEC,'ytick.color':SEC,'axes.edgecolor':GRID})
def load(h):
    fs=sorted(glob.glob(P+f'inject_{h}h_s*.npz')); return {k:np.concatenate([np.load(f)[k] for f in fs]) for k in np.load(fs[0]).files}
fig,(a,b)=plt.subplots(1,2,figsize=(10,4.2))
for h,c,n in (('4','#0f4482','4 h'),('1','#257de0','1 h'),('0.25','#7fb2f0','15 min')):
    d=load(h); lf=np.log10(d['flux']/100); g=np.linspace(lf.min()+.1,lf.max()-.1,40)
    for ty,ls in ((1,'-'),(0,'--')):
        q=d['typ']==ty; det=(d['sn']>6)[q]; x=lf[q]
        w=np.exp(-0.5*((g[:,None]-x)/0.07)**2); y=(w*det).sum(1)/w.sum(1)
        a.plot(10**g,y,ls,color=c,lw=2,label=n if ty==1 else None)
        if ty==1: print(n,'halo 50% flux',10**np.interp(.5,y,g))
        else: print(n,'point 50% flux',10**np.interp(.5,y,g))
a.plot([],[],'-',color=SEC,label='with halo'); a.plot([],[],'--',color=SEC,label='point-like')
a.set(xscale='log',xlabel=r'Ly$\alpha$ flux [$10^{-18}$ erg s$^{-1}$ cm$^{-2}$]',ylabel='Completeness (S/N > 6)',ylim=(0,1.03))
a.set_title('Blind detection of simulated LAEs',loc='left',color=INK); a.legend(frameon=False,fontsize=9,loc='lower right')
al={k:np.concatenate([load(h)[k] for h in ('0.25','1','4')]) for k in ('typ','sn','dchi2')}
e=[6,7,8.5,11,15,25,60]
for ty,c,n,mk in ((0,'#257de0',r'Ly$\alpha$ called [OII]','o'),(2,'#e8702a',r'[OII] called Ly$\alpha$','s')):
    X,Y,E=[],[],[]
    for lo,hi in zip(e[:-1],e[1:]):
        s=(np.isin(al['typ'],(0,1)) if ty==0 else al['typ']==2)&(al['sn']>lo)&(al['sn']<=hi)
        p=np.mean((al['dchi2'][s]>0)==(ty==0)); X.append(np.sqrt(lo*hi)); Y.append(p); m=s.sum(); E.append(np.sqrt(max(p*(1-p),1/m)/m))
    print(n,np.round(Y,2)); b.errorbar(X,Y,E,color=c,marker=mk,ms=7,lw=2,elinewidth=1,label=n)
b.set(xscale='log',xlabel='Line S/N in the search',ylabel='Fraction misidentified',ylim=(0,.5)); b.set_xticks([6,10,20,40]); b.set_xticklabels([6,10,20,40]); b.minorticks_off()
b.set_title('Line shape only, all exposures',loc='left',color=INK); b.legend(frameon=False,fontsize=9)
for x in (a,b):
    x.grid(color=GRID,lw=.8); x.set_axisbelow(True); x.spines[['top','right']].set_visible(False)
fig.tight_layout(); fig.savefig(P+'lae_summary.png',dpi=170); fig.savefig(P+'lae_summary.pdf')
