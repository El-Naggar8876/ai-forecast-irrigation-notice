"""Does smoothing explain the lead of AIFS? IFS rain averaged over 3 x 3 cells, on every third cell that has all eight neighbours in the study area."""
from paths import *
import sys,os
import numpy as np,pandas as pd,time; from engine import simulate
D=DATA+''; C=np.load(D+'cells.npz'); iy,ix=C['iy'].astype(int),C['ix'].astype(int); N=len(iy); W=np.load(D+'wt.npz')['W']
g=-np.ones((721,1440),int); g[iy,ix]=np.arange(N); nb=np.stack([g[np.clip(iy+a,0,720),(ix+b)%1440] for a in(-1,0,1) for b in(-1,0,1)]); sel=np.flatnonzero((nb>=0).all(0))[::3]; print(len(sel))
T=pd.date_range('2025-03-01','2026-12-08'); nT=len(T); m=((T.year-2025)*12+T.month-4).values.copy(); m[(T<'2025-04-01')|(T>'2026-11-30')]=-1; NS=20; s2m=[(3+i)%12 for i in range(NS)]; cnt=np.bincount(s2m,minlength=12)
i0=(pd.Timestamp('2025-03-01')-pd.Timestamp('2018-01-01')).days; et=np.load(D+'ret.npy',mmap_mode='r')[i0:i0+nT][:,sel].astype('f4'); p=np.stack([np.nan_to_num(np.load(D+'pcp/'+d.strftime('%Y-%m-%d')+'.npy')[sel]) for d in T]).astype('f4')
mm=lambda f:np.load(D+f'm_{f}.npy',mmap_mode='r'); 
def take(M): return np.stack([M[i][:,sel] for i in range(nT)]).astype('f4')
def take3(M): return np.stack([M[i][:,nb[:,sel]].mean(1) for i in range(nT)]).astype('f4')
def go(E,P,L,u=True):
    t=0.
    for a,k in enumerate((.6,.85,1.1)):
        for b,r in enumerate((20.,40.,60.,90.,130.,180.)):
            o=simulate(E,P,et,p,m,np.full(len(sel),r),k,L,5,1.,5.,.5,NS,u); x=o[:,0]+o[:,2]
            t+=sum((x[s]*W[a,b,s2m[s]][sel]).sum()/cnt[s2m[s]] for s in range(NS))
    return t*1e-8
t0=time.time(); CE=take(mm('CE')); b0=go(CE,CE,0,False); b3=go(CE,CE,3,False); print('no fc',b0,b3,time.time()-t0,flush=True); del CE
IE=take(mm('ifs_E')); IP=take(mm('ifs_P')); IS=take3(mm('ifs_P'))
for n,P in (('IFS',IP),('IFS 3x3',IS)): x=go(IE,P,3); print(n,round(x,2),'saving %.2f'%(100*(1-x/b3)),'vs on demand %.2f'%(100*(x/b0-1)),time.time()-t0,flush=True)
del IE,IP,IS
A=take(mm('aifs-single_E')),take(mm('aifs-single_P')); x=go(*A,3); print('AIFS',round(x,2),'saving %.2f'%(100*(1-x/b3)),'vs on demand %.2f'%(100*(x/b0-1)),time.time()-t0,flush=True)
