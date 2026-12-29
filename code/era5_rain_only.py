"""Main experiment with ERA5 as reference when all users work with climatological ET0, so that only the rain information differs."""
from paths import *
import sys
import numpy as np,pandas as pd,json,gc; from engine import simulate as sim,eto,ra
D=DATA+''; C=np.load(D+'cells.npz'); S=np.load(D+'static.npz'); W=np.load(D+'wt.npz')['W']; N=len(C['iy']); lat=C['lat']
T=pd.date_range('2025-03-01','2026-12-08'); nT=len(T); mon=((T.year-2025)*12+T.month-4).values.copy(); mon[(T<'2025-04-01')|(T>'2026-11-30')]=-1; NS=20; s2m=[(3+i)%12 for i in range(NS)]; cnt=np.bincount(s2m,minlength=12)
z=np.maximum(S['geopotential_at_surface'][C['iy'],C['ix']]/9.80665,0); et=np.zeros((nT,N),'f4'); p=np.zeros((nT,N),'f4')
for i,d in enumerate(T): x=np.load(D+f'era5/{d:%Y%m%d}.npy'); p[i]=np.maximum(x[7],0); et[i]=eto(x[3],x[4],x[5],x[6],x[0],ra(lat,d.dayofyear),z,x[1],x[2])
mm=lambda f:np.load(D+f'm_{f}.npy',mmap_mode='r'); CE=np.array(mm('CE')); PE=mm('PE')
wm=W.sum((0,1)); a=b=c_=0.
for i in np.flatnonzero(mon>=0): w=wm[T.month[i]-1]; a+=(et[i]*w).sum(); b+=(CE[i,0]*w).sum(); c_+=(np.asarray(PE[i,0])*w).sum()
print('ET0 ratio: ERA5 truth / climatology(GEOS) %.3f ; GEOS truth / climatology %.3f'%(a/b,c_/b))
lon=C['lon']; b10=(np.floor(lat/10)*1000+np.floor(lon/10)).astype(int); _,ib_=np.unique(b10,return_inverse=True); nb=ib_.max()+1; r_=np.random.default_rng(11); TB=np.stack([np.ones(NS)]+[np.bincount(r_.integers(0,NS,NS),minlength=NS) for _ in range(1000)]); SB=np.stack([np.ones(nb)]+[np.bincount(r_.integers(0,nb,nb),minlength=nb) for _ in range(1000)]); tb=lambda B:np.einsum('bs,sk,bk->b',TB,B,SB); q=lambda z:[float(z[0]),*map(float,np.percentile(z[1:],[2.5,97.5]))]; O=dict(et0_ratio=float(a/b))
cr=np.load(D+'clim_rain.npy'); CR=np.stack([cr[(T+pd.Timedelta(days=k)).dayofyear.values-1] for k in range(8)],1).astype('f4')
def go(E,P,u):
    t=0.; B_=np.zeros((NS,nb))
    for ia,k in enumerate((.6,.85,1.1)):
        for ib,r in enumerate((20.,40.,60.,90.,130.,180.)):
            o=sim(E,P,et,p,mon,np.full(N,r),k,3,5,1.,5.,.5,NS,u,0.); x=o[:,0]+o[:,2]; 
            for s in range(NS): B_[s]+=np.bincount(ib_,x[s]*W[ia,ib,s2m[s]]/cnt[s2m[s]],minlength=nb)
    return tb(B_)
b0=go(CE,CE,False); av=go(CE,CR,True); O['Average rain']=q(100*(1-av/b0)); del CR; gc.collect()
for m,n in (('aifs-single','AIFS'),('ifs','IFS')): Q=np.array(mm(m+'_P')); v=go(CE,Q,True); O[n]=q(100*(1-v/b0)); O[n+'-avg']=q(100*(av-v)/b0); print(n,O,flush=True); del Q; gc.collect()
json.dump(O,open(OUT+'era5_rain_only.json','w'),indent=1)
