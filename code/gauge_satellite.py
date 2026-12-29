"""The gauge experiment with the satellite rain of the cell instead of gauge rain: same stations, soils and crop coefficient."""
from paths import *
import sys,json
import numpy as np,pandas as pd,pickle; from engine import simulate as sim
D=DATA+''; G=pickle.load(open(D+'gauge3.pkl','rb')); d=G['d']; v=G['valid'].T; M=G['M']; c=d.cell.values; NS=20
T=pd.date_range('2025-03-01','2026-12-08'); nT=len(T); mon=((T.year-2025)*12+T.month-4).values.copy(); mon[(T<'2025-04-01')|(T>'2026-11-30')]=-1
mm=lambda f:np.load(D+f'm_{f}.npy',mmap_mode='r'); uc,inv=np.unique(c,return_inverse=True); pick=lambda f:np.ascontiguousarray(np.array(mm(f)[:,:,uc])[:,:,inv])
i0=(T[0]-pd.Timestamp('2018-01-01')).days; et=np.array(np.load(D+'ret.npy',mmap_mode='r')[i0:i0+nT][:,c]).astype('f4'); p=np.ascontiguousarray(np.array(mm('PP')[:,0,:][:,c])).astype('f4')
cr=np.load(D+'clim_rain.npy')[:,c]; CR=np.ascontiguousarray(np.stack([cr[(T+pd.Timedelta(days=k)).dayofyear.values-1] for k in range(8)],1).astype('f4'))
def run(E,P,L,u): o=np.stack([sim(E,P,et,p,mon,np.full(len(c),r),.85,L,5,1.,5.,.5,NS,u,0.) for r in (40.,90.)]).mean(0); return (o[:,0]+o[:,2])*v
R={}; Ce=pick('CE')
for L in (0,3): R[L,'No forecast']=run(Ce,Ce,L,False); R[L,'Average rain']=run(Ce,CR,L,True)
del CR
for n,t in (('aifs-single','AIFS'),('ifs','IFS')):
    E,Q=pick(n+'_E'),pick(n+'_P')
    for L in (0,3): R[L,t]=run(E,Q,L,True)
E,Q=pick('PE'),pick('PP')
for L in (0,3): R[L,'Perfect']=run(E,Q,L,True)
b2=(np.floor(d.lat/2)*1000+np.floor(d.lon/2)).astype(int).values; _,i2=np.unique(b2,return_inverse=True); w=1/np.bincount(i2)[i2]/v.sum(0)
b10=(np.floor(d.lat/10)*1000+np.floor(d.lon/10)).astype(int).values; u,k=np.unique(b10,return_inverse=True)
def tot(x,B): K=np.stack([np.bincount(k,x[s]*w) for s in range(NS)]); return np.array([t@K@s for s,t in B])
r=np.random.default_rng(1); B=[(np.ones(len(u)),np.ones(NS))]+[(np.bincount(r.integers(0,len(u),len(u)),minlength=len(u)),np.bincount(r.integers(0,NS,NS),minlength=NS)) for _ in range(1000)]
O={}; q=lambda z:[float(z[0]),*map(float,np.percentile(z[1:],[2.5,97.5]))]
for lab,X in (('gauge rain',M),('satellite rain',R)):
    for L in (0,3):
        t={n:tot(X[L,n],B) for n in ('No forecast','Average rain','IFS','AIFS','Perfect')}; O[f'{lab}|{L}']={**{n:q(100*(1-t[n]/t['No forecast'])) for n in ('Average rain','IFS','AIFS','Perfect')},'AIFS-avg':q(100*(t['Average rain']-t['AIFS'])/t['No forecast']),'AIFS-IFS':q(100*(t['IFS']-t['AIFS'])/t['No forecast'])}; print(lab,L,{a:np.round(b,1) for a,b in O[f'{lab}|{L}'].items()},flush=True)
json.dump(O,open(OUT+'gauge_satellite.json','w'),indent=1)
