"""Shared set-up: study cells, soil and crop classes, reference data and the step from simulations to km3 per month."""
from paths import *
import sys; from engine import *; import pandas as pd
D=DATA+''; C=np.load(D+'cells.npz'); S=np.load(D+'static.npz'); N=len(C['iy']); lat,lon=C['lat'],C['lon']
# FAO-56 Table 22: effective root depth (m, lower bound) and depletion fraction p, by MIRCA2000 class
ZR=np.array([1.0,1.0,np.nan,1.0,1.0,1.0,1.0,.6,.8,.4,.5,1.2,.7,.7,1.0,.5,.6,1.1,1.5,1.0,1.0,.7,.9,1.0,1.0,.4])
PF=np.array([.55,.55,np.nan,.55,.55,.55,.55,.5,.45,.35,.35,.65,.55,.65,.6,.5,.5,.5,.5,.4,.65,.3,.4,.5,.55,.4])
CROPS=['Wheat','Maize','Rice','Barley','Rye','Millet','Sorghum','Soybean','Sunflower','Potato','Cassava','Sugar cane','Sugar beet','Oil palm','Rapeseed','Groundnut','Pulses','Citrus','Date palm','Grape','Cotton','Cocoa','Coffee','Other perennial','Fodder grass','Other annual']
AW={0:195,1:185,2:196,3:250,4:169,5:206,6:396,7:396}      # mm per m, HTESSEL field capacity minus wilting point
st=np.round(S['soil_type'][C['iy'],C['ix']]).astype(int); AWC=np.array([AW[min(max(s,0),7)] for s in st],float)
RAW=np.array([20.,40.,60.,90.,130.,180.]); KCL=np.array([.6,.85,1.1])
# season-mean Kc (stage-length weighted FAO-56 Table 11/12 values)
KCS=np.array([.80,.80,np.nan,.80,.80,.75,.75,.80,.80,.85,.75,1.05,.90,.95,.80,.80,.80,.65,.95,.60,.80,1.05,1.00,.80,.95,.85])
def weights():
    import grid
    f=D+'wt.npz'
    import os
    if os.path.exists(f): z=np.load(f); return z['W'],z['s']
    _,h0=grid.aei('G_AEI_2000.ASC'); h0=h0[C['iy'],C['ix']]; s=np.where(h0>0,np.clip(C['aei_ha']/np.maximum(h0,1e-6),0,3),1.0)
    W=np.zeros((len(KCL),len(RAW),12,N),np.float32)
    for c in range(26):
        if c==2: continue
        r=np.clip(ZR[c]*PF[c]*AWC,RAW[0],RAW[-1]); k=np.clip(np.searchsorted(RAW,r,side='right')-1,0,len(RAW)-2); w=(r-RAW[k])/(RAW[k+1]-RAW[k]); j=min(np.searchsorted(KCL,KCS[c],side='right')-1,len(KCL)-2); u=(KCS[c]-KCL[j])/(KCL[j+1]-KCL[j])
        for m in range(12):
            a=C['crop'][c,m]*s
            for jj,uu in ((j,1-u),(j+1,u)): np.add.at(W[jj][:,m],(k,np.arange(N)),a*(1-w)*uu); np.add.at(W[jj][:,m],(k+1,np.arange(N)),a*w*uu)
    np.savez_compressed(f,W=W,s=s); return W,s
W,scale=weights()
ret=np.load(D+'ret.npy',mmap_mode='r'); RD=pd.date_range('2018-01-01','2026-12-20')
def pcp(days): return np.stack([np.load(D+'pcp/'+d.strftime('%Y-%m-%d')+'.npy') for d in days])
def climET(years=(2018,2019,2021,2023,2024)):
    import os
    f=D+'clim_'+'_'.join(map(str,years))+'.npy'
    if os.path.exists(f): return np.load(f)
    doy=RD.dayofyear.values; a=np.zeros((366,N)); c=np.zeros((366,1))
    for i in np.nonzero(np.isin(RD.year,years))[0]: a[min(doy[i],365)-1]+=ret[i]; c[min(doy[i],365)-1]+=1
    a[365]=a[364]; c[365]=c[364]; a/=c
    k=np.ones(31)/31; e=np.concatenate([a[-15-1:-1],a[:365],a[:15]]); cs=np.cumsum(np.vstack([np.zeros((1,N)),e]),0); s=(cs[31:]-cs[:-31])/31; s=np.vstack([s[:365],s[364:365]]).astype(np.float32); np.save(f,s); return s
def fut(x,K=8):
    T=len(x); o=np.full((T,K,x.shape[1]),np.nan,np.float32)
    for k in range(K): o[:T-k,k]=x[k:]
    return o
def run(E,P,et,p,mon,L=0,H=5,alpha=1.,amin=5.,kf=1.,useP=True,pf=.5,room=0.):
    """returns [KC,RAW,month slots,5,N] mm"""
    nm=int(mon.max())+1
    return np.stack([np.stack([simulate(E,P,et,p,mon,np.full(N,r),k*kf,L,H,alpha,amin,pf,nm,useP,room) for r in RAW]) for k in KCL]).astype(np.float32)
def monthly(o,slot2month,ndays):
    """average over years per calendar month, scaled to full months: [KC,RAW,12,5,N]"""
    dm=np.array([31,28.25,31,30,31,30,31,31,30,31,30,31]); r=np.zeros(o.shape[:2]+(12,)+o.shape[3:],np.float32)
    for m in range(12):
        s=[i for i,x in enumerate(slot2month) if x==m]
        if s: r[:,:,m]=o[:,:,s].sum(2)*dm[m]/max(sum(ndays[i] for i in s),1)
    return r
def vol(r,mask=None):
    """km3 per year for each output (irrigation, percolation, deficit)"""
    w=W if mask is None else W*mask; return np.array([(r[:,:,:,j]*w).sum(dtype=float)*1e-8 for j in range(3)])   # mm*ha*10 m3 *1e-9
def cellvol(r):
    """km3 per cell and calendar month for irrigation, percolation, deficit : [12,3,N]"""
    return np.stack([(r[:,:,:,j]*W).sum((0,1))*1e-8 for j in range(4)],1).astype(np.float32)  # j=3: event-weighted (events*ha*1e-8)
