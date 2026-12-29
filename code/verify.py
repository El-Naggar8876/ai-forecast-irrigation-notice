"""Independent plain-Python re-implementation of the scheduler, compared with the production code on random cells."""
from paths import *
from engine import *; import numpy as np
D=DATA+''; mm=lambda f:np.load(D+f'm_{f}.npy',mmap_mode='r'); rng=np.random.default_rng(11); c=np.sort(rng.choice(31738,40,replace=False)); T=650-1
import pandas as pd
Tt=pd.date_range('2025-03-01','2026-12-08'); RD=pd.date_range('2018-01-01','2026-12-20'); et=np.array(np.load(D+'ret.npy',mmap_mode='r')[RD.get_loc(Tt[0]):][:len(Tt)][:,c]); p=np.nan_to_num(np.stack([np.load(D+'pcp/'+d.strftime('%Y-%m-%d')+'.npy')[c] for d in Tt]))
def slow(E,P,L,H,RAW,kc,useP,room):
    taw=2*RAW; D_=RAW/2; orders={}; tot=dpt=dft=0.
    n=len(et_)
    for t in range(n):
        if t+L<n:
            d=D_
            for j in range(L):
                d=max(0,d-orders.get(t+j,0)); d=max(0,d+kc*E[t][j]-(P[t][j] if useP else 0))
            if d+kc*E[t][L]-(P[t][L] if useP else 0)>RAW:
                cum=np.cumsum([(P[t][L+h]-kc*E[t][L+h]) if useP else -1e-9 for h in range(H) if L+h<8]); best=max(0,cum.max()); I=max(0,d-room)
                if useP and best>0 and best>room:
                    hb=int(cum.argmax())+1; need=max(0,(d-cum[:hb]).max()-RAW); I=max(d-best,need,0)
                    if I<5: I=0 if need<=0 else min(5,d)
                elif I<5 and not (useP and best>0): I=min(5,d)
                orders[t+L]=orders.get(t+L,0)+I
        I=orders.get(t,0); tot+=I; dpt+=max(0,I-D_); D_=max(0,D_-I); ks=1 if D_<=RAW else max(0,(taw-D_)/(taw-RAW)); e=kc*et_[t]; dft+=e*(1-ks); D_=D_+ks*e-p_[t]
        if D_<0: dpt-=D_; D_=0
        D_=min(D_,taw)
    return tot,dpt,dft
worst=0
for nm,Ef,Pf,useP,room in (('AIFS','aifs-single_E','aifs-single_P',True,0.),('IFS+room','ifs_E','ifs_P',True,10.),('none','CE','CE',False,0.),('room20','CE','CE',False,20.)):
    E=np.array(mm(Ef)[:,:,c]); P=np.array(mm(Pf)[:,:,c])
    for L in (0,3,5):
        o=simulate(E,P,et,p,np.zeros(len(Tt),int),np.full(len(c),60.),.85,L,min(5,8-L),1.,5.,.5,1,useP,room)
        for i in range(40):
            et_=et[:,i].astype(float); p_=p[:,i].astype(float); s=slow(E[:,:,i].astype(float),P[:,:,i].astype(float),L,min(5,8-L),60.,.85,useP,room); worst=max(worst,np.abs(np.array(s)-o[0,:3,i]).max())
        r=o[0]; bal=(r[0]+p.sum(0)-r[1]-(.85*et.sum(0)-r[2])); print(nm,L,'max |diff| so far %.4f mm'%worst,'| closure (storage change) max %.1f mm'%np.abs(bal).max())
