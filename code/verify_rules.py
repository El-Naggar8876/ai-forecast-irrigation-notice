"""Independent plain-Python version of withdrawal and fixed turns, compared with engine2.py and engine3.py on 40 random cells."""
from paths import *
import sys
import numpy as np,pandas as pd,numba as nb
from engine2 import simulate2; from engine3 import simulate3
D=DATA+''; mm=lambda f:np.load(D+f'm_{f}.npy',mmap_mode='r'); rng=np.random.default_rng(5); c=np.sort(rng.choice(31738,40,replace=False))
Tt=pd.date_range('2025-03-01','2026-12-08'); RD=pd.date_range('2018-01-01','2026-12-20'); i0=RD.get_loc(Tt[0]); et=np.array(np.load(D+'ret.npy',mmap_mode='r')[i0:i0+len(Tt)][:,c]); p=np.array(mm('PP')[:,0,c])
cr=np.load(D+'clim_rain.npy')[:,c]; CR=np.stack([cr[(Tt+pd.Timedelta(days=k)).dayofyear.values-1] for k in range(8)],1)
def proj(D0,q,t,L,E,P,kc):
    d=D0
    for j in range(L): d=max(0,max(0,d-q.get(t+j,0))+kc*E[t][j]-P[t][j])
    return d
def depth(d,E,P,t,L,H,kc,RAW):
    cum=np.cumsum([P[t][L+h]-kc*E[t][L+h] for h in range(H) if L+h<8]); R=max(0,cum.max()); 
    if R<=0: return max(d,min(5,d))
    k=int(cum.argmax())+1; Imin=max(0,(d-cum[:k]).max()-RAW); I=max(d-R,Imin,0); return I if I>=5 else min(5,d)
def slow(E,P,et_,p_,RAW,kc,mode):
    n=len(et_); q={}; D_=RAW/2; tot=df=0.; taw=2*RAW
    for t in range(n):
        if mode[0]=='wd':
            LC=mode[1]
            if q.get(t+LC,0)>0:
                o=q.pop(t+LC); d=proj(D_,q,t,LC,E,P,kc)
                if d+kc*E[t][LC]-P[t][LC]>RAW: q[t+LC]=o
            if t+3<n:
                d=proj(D_,q,t,3,E,P,kc)
                if d+kc*E[t][3]-P[t][3]>RAW: q[t+3]=q.get(t+3,0)+depth(d,E,P,t,3,5,kc,RAW)
        else:
            if t+1<n and (t+1+mode[1])%7==0:
                d=proj(D_,q,t,1,E,P,kc); x=d; need=False
                for h in range(7): x=max(0,x+kc*E[t][1+h]-P[t][1+h]); need|=x>RAW
                if need: q[t+1]=depth(d,E,P,t,1,7,kc,RAW)
        I=q.get(t,0); tot+=I; D_=max(0,D_-I); ks=1 if D_<=RAW else max(0,(taw-D_)/(taw-RAW)); e=kc*et_[t]; df+=e*(1-ks); D_=min(taw,max(0,D_+ks*e-p_[t]))
    return tot,df
for nmf,Ef,Pf in (('AIFS','aifs-single_E','aifs-single_P'),('avg','CE',None),('none','CE',0)):
    E=np.array(mm(Ef)[:,:,c]); P=CR.astype('f4') if Pf is None else (E*0 if Pf==0 else np.array(mm(Pf)[:,:,c])); u=Pf!=0
    for mode in (('wd',1),('wd',0),('turn',0)):
        w=[]
        ph=np.arange(40)%7
        if mode[0]=='wd': o=simulate2(np.ascontiguousarray(E),np.ascontiguousarray(P),et,p.astype('f4'),np.zeros(len(Tt),int),np.full(40,60.),.85,3,5,1.,5.,.5,1,u,0.,0.,0.,mode[1],5)
        else: o=simulate3(np.ascontiguousarray(E),np.ascontiguousarray(P),et,p.astype('f4'),np.zeros(len(Tt),int),np.full((len(Tt),40),60.,'f4'),np.full((len(Tt),40),.85,'f4'),np.ones((len(Tt),40),np.uint8),1,5,5.,.5,1,u,7,ph)
        for i in range(0,40): s=slow(E[:,:,i].astype(float),P[:,:,i].astype(float),et[:,i].astype(float),p[:,i].astype(float),60.,.85,mode if mode[0]=='wd' else ('turn',ph[i])); w.append(max(abs(s[0]-o[0,0,i]),abs(s[1]-o[0,2,i])))
        print(nmf,mode,'max diff mm %.3f  cells>0.1mm %d  mean irrigation %.0f'%(max(w),(np.array(w)>.1).sum(),o[0,0].mean()))
