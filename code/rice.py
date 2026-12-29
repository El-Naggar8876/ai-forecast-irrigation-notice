"""Paddy rice as a side test: ponded field with a bund. Refill to 50 mm of water when the depth falls below 10 mm; the bund holds 100 mm; percolation 4 mm/day; Kc 1.15."""
from paths import *
import sys; from nr1 import *; from engine2 import simulate2
C_=C['crop'][2]*scale     # ha of irrigated rice per calendar month and cell
p=np.nan_to_num(pcp(Tt))[:nT]; et=RT[:nT]; cr=np.load(D+'clim_rain.npy'); CR=np.stack([cr[(T+pd.Timedelta(days=k)).dayofyear.values-1] for k in range(8)],1).astype(np.float32); print('rice area mean',C_.sum(0).mean() if C_.ndim==1 else C_.mean(0).sum()/1e6,'Mha')
dm=np.array([31,28.25,31,30,31,30,31,31,30,31,30,31]); j=np.flatnonzero(C_.sum(0)>0); jj=lambda x:np.ascontiguousarray(np.asarray(x[...,j],np.float32)); et_,p_=jj(et),jj(p); out={}
def go(n,L,E,P,use,raw=40.,cap=50.,loss=4.,LC=-1):
    o=simulate2(E,P,et_,p_,mon,np.full(len(j),raw),1.15,L,min(5,8-L),1.,10.,.2,NS,use,0.,cap,loss)   # [slot,var,cell]
    y=np.zeros((12,5,len(j))); 
    for m in range(12):
        s=[i for i in range(NS) if s2m[i]==m]; y[m]=sum(o[i] for i in s)*dm[m]/sum(nd[i] for i in s)
    return np.array([(y[:,v]*C_[:,j]).sum()*1e-8 for v in range(5)])
Q={'No forecast':(jj(mm('CE')),jj(mm('CE')),False)}; E0=Q['No forecast'][0]; Q['Average rain']=(E0,jj(CR),True)
for n,a in (('IFS','ifs_P'),('AIFS','aifs-single_P'),('Perfect','PP')): Q[n]=(E0,jj(mm(a)),True)
import json; J={}
for lab,kw in (('continuous flooding',{}),('percolation 2',dict(loss=2.)),('percolation 8',dict(loss=8.)),('low bund (20 mm above target)',dict(cap=20.)),('alternate wetting and drying (refill at a deficit of 20 mm)',dict(raw=70.))):
    r={(n,L):go(n,L,*Q[n],**kw)[0] for L in (0,3,5) for n in Q}; J[lab]={f'{n}|{L}':float(v) for (n,L),v in r.items()}; json.dump(J,open(OUT+'paddy_rice.json','w'),indent=1); print(lab,'| net irrigation, on demand %.0f, 3 days %.0f km3'%(r['No forecast',0],r['No forecast',3]),{L:{n:round(100*(1-r[n,L]/r['No forecast',L]),1) for n in Q if n!='No forecast'} for L in (0,3,5)},flush=True)
