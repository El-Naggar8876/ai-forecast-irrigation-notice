"""Gauge results: blocks of 2 degrees count once; intervals resample blocks of 10 degrees and months."""
from paths import *
import pickle,numpy as np,pandas as pd,json
D=DATA+''; g=pickle.load(open(D+'gauge3.pkl','rb')); M,d,valid=g['M'],g['d'],g['valid']; ci=np.load(D+'cellinfo.npz',allow_pickle=True); d['cls']=ci['cls'][d.cell]; C=np.load(D+'cells.npz'); NS=20
REG={'North America':['US','CA','PR'],'Australia and New Zealand':['AU','NZ'],'Europe':'NL DE ES SE FR CH IT RO AT GB MK GR SK CZ PL BE NO BG DK HR PT CY'.split(),'East and Southeast Asia':'TH JP KR CN ID LA MY KH MO VN PH'.split(),'South Asia':'IN PK LK'.split(),'West and Central Asia':'TR IR IL AE JO SA SY UZ IQ QA TJ AM AZ GE'.split(),'Africa':'ZA DZ MA KE TN MG NE TZ MZ EG'.split(),'Latin America':'AR CO CL BO EC MX BR CR CU HN PY PE UY'.split()}
m={x:k for k,v in REG.items() for x in v}; d['reg']=d.iso.map(m); b2=(np.floor(d.lat/2)*1000+np.floor(d.lon/2)).astype(int).values; _,i2=np.unique(b2,return_inverse=True); w=1/np.bincount(i2)[i2]; mon_=valid.sum(1)
b10=(np.floor(d.lat/10)*1000+np.floor(d.lon/10)).astype(int).values; crop=C['nr'][:,d.cell.values]; season=np.stack([crop[(3+s)%12]/np.maximum(crop.max(0),1e-9) for s in range(NS)])
def cross(r,v):
    if v[0]>r: return 0.
    for L in range(5):
        if v[L+1]>=r: return L+(r-v[L])/(v[L+1]-v[L])
    return 5.
def stats(sel,cal=False,B=1000,seed=1):
    j=np.flatnonzero(sel); uu,k=np.unique(b10[j],return_inverse=True); ww=(w/mon_)[j]; K={}
    for (L,n),x in M.items(): y=x[:,j]*ww*(season[:,j] if cal else 1); K[L,n]=np.stack([np.bincount(k,y[s],minlength=len(uu)) for s in range(NS)])
    r=np.random.default_rng(seed); O=[]
    for b in range(B+1):
        sp=np.ones(len(uu)) if b==0 else np.bincount(r.integers(0,len(uu),len(uu)),minlength=len(uu)); t=np.ones(NS) if b==0 else np.bincount(r.integers(0,NS,NS),minlength=NS); T={q:float(t@v@sp) for q,v in K.items()}; o={}
        for n in ('Average rain','IFS','AIFS','Perfect'): o['sav '+n]=100*(1-T[3,n]/T[3,'No forecast']); o['sav0 '+n]=100*(1-T[0,n]/T[0,'No forecast'])
        for n in ('Average rain','IFS','AIFS'): v=[T[L,n] for L in range(6)]; o['L0 '+n]=cross(T[0,'No forecast'],v); o['LA '+n]=cross(T[0,'Average rain'],v); o['cap '+n]=100*(T[3,'No forecast']-T[3,n])/(T[3,'No forecast']-T[3,'Perfect'])
        o['AIFS-IFS']=o['sav AIFS']-o['sav IFS']; o['AIFS-avg']=o['sav AIFS']-o['sav Average rain']; o['IFS-avg']=o['sav IFS']-o['sav Average rain']; O.append(o)
    Z=pd.DataFrame(O[1:]); return {q:[O[0][q],*np.nanpercentile(Z[q],[2.5,97.5])] for q in O[0]},len(j),len(uu)
out={}; f=lambda x:f'{x[0]:.1f} [{x[1]:.1f}, {x[2]:.1f}]'
A=np.ones(len(d),bool)
for lab,sel,cal in [('All',A,False),('Crop season',A,True),('Outside USA and Australia',~d.iso.isin(['US','AU']).values,False)]+[(r,(d.reg==r).values,False) for r in REG]+[(c,(d.cls==c).values,False) for c in ('Hyper-arid','Arid','Semi-arid','Dry sub-humid','Humid')]:
    s,n,nb=stats(sel,cal); out[lab]=dict(n=n,blocks=nb,b2=int(len(np.unique(i2[sel]))),countries=int(d.iso[sel].nunique()),**s); print(f'{lab:26s} n={n} b10={nb} | avg {f(s["sav Average rain"])} IFS {f(s["sav IFS"])} AIFS {f(s["sav AIFS"])} perf {f(s["sav Perfect"])} | A-I {f(s["AIFS-IFS"])} A-avg {f(s["AIFS-avg"])} | L0 {f(s["L0 Average rain"])} {f(s["L0 IFS"])} {f(s["L0 AIFS"])} LA {f(s["LA IFS"])} {f(s["LA AIFS"])} | on demand {f(s["sav0 Perfect"])}',flush=True)
json.dump(out,open(OUT+'gauge_statistics.json','w'),indent=1,default=float)
