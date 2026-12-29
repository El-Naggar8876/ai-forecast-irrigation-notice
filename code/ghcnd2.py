"""Newest NOAA GHCN-Daily rain (files by year) for gauges in irrigated cells, all countries."""
from paths import *
import pandas as pd,numpy as np
D=DATA+''; C=np.load(D+'cells.npz'); g=-np.ones((721,1440),int); g[C['iy'],C['ix']]=np.arange(len(C['iy']))
s=pd.read_fwf(D+'ghcnd-stations.txt',colspecs=[(0,11),(12,20),(21,30),(41,71)],names=['id','lat','lon','name'])
s['cell']=g[np.round((90-s.lat)*4).astype(int).values,(np.round((s.lon%360)*4).astype(int)%1440).values]; s=s[s.cell>=0]; s=s[C['aei'][s.cell]>=.02]; want=dict(zip(s.id,range(len(s)))); 
days=pd.date_range('2025-01-01','2026-12-31'); N=len(days); X=np.full((len(s),N),np.nan,'f4'); src=np.full(len(s),'',object)
for y in (2025,2026):
    for c in pd.read_csv(D+f'ghcnd_{y}.csv.gz',header=None,names=['id','d','e','v','m','q','s','t'],dtype={'id':str,'d':str,'e':str,'v':float,'m':str,'q':str,'s':str,'t':str},chunksize=4000000):
        c=c[(c.e=='PRCP')&c.q.isna()]; c=c[c.id.isin(want)]
        X[c.id.map(want).values,(pd.to_datetime(c.d)-days[0]).dt.days.values]=c.v.values/10
        f=c.drop_duplicates('id'); src[f.id.map(want).values]=f.s.values
k=(~np.isnan(X)).any(1); s=s[k]; np.savez_compressed(D+'ghcnd2.npz',id=s.id.values.astype(str),cell=s.cell.values,X=X[k],lat=s.lat.values,lon=s.lon.values,src=src[k].astype(str)); print('gauges',k.sum())
