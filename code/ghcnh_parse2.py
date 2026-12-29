"""Second pass: 24-hour windows ending at the station's usual hour, with omitted amounts read as zero when a report exists at that hour."""
from paths import *
import pandas as pd,numpy as np,pyarrow.parquet as pq
from multiprocessing import Pool
D=DATA+''; k=pd.read_csv(OUT+'ghcnh_stations.csv'); k=k[k.ISO_CODE!='US'].reset_index(drop=True)
days=pd.date_range('2025-01-01','2026-12-31'); N=len(days); T0=days[0]; H=24*N
P={'precipitation':1,'precipitation_3_hour':3,'precipitation_6_hour':6,'precipitation_12_hour':12,'precipitation_24_hour':24}
BAD=set('2 3 6 7 X K G I M N O R S T W Z D L'.split())
def f(i):
    A={h:np.full(H+25,np.nan,'f4') for h in P.values()}; rep=np.zeros(H+25,bool)
    for y in (2025,2026):
        try: d=pq.read_table(f'{D}ghcnh/{i}_{y}.parquet',columns=['DATE']+[c for p in P for c in (p,p+'_Quality_Code')]).to_pandas()
        except Exception: continue
        hr=((pd.to_datetime(d.DATE)-T0).dt.total_seconds()/3600).values; r=np.round(hr).astype(int); ok=(r>=0)&(r<H+25); near=np.abs(hr-r)<.2; rep[r[ok&near]]=True
        for p,h in P.items():
            v=pd.to_numeric(d[p],errors='coerce').values; q=d[p+'_Quality_Code'].astype(str).str.strip().values
            e=r if h>1 else np.ceil(hr-1e-6).astype(int); m=~np.isnan(v)&(v>=0)&(v<600)&(e>=0)&(e<H+25)
            for a,b,c in zip(e[m],v[m],q[m]):
                if c not in BAD: A[h][a]=np.nanmax([A[h][a],b])
    res={}
    cs=lambda x:np.concatenate([[0],np.cumsum(np.nan_to_num(x))])
    for e0 in (24,24+6,24+3,24+9,24-6,24-9,24-12+0,24-3):   # end hour of the window for day d
        o=np.full(N,np.nan,'f4'); z=0
        for d in range(N):
            e=24*d+e0
            if e>=H+25 or e<24: continue
            v=A[24][e]
            if np.isnan(v):
                a=[A[12][e],A[12][e-12]]; b=[A[6][e-j] for j in (0,6,12,18)]; c=[A[3][e-j] for j in range(0,24,3)]; g=A[1][e-23:e+1]
                if not np.isnan(a).any(): v=sum(a)
                elif not np.isnan(b).any(): v=sum(b)
                elif not np.isnan(c).any(): v=sum(c)
                elif (~np.isnan(g)).sum()>=22: v=np.nansum(g)
                else:
                    r=rep[e-23:e+1].sum()
                    part=max(np.nansum(a),np.nansum(b),np.nansum(c),np.nansum(g))
                    if r>=4 and rep[e]: v=part; z+=part==0
            o[d]=v
        res[e0]=(o,z)
    return i,np.stack([res[e][0] for e in res]),[res[e][1] for e in res]
if __name__=='__main__':
    with Pool(2) as p: R=p.map(f,list(k.GHCN_ID),chunksize=8)
    np.savez_compressed(D+'ghcnh_win.npz',id=np.array([r[0] for r in R]),o=np.stack([r[1] for r in R]),z=np.array([r[2] for r in R]),e=np.array([24,30,27,33,18,15,12,21])); print('ok')
