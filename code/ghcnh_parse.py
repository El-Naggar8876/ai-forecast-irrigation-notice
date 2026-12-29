"""Daily (00-24 UTC) rain from NOAA GHCN-hourly reports. Keeps, per station and day, the total from 1-, 3-, 6-, 12- and 24-hour reports."""
from paths import *
import pandas as pd,numpy as np,glob,sys,pyarrow.parquet as pq
from multiprocessing import Pool
D=DATA+''; k=pd.read_csv(OUT+'ghcnh_stations.csv'); k=k[k.ISO_CODE!='US'].reset_index(drop=True)
days=pd.date_range('2025-01-01','2026-12-31'); N=len(days); T0=days[0]
P={'precipitation':1,'precipitation_3_hour':3,'precipitation_6_hour':6,'precipitation_12_hour':12,'precipitation_24_hour':24}
BAD=set('2 3 6 7 X K G I M N O R S T W Z D L'.split())
def f(i):
    A={h:{} for h in P.values()}; nrep=np.zeros(N,int); 
    for y in (2025,2026):
        fn=f'{D}ghcnh/{i}_{y}.parquet'
        try: cols=['DATE']+[c for p in P for c in (p,p+'_Quality_Code',p+'_Measurement_Code',p+'_Source_Code')]; d=pq.read_table(fn,columns=cols).to_pandas()
        except Exception: continue
        t=pd.to_datetime(d.DATE); hr=((t-T0).dt.total_seconds()/3600).round(2).values
        dn=(hr//24).astype(int); ok=(dn>=0)&(dn<N); np.add.at(nrep,dn[ok],1)
        for p,h in P.items():
            v=pd.to_numeric(d[p],errors='coerce').values; q=d[p+'_Quality_Code'].astype(str).str.strip().values; m=~np.isnan(v)
            for a,b,c in zip(hr[m],v[m],q[m]):
                if c in BAD or b<0 or b>600: continue
                a=round(a) if h>1 else np.ceil(a-1e-6)  # end of period
                A[h][a]=max(A[h].get(a,0),b)
    out=np.full((5,N),np.nan)
    for d in range(N):
        s=24*d
        x=[A[6].get(s+z) for z in (6,12,18,24)]
        if all(z is not None for z in x): out[1,d]=sum(x)
        x=[A[1].get(s+z) for z in range(1,25)]; n=sum(z is not None for z in x)
        if n>=22: out[0,d]=sum(z for z in x if z is not None)*24/n
        x=[A[3].get(s+z) for z in range(3,25,3)]
        if all(z is not None for z in x): out[2,d]=sum(x)
        x=[A[12].get(s+z) for z in (12,24)]
        if all(z is not None for z in x): out[3,d]=sum(x)
        if A[24].get(s+24) is not None: out[4,d]=A[24][s+24]
    # 24 h totals reported at another hour
    alt={}
    for a,b in A[24].items():
        alt.setdefault(int(a)%24,[]).append(a)
    best=max(alt,key=lambda z:len(alt[z])) if alt else -1; o24=np.full(N,np.nan)
    if best>=0:
        for a in alt[best]:
            d=int((a-12)//24); 
            if 0<=d<N: o24[d]=A[24][a]
    c={h:len(A[h]) for h in A}
    return i,out,o24,best,nrep,c
if __name__=='__main__':
    with Pool(2) as p: R=p.map(f,list(k.GHCN_ID),chunksize=8)
    np.savez_compressed(D+'ghcnh_daily.npz',id=np.array([r[0] for r in R]),out=np.stack([r[1] for r in R]).astype('f4'),o24=np.stack([r[2] for r in R]).astype('f4'),best=np.array([r[3] for r in R]),nrep=np.stack([r[4] for r in R]),cnt=np.array([[r[5][h] for h in (1,3,6,12,24)] for r in R])); print('ok',len(R))
