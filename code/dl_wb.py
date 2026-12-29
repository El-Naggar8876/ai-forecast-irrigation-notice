"""24 h rain forecasts (days 1-8, 00 UTC) from WeatherBench 2 over irrigated cells."""
from paths import *
import sys,os; from wb import *; import pandas as pd
from concurrent.futures import ThreadPoolExecutor
D=DATA+''; C=np.load(D+'cells.npz'); iy,ix=C['iy'],C['ix']; os.makedirs(D+'wb',exist_ok=True)
M={2022:{'HRES':"hres/2016-2022-0012-1440x721.zarr",'IFS-ENS mean':"ifs_ens/2018-2022-1440x721_mean.zarr",'GraphCast':"graphcast_hres_init_v2/2022-1440x721.zarr",'WeatherNext2 mean':"fgn/2022-1440x721_mean.zarr"},
   2020:{'HRES':"hres/2016-2022-0012-1440x721.zarr",'IFS-ENS mean':"ifs_ens/2018-2022-1440x721_mean.zarr",'GraphCast':"graphcast_hres_init_v2/2020-1440x721.zarr",'GenCast mean':"gencast/2020-1440x721_mean.zarr"}}
for y in M:
    T=pd.date_range(f'{y}-01-01',f'{y}-12-21')
    for m,p in M[y].items():
        fn=f'{D}wb/{y}_{m}.npy'
        if os.path.exists(fn): continue
        z=Z(p); ti=pd.Index(z.times); L={h:k for k,h in enumerate(z.leadh)}; flip=z.lat[0]<0
        X=np.full((len(T),8,len(iy)),np.nan,np.float32); miss=[]
        def f(a):
            i,k=a; x=z.chunk('total_precipitation_24hr',(ti.get_loc(T[i]),L[24*(k+1)],0,0))
            if x is None: miss.append((str(T[i])[:10],k)); return
            x=x.reshape(721,1440); X[i,k]=x[(720-iy) if flip else iy,ix]*1000
        with ThreadPoolExecutor(12) as ex: list(ex.map(f,[(i,k) for i in range(len(T)) for k in range(8)]))
        np.save(fn,X); print(y,m,'missing',len(miss),miss[:6],X.shape,np.nanmean(X,(0,2)).round(2),flush=True)
