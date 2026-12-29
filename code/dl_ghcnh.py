"""Download of NOAA GHCN-hourly files for the stations in results/ghcnh_stations.csv."""
from paths import *
import pandas as pd,requests,os,sys
from concurrent.futures import ThreadPoolExecutor as T
D=DATA+'ghcnh/'; os.makedirs(D,exist_ok=True); k=pd.read_csv(OUT+'ghcnh_stations.csv'); k=k[k.ISO_CODE!='US']
B='https://www.ncei.noaa.gov/oa/global-historical-climatology-network/hourly/access/by-year/%d/parquet/GHCNh_%s_%d.parquet'
S=requests.Session()
def f(a):
    y,i=a; o=D+f'{i}_{y}.parquet'
    if os.path.exists(o): return 1
    for t in range(4):
        try:
            r=S.get(B%(y,i,y),timeout=90)
            if r.status_code==404: return 0
            if r.ok: open(o+'.t','wb').write(r.content); os.rename(o+'.t',o); return 1
        except Exception as e: pass
    return -1
J=[(y,i) for i in k.GHCN_ID for y in (2025,2026)]; print(len(J),flush=True)
n=0
with T(12) as e:
    for q,r in enumerate(e.map(f,J)):
        n+=r==1
        if q%500==0: print(q,n,flush=True)
print('done',n)
