"""FAO WaPOR v3 daily precipitation (CHIRPS) and reference ET over irrigated cells."""
from paths import *
import sys,os
from wb import get; import numpy as np,pandas as pd,rasterio
from rasterio.io import MemoryFile
from concurrent.futures import ThreadPoolExecutor
D=DATA+''; C=np.load(D+'cells.npz'); iy,ix,lat,lon=C['iy'],C['ix'],C['lat'],C['lon']
U="https://storage.googleapis.com/fao-gismgr-wapor-3-data/DATA/WAPOR-3/MAPSET/{m}/WAPOR-3.{m}.{d}.tif"
def rd(m,d):
    b=get(U.format(m=m,d=d))
    if b is None: return None
    with MemoryFile(b) as f, f.open() as s:
        a=s.read(1); return np.where(a==s.nodata,np.nan,a*np.float32(s.scales[0]))
# RET
j=((lon+180)/.3125); j0=np.floor(j).astype(int)%1152; w=j-np.floor(j); j1=(j0+1)%1152
def ret(d):
    a=rd('L1-RET-E',d)
    if a is None: return np.full(len(iy),np.nan,np.float32)
    x,y=a[iy,j0],a[iy,j1]; r=(1-w)*x+w*y; r=np.where(np.isnan(x),y,np.where(np.isnan(y),x,r))
    bad=np.isnan(r)
    if bad.any():
        P=np.pad(a,1,mode='edge'); s=np.stack([P[1+iy[bad]+di,1+j0[bad]+dj] for di in(-1,0,1) for dj in(-1,0,1)]); r[bad]=np.nanmean(s,0)
    return r.astype(np.float32)
# PCP: 0.05 deg, rows from lat 60 ; ERA5 cell centre lat -> rows; use 0.025 deg subcells
def pcp(d):
    a=rd('L1-PCP-E',d)
    if a is None: return np.full(len(iy),np.nan,np.float32)
    a=a.astype(np.float32); ok=~np.isnan(a); z=np.where(ok,a,0)
    r0=np.round((60-(lat+.125))/.025).astype(int); c0=np.round((lon-.125+180)/.025).astype(int)
    num=0;den=0
    for q in range(0,10):
        for p in range(0,10):
            rr=np.clip((r0+q)//2,0,2399); cc=((c0+p)//2)%7200
            num=num+z[rr,cc]; den=den+ok[rr,cc]
    return np.where(den>0,num/np.maximum(den,1),np.nan).astype(np.float32)
import warnings; warnings.filterwarnings('ignore')
if __name__=='__main__':
    dr=pd.date_range('2018-01-01','2026-12-20'); dp=pd.date_range('2025-02-01','2026-12-20')
    with ThreadPoolExecutor(8) as ex: R=np.stack(list(ex.map(lambda t:ret(t.strftime('%Y-%m-%d')),dr)))
    np.save(D+'ret.npy',R); print('RET',R.shape,np.isnan(R).mean(1).max(),np.nanmean(R),flush=True)
    with ThreadPoolExecutor(6) as ex: P=np.stack(list(ex.map(lambda t:pcp(t.strftime('%Y-%m-%d')),dp)))
    np.save(D+'pcp.npy',P); print('PCP',P.shape,'missing days',[str(dp[i])[:10] for i in np.nonzero(np.isnan(P).all(1))[0]],np.isnan(P[:600]).mean(),np.nanmean(P))
