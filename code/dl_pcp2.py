"""FAO WaPOR v3 daily precipitation at the study cells for other periods."""
from paths import *
import sys,os
from wb import get; import numpy as np,pandas as pd
from rasterio.io import MemoryFile
from concurrent.futures import ThreadPoolExecutor
D=DATA+''; O=D+'pcp/'; os.makedirs(O,exist_ok=True); C=np.load(D+'cells.npz'); lat,lon=C['lat'],C['lon']
U="https://storage.googleapis.com/fao-gismgr-wapor-3-data/DATA/WAPOR-3/MAPSET/L1-PCP-E/WAPOR-3.L1-PCP-E.{d}.tif"
r0=np.floor((60-(lat+.125))/.05+1e-6).astype(int); c0=np.floor((lon-.125+180)/.05+1e-6).astype(int)
w=np.array([.5,1,1,1,1,.5]); RR=np.stack([np.clip(r0+q,0,2399) for q in range(6) for p in range(6)]); CC=np.stack([(c0+p)%7200 for q in range(6) for p in range(6)]); W=np.array([w[q]*w[p] for q in range(6) for p in range(6)],np.float32)[:,None]
def f(t):
    d=t.strftime('%Y-%m-%d'); fn=O+d+'.npy'
    if os.path.exists(fn): return
    b=get(U.format(d=d))
    if b is None: return d
    with MemoryFile(b) as m, m.open() as s: a=s.read(1)
    v=a[RR,CC].astype(np.float32); ok=v>=0
    n=(ok*W).sum(0); np.save(fn,np.where(n>0,(np.where(ok,v,0)*W).sum(0)/np.maximum(n,.1)*.1,np.nan).astype(np.float32))
with ThreadPoolExecutor(6) as ex: print('missing',[x for x in ex.map(f,pd.date_range(sys.argv[1],sys.argv[2])) if x])
