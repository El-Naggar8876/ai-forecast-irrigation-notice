"""ERA5 daily aggregates over irrigated cells (ARCO-ERA5 on Google Cloud), same sampling as the forecasts."""
from paths import *
import sys,os
from wb import *; import pandas as pd
from concurrent.futures import ThreadPoolExecutor
D=DATA+''; O=D+'era5/'; os.makedirs(O,exist_ok=True); C=np.load(D+'cells.npz'); iy,ix=C['iy'],C['ix']
z=Z('gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3',root=ROOT) 
t0=z.times[0]; esat=lambda Tc:0.6108*np.exp(17.27*Tc/(Tc+237.3))
def g(v,t):
    i=int((t-t0)/pd.Timedelta('1h')); x=z.chunk(v,(i,0,0)); return x.reshape(721,1440)[iy,ix]
def day(d,ex):
    fn=O+d.strftime('%Y%m%d')+'.npy'
    if os.path.exists(fn): return
    S=[d+pd.Timedelta(hours=h) for h in (6,12,18,24)]; H=[d+pd.Timedelta(hours=h) for h in range(1,25)]
    j=[(v,t) for v in ('2m_temperature','2m_dewpoint_temperature','10m_u_component_of_wind','10m_v_component_of_wind') for t in S]+[(v,t) for v in ('surface_solar_radiation_downwards','total_precipitation') for t in H]
    r=dict(zip(j,ex.map(lambda a:g(*a),j)))
    T=np.stack([r['2m_temperature',t]-273.15 for t in S]); Td=np.stack([r['2m_dewpoint_temperature',t]-273.15 for t in S]); W=np.stack([np.hypot(r['10m_u_component_of_wind',t],r['10m_v_component_of_wind',t]) for t in S])
    out=np.stack([T.mean(0),T.max(0),T.min(0),esat(T).mean(0),esat(Td).mean(0),W.mean(0),sum(r['surface_solar_radiation_downwards',t] for t in H)/1e6,sum(r['total_precipitation',t] for t in H)*1000])
    np.save(fn,out.astype(np.float32))
if __name__=='__main__':
    print({k:(v['shape'],v['chunks']) for k,v in z.m.items() if k in('2m_temperature/.zarray','total_precipitation/.zarray')},t0,flush=True)
    with ThreadPoolExecutor(16) as ex:
        for i,d in enumerate(pd.date_range('2025-03-01','2026-12-17')):
            try: day(d,ex)
            except Exception as e: print(d,repr(e)[:200],flush=True)
            if i%30==0: print(d,flush=True)
