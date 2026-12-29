"""Minimal fast reader for WeatherBench2 zarr v2 archives (one map per chunk)."""
import requests, numpy as np, numcodecs, json, os, time, threading
from numcodecs import blosc
blosc.set_nthreads(1); blosc.use_threads=False
ROOT="https://storage.googleapis.com/"
WB="weatherbench2/datasets/"
_t=threading.local()
def sess():
    if not hasattr(_t,'s'):
        _t.s=requests.Session()
        a=requests.adapters.HTTPAdapter(pool_connections=4,pool_maxsize=4); _t.s.mount('https://',a)
    return _t.s
def get(url,tries=6,headers=None):
    for i in range(tries):
        try:
            r=sess().get(url,timeout=90,headers=headers)
            if r.status_code in (200,206): return r.content
            if r.status_code==404: return None
        except Exception as e: pass
        time.sleep(1.5*(i+1))
    raise RuntimeError(url)
class Z:
    def __init__(s,path,root=ROOT+WB):
        s.base=root+path
        m=json.loads(get(s.base+"/.zmetadata"))['metadata']; s.m=m
        s.time=s.coord('time') if 'time/.zarray' in m else None
        s.lead=s.coord('prediction_timedelta') if 'prediction_timedelta/.zarray' in m else None
        a=m['time/.zattrs']['units']
        s.tunits=a; s.lunits=m.get('prediction_timedelta/.zattrs',{}).get('units')
        import pandas as pd
        unit,_,ref=a.partition(' since ')
        s.times=pd.to_datetime(ref)+pd.to_timedelta(s.time,unit={'hours':'h','days':'D','seconds':'s','nanoseconds':'ns','minutes':'min'}[unit])
        if s.lead is not None:
            f={'hours':1,'days':24,'seconds':1/3600,'nanoseconds':1/3.6e12,'minutes':1/60}[s.lunits]
            s.leadh=np.round(s.lead*f).astype(int)
        latn='latitude' if 'latitude/.zarray' in m else 'lat'; lonn='longitude' if 'longitude/.zarray' in m else 'lon'
        s.lat=s.coord(latn); s.lon=s.coord(lonn)
    def arr(s,v): return s.m[v+'/.zarray']
    def chunk(s,v,idx):
        a=s.arr(v); sep=a.get('dimension_separator','.')
        b=get(f"{s.base}/{v}/{sep.join(map(str,idx))}")
        if b is None: return None
        c=a['compressor']
        if c: b=numcodecs.get_codec(c).decode(b)
        x=np.frombuffer(b,dtype=a['dtype'])
        for f in (a.get('filters') or []): raise NotImplementedError(f)
        return x.reshape(a['chunks'])
    def coord(s,v):
        a=s.arr(v); n=a['shape'][0]; c=a['chunks'][0]
        return np.concatenate([s.chunk(v,(i,)).ravel() for i in range(-(-n//c))])[:n]
