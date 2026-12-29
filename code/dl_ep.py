"""Ensemble rain: probabilities of daily rain above 1,5,10,20,25,50,100 mm (ECMWF open data, IFS-ENS and AIFS-ENS, 00 UTC, days 1-8) over the study cells."""
from paths import *
import sys,os; from fc import *; import pandas as pd,time
from concurrent.futures import ThreadPoolExecutor
D=DATA+''; O=D+'ep/'; os.makedirs(O,exist_ok=True); C=np.load(D+'cells.npz'); iy=C['iy']; ix=(C['ix']+720)%1440
TH=(1,5,10,20,25,50,100); m=sys.argv[1]; days=pd.date_range({'ifs':'2025-07-02','aifs-ens':'2025-07-02'}[m],'2026-12-08')
def one(d):
    d=d.strftime('%Y%m%d'); fn=f'{O}{m}_{d}.npy'
    if os.path.exists(fn): return d,'skip'
    try:
        u=f"{B}{d}/00z/{m}/0p25/enfo/{d}000000-240h-enfo-ep"; b=get(u+'.index')
        if b is None: return d,'no index'
        I={}; base=end=0      # the file is several parts joined; offsets in the index start again at 0 for each part
        for l in b.decode().strip().split('\n'):
            x=json.loads(l)
            if x['_offset']==0 and end>0: base+=end; end=0
            end=max(end,x['_offset']+x['_length'])
            if x['param'].startswith('tpg'): I[int(x['param'][3:]),x['step']]=(base+x['_offset'],x['_length'])
        out=np.zeros((8,7,len(iy)),np.uint8)
        for k in range(8):
            for j,t in enumerate(TH):
                o,n=I[t,f'{24*k}-{24*k+24}']; g=get(u+'.grib2',headers={'Range':f'bytes={o}-{o+n-1}'}); assert g[:4]==b'GRIB',(o,n); h=ec.codes_new_from_message(g); v=ec.codes_get_values(h).reshape(721,1440); la=ec.codes_get(h,'latitudeOfFirstGridPointInDegrees'); ec.codes_release(h); assert la==90
                out[k,j]=np.round(np.clip(v[iy,ix],0,100)*2)
        np.save(fn+'.tmp.npy',out); os.rename(fn+'.tmp.npy',fn); return d,'ok'
    except Exception as e: return d,'ERR '+repr(e)[:150]
t0=time.time()
with ThreadPoolExecutor(8) as ex:
    for i,(d,r) in enumerate(ex.map(one,days)):
        if i%25==0 or r not in('ok','skip'): print(d,r,i,round(time.time()-t0),flush=True)
print('done',flush=True)
