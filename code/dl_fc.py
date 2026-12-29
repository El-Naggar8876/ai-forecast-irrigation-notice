"""Daily forecast aggregates over irrigated cells from ECMWF open data (AIFS-Single and IFS HRES, 00 UTC, days 1-8)."""
from paths import *
import sys,os
from fc import *; import pandas as pd
from concurrent.futures import ThreadPoolExecutor
D=DATA+''; O=D+'fc/'; os.makedirs(O,exist_ok=True)
C=np.load(D+'cells.npz'); iy=C['iy']; ix=(C['ix']+720)%1440
part,npart=int(sys.argv[1]),int(sys.argv[2]); days=pd.date_range('2025-03-01','2026-12-10')[::-1] if part%2 else pd.date_range('2025-03-01','2026-12-10')
ND=8; esat=lambda Tc:0.6108*np.exp(17.27*Tc/(Tc+237.3))
def one(d,m,step,I,p):
    v,me=field(d,m,step,I,p); v=v[iy,ix]
    if p=='tp' and me[6]=='m': v=v*1000
    return (step,p),v
def run(d,m,ex):
    fn=f'{O}{m}_{d}.npy'
    if os.path.exists(fn): return 'skip'
    steps=list(range(6,ND*24+1,6)); I=dict(zip(steps,ex.map(lambda s:index(d,m,s),steps)))
    miss=[s for s in steps if I[s] is None or '2d' not in I[s] or 'ssrd' not in I[s]]
    if miss: return f'missing {miss[:5]}'
    jobs=[(s,p) for s in steps for p in ('2t','2d','10u','10v')]+[(s,p) for s in range(24,ND*24+1,24) for p in ('ssrd','tp')]
    X=dict(ex.map(lambda a:one(d,m,a[0],I[a[0]],a[1]),jobs))
    out=np.zeros((ND,8,len(iy)),np.float32)
    for k in range(ND):
        S=[k*24+h for h in (6,12,18,24)]
        T=np.stack([X[s,'2t']-273.15 for s in S]); Td=np.stack([X[s,'2d']-273.15 for s in S]); W=np.stack([np.hypot(X[s,'10u'],X[s,'10v']) for s in S])
        a=(k+1)*24; b=k*24
        out[k]=[T.mean(0),T.max(0),T.min(0),esat(T).mean(0),esat(Td).mean(0),W.mean(0),(X[a,'ssrd']-(X[b,'ssrd'] if b else 0))/1e6,X[a,'tp']-(X[b,'tp'] if b else 0)]
    np.save(fn+'.tmp.npy',out.astype(np.float16)); os.rename(fn+'.tmp.npy',fn); return 'ok'
if __name__=='__main__':
    import time
    with ThreadPoolExecutor(16) as ex:
        for i,t in enumerate(days):
            d=t.strftime('%Y%m%d'); t0=time.time(); r=[]
            for m in ('aifs-single','ifs'):
                try: r.append(run(d,m,ex))
                except Exception as e: r.append('ERR '+repr(e)[:120])
            if i%10==0 or any(x not in('ok','skip') for x in r): print(d,r,round(time.time()-t0,1),flush=True)
            if part%2 and t<pd.Timestamp('2026-01-20'): break
            if not part%2 and t>pd.Timestamp('2026-01-20'): break
