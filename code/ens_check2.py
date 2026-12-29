"""Factor between the mean derived from published probabilities and the true mean of the members, for both ensembles, days 1, 3, 5 and 7 on eight dates."""
from paths import *
import sys; from fc import *; from concurrent.futures import ThreadPoolExecutor
D=DATA+''; C=np.load(D+'cells.npz'); iy=C['iy']; ix=(C['ix']+720)%1440; import pandas as pd; T0=pd.Timestamp('2025-03-01')
for m in sys.argv[1:]:
    M=np.load(D+f'm_ens-{m}_P.npy',mmap_mode='r'); res=[]
    for d in ('20250815','20251020','20260215','20260420','20260601','20260910'):
        def step(k):
            for suf in ('ef','pf'):
                u=f"{B}{d}/00z/{m}/0p25/enfo/{d}000000-{k}h-enfo-{suf}"; b=get(u+'.index')
                if b is not None: break
            J=[json.loads(l) for l in b.decode().strip().split('\n')]; J=[x for x in J if x['param']=='tp' and x['type'] in('pf',)]
            def f(x): h=ec.codes_new_from_message(get(u+'.grib2',headers={'Range':f"bytes={x['_offset']}-{x['_offset']+x['_length']-1}"})); v=ec.codes_get_values(h).reshape(721,1440)[iy,ix]; un=ec.codes_get(h,'units'); ec.codes_release(h); return v*(1000 if un=='m' else 1)
            with ThreadPoolExecutor(8) as ex: v=list(ex.map(f,J))
            return np.mean(v,0),len(v)
        for day in (3,6):
            try: (a,nn),(b2,_)=step(24*(day-1)),step(24*day)
            except Exception as e: print(m,d,day,'ERR',repr(e)[:120]); continue
            t=b2-a; q=np.array(M[(pd.Timestamp(d)-T0).days,day-1]); res.append((t,q)); print(m,d,'day',day,nn,'members r %.3f true %.2f derived %.2f ratio %.3f'%(np.corrcoef(t,q)[0,1],t.mean(),q.mean(),q.mean()/t.mean()),flush=True)
    t=np.concatenate([a for a,b in res]); q=np.concatenate([b for a,b in res]); print(m,'ALL r %.3f ratio %.3f factor %.3f'%(np.corrcoef(t,q)[0,1],q.mean()/t.mean(),t.mean()/q.mean()))
