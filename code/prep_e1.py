"""Turn raw forecast aggregates into ET0 and rain forecast arrays [init, lead day, cell]."""
from agg import *; import os
z0=S['geopotential_at_surface'][C['iy'],C['ix']]/9.80665; el=np.maximum(z0,0)
T=pd.date_range('2025-03-01','2026-12-08'); V=['Tm','Tx','Tn','es','ea','u10','Rs','P']
if __name__=='__main__':
    for m in ('aifs-single','ifs'):
        E=np.lib.format.open_memmap(D+f'E_{m}.npy','w+',np.float32,(len(T),8,N)); P=np.lib.format.open_memmap(D+f'P_{m}.npy','w+',np.float32,(len(T),8,N)); miss=[]
        for i,t in enumerate(T):
            f=D+f'fc/{m}_{t:%Y%m%d}.npy'
            if not os.path.exists(f): E[i]=np.nan; P[i]=np.nan; miss.append(f'{t:%Y%m%d}'); continue
            x=np.load(f).astype(np.float32)
            for k in range(8):
                R=ra(lat,(t+pd.Timedelta(days=k)).dayofyear); y=x[k]; E[i,k]=eto(y[3],y[4],y[5],y[6],y[0],R,el,y[1],y[2])
            P[i]=np.maximum(x[:,7],0)
        E.flush();P.flush(); print(m,'missing',len(miss),miss[:20],'mean ET0 by lead',np.nanmean(E[::20],(0,2)).round(2),'rain',np.nanmean(P[::20],(0,2)).round(2),flush=True)
