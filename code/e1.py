"""Experiment 1: operational AI (AIFS-Single) and physics (IFS) forecasts, Mar 2025 - Dec 2026, full FAO-56 ET0 and rain."""
from agg import *; import pickle,time,sys,os
T=pd.date_range('2025-03-01','2026-12-08'); nT=len(T); Tt=pd.date_range('2025-03-01','2026-12-15')
i0=RD.get_loc(T[0]); RT=np.array(ret[i0:i0+len(Tt)]); cl=climET((2018,2019,2020,2021,2022,2023,2024))
def biascorr(E,truth,win=30):
    """trailing 30-day multiplicative correction per cell and lead, using only forecasts already verified at issue time"""
    O=E.copy(); fcs=np.zeros((nT+1,N)); obs=np.zeros((nT+1,N))
    for k in range(8):
        e=np.array(E[:,k]); ob=np.stack([truth[min(i+k,len(truth)-1)] for i in range(nT)]); ok=~np.isnan(e[:,0]); e[~ok]=0; ob=ob*ok[:,None]
        a=np.vstack([np.zeros((1,N)),np.cumsum(e,0,dtype=float)]); b=np.vstack([np.zeros((1,N)),np.cumsum(ob,0,dtype=float)])
        for i in range(nT):
            hi=max(i-k,0); lo=max(hi-win,0)      # forecasts issued lo..hi-1 verify on or before day i-1
            if hi-lo>=10: O[i,k]=E[i,k]*np.clip((b[hi]-b[lo])/np.maximum(a[hi]-a[lo],1e-3),.5,2).astype(np.float32)
    return O
def fillgap(E,P):
    """missing issue: use the previous day's run shifted by one lead"""
    for i in np.nonzero(np.isnan(E[:,0,0]))[0]:
        if i>0: E[i,:7]=E[i-1,1:]; E[i,7]=E[i-1,7]; P[i,:7]=P[i-1,1:]; P[i,7]=P[i-1,7]
    return E,P
def slots():
    m=((T.year-2025)*12+T.month-4).values.copy(); m[(T<'2025-04-01')|(T>'2026-11-30')]=-1; return m
mon=slots(); NS=mon.max()+1; s2m=[(3+i)%12 for i in range(NS)]; nd=np.bincount(mon[mon>=0],minlength=NS)
CE=np.stack([cl[np.minimum(((T+pd.Timedelta(days=k)).dayofyear-1).values,365)] for k in range(8)],1)
def slotvol(o): return np.stack([(o[:,:,s]*W[:,:,s2m[s],None]).sum((0,1))*1e-8 for s in range(NS)]).astype(np.float32)   # [slot,5->4,N]
def annual(v):   # v [slot,var,N] -> [12,var,N] mean year
    dm=np.array([31,28.25,31,30,31,30,31,31,30,31,30,31]); return np.stack([sum(v[s] for s in range(NS) if s2m[s]==m)*dm[m]/sum(nd[s] for s in range(NS) if s2m[s]==m) for m in range(12)])
def load(m):
    return fillgap(np.array(np.load(D+f'E_{m}.npy',mmap_mode='r')),np.array(np.load(D+f'P_{m}.npy',mmap_mode='r')))
if __name__=='__main__':
    tag=sys.argv[1] if len(sys.argv)>1 else 'chirps'
    if tag=='era5': 
        X=np.stack([np.load(D+f'era5/{d:%Y%m%d}.npy') for d in Tt]); PT=np.maximum(X[:,7],0).astype(np.float32)
        z=np.maximum(S['geopotential_at_surface'][C['iy'],C['ix']]/9.80665,0); RT=np.stack([eto(x[3],x[4],x[5],x[6],x[0],ra(lat,d.dayofyear),z,x[1],x[2]) for x,d in zip(X,Tt)]).astype(np.float32); del X
    else: PT=np.nan_to_num(pcp(Tt))
    et=RT[:nT]; p=PT[:nT]; out={}; LS=(0,1,3,5) if tag=='chirps' else (0,3)
    def go(name,E,P,L,**k):
        t=time.time(); o=run(E,P,et,p,mon,L=L,H=min(5,8-L),**k); out[L,name]=slotvol(o); pickle.dump(out,open(D+f'e1_{tag}.pkl','wb'))
        b=annual(out[L,'No forecast']).sum((0,2)); v=annual(out[L,name]).sum((0,2)); print(f'L{L} {name:26s} I {v[0]:7.1f} saved {b[0]-v[0]:6.1f} ({100*(b[0]-v[0])/b[0]:5.2f}%) deficit {v[2]:6.2f} events {v[3]/b[3]:.2f}  [{time.time()-t:.0f}s]',flush=True)
    for L in LS:
        go('No forecast',CE,CE,L,useP=False)
        for r in (10.,20.): go(f'Leave {int(r)} mm room',CE,CE,L,useP=False,room=r)
    go('Micro-doses (5 mm)',CE,CE,0,useP=False,room=1e9)
    PE,PP=fut(RT)[:nT],fut(PT)[:nT]
    for L in LS: go('Perfect',PE,PP,L); go('Perfect ET0 only',PE,PP,L,useP=False); go('Perfect rain only',CE,PP,L)
    del PE,PP
    A=load('aifs-single'); A=(biascorr(A[0],RT),A[1])
    for L in LS: 
        go('AIFS',A[0],A[1],L); go('AIFS ET0 only',A[0],A[1],L,useP=False)
    for L in LS: go('AIFS + 10 mm room',A[0],A[1],L,room=10.)
    I=load('ifs'); I=(biascorr(I[0],RT),I[1])
    for L in LS: go('IFS',I[0],I[1],L); go('IFS ET0 only',I[0],I[1],L,useP=False)
    A[0][:]=.5*(A[0]+I[0]); A[1][:]=.5*(A[1]+I[1]); del I
    for L in LS: go('AIFS-IFS blend',A[0],A[1],L)
