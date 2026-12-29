"""Main experiment repeated with a gauge-only global rain analysis (NOAA CPC Unified, 0.5 degree) as the rain that falls."""
import sys,gc
import netCDF4; from agg import *; import pickle,time
T=pd.date_range('2025-03-01','2026-12-08'); nT=len(T); i0=RD.get_loc(T[0]); mm=lambda f:np.load(D+f'm_{f}.npy',mmap_mode='r')
mon=((T.year-2025)*12+T.month-4).values.copy(); mon[(T<'2025-04-01')|(T>'2026-11-30')]=-1; NS=mon.max()+1; s2m=[(3+i)%12 for i in range(NS)]; nd=np.bincount(mon[mon>=0],minlength=NS)
x=np.concatenate([np.ma.filled(netCDF4.Dataset(D+f'precip.{y}.nc')['precip'][:],np.nan) for y in (2025,2026)]); d0=pd.Timestamp('2025-01-01'); j=(T[0]-d0).days
iy=np.clip(((89.75-lat)/.5).round().astype(int),0,359); ix=((lon%360-.25)/.5).round().astype(int)%720
X=x[:,iy,ix]; X[X<0]=np.nan; bad=np.isnan(X[j:j+nT]).mean(0); print('cells without CPC value',(bad>.1).sum(),'missing share',np.isnan(X[j:j+nT]).mean().round(4))
# coastal cells without land value: nearest neighbour with data
for c in np.flatnonzero(bad>.1):
    done=False
    for r in (1,2,3):
        for a in range(-r,r+1):
            for b in range(-r,r+1):
                y=x[:,np.clip(iy[c]+a,0,359),(ix[c]+b)%720]
                if np.isnan(y[j:j+nT]).mean()<.1 and (y[j:j+nT]>=0).mean()>.9: X[:,c]=np.where(y<0,np.nan,y); done=True; break
            if done: break
        if done: break
print('still without',(np.isnan(X[j:j+nT]).mean(0)>.1).sum())
S_=np.load(D+'m_PP.npy',mmap_mode='r')[:,0].astype('f4')      # CHIRPS on the day of issue = same day
def cr(a,b): a=np.minimum(np.nan_to_num(a),60); b=np.minimum(b,60); a=a-a.mean(0); b=b-b.mean(0); return (a*b).sum(0)/np.sqrt((a**2).sum(0)*(b**2).sum(0)+1e-9)
r=np.stack([cr(X[j+s:j+s+nT],S_) for s in (0,1)]); sh=r.argmax(0); w=W.sum((0,1,2)); w=w/w.sum()
P=np.where(sh==0,X[j:j+nT],X[j+1:j+1+nT]); P=np.where(np.isnan(P),S_,P).astype('f4'); print('day shift share',(sh@w).round(2),'daily r with CHIRPS',(r.max(0)@w).round(2),'mean rain CPC %.2f CHIRPS %.2f mm/d'%(P.mean(0)@w,S_.mean(0)@w),flush=True); del x,X; gc.collect()
et=np.array(ret[i0:i0+nT]).astype('f4')
def slotvol(o): return np.stack([(o[:,:,s]*W[:,:,s2m[s],None]).sum((0,1))*1e-8 for s in range(NS)]).astype('f4')
def annual(v): dm=np.array([31,28.25,31,30,31,30,31,31,30,31,30,31]); return np.stack([sum(v[s] for s in range(NS) if s2m[s]==m)*dm[m]/sum(nd[s] for s in range(NS) if s2m[s]==m) for m in range(12)])
out={}
def go(n,E,Q,L,**k):
    t=time.time(); out[L,n]=slotvol(run(E,Q,et,P,mon,L=L,H=min(5,8-L),**k)); pickle.dump(out,open(D+'cpc.pkl','wb')); v=annual(out[L,n]).sum((0,2)); print(f'L{L} {n:14s} I {v[0]:7.1f} deficit {v[2]:6.2f} [{time.time()-t:.0f}s]',flush=True)
CE=mm('CE')
for L in range(6): go('No forecast',CE,CE,L,useP=False)
PP=np.stack([np.concatenate([P[h:],S_[nT-h:]*0]) for h in range(8)],1).astype('f4'); PE=mm('PE')
for L in range(6): go('Perfect',PE,PP,L)
del PP; gc.collect()
for n,t in (('aifs-single','AIFS'),('ifs','IFS')):
    E,Q=mm(n+'_E'),mm(n+'_P')
    for L in range(6): go(t,E,Q,L)
