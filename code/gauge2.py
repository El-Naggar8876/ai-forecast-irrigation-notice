"""Point-scale check at open rain gauges on all continents. Rain that falls = what the gauge recorded; decisions use the archived forecasts.
Sources: NOAA GHCN-Daily (files by year, Dec 2026) and NOAA GHCN-hourly (synoptic reports, daily totals; omitted amounts read as zero when a report exists)."""
from paths import *
import sys,gc
from agg import *; import pickle
T=pd.date_range('2025-03-01','2026-12-08'); nT=len(T); Tt=pd.date_range('2025-03-01','2026-12-15'); i0=RD.get_loc(T[0]); mm=lambda f:np.load(D+f'm_{f}.npy',mmap_mode='r')
mon=((T.year-2025)*12+T.month-4).values.copy(); mon[(T<'2025-04-01')|(T>'2026-11-30')]=-1; NS=mon.max()+1
A=np.load(D+'ghcnd2.npz',allow_pickle=True); B=np.load(D+'ghcnh_win.npz'); k=pd.read_csv(OUT+'ghcnh_stations.csv'); k=k[k.ISO_CODE!='US'].reset_index(drop=True)
days=pd.date_range('2025-01-01','2026-12-31'); j0=days.get_loc(T[0]); PC=np.nan_to_num(pcp(Tt))[:nT]
def screen(X,cell,shifts):
    """X [shift,station,nT] candidate daily series -> best series by correlation with CHIRPS, and quality numbers"""
    out=[]; best=np.zeros(len(cell),int)
    for s in range(len(cell)):
        y=PC[:,cell[s]]; q=(-9,)
        for a in range(X.shape[0]):
            x=X[a,s]; m=~np.isnan(x)
            if m.sum()<250 or np.nansum(x)<20: continue
            r=np.corrcoef(np.minimum(x[m],60),np.minimum(y[m],60))[0,1]
            if r>q[0]: q=(r,a,x[m].sum()/max(y[m].sum(),1),m.sum()); best[s]=a
        out.append(q if len(q)>1 else (np.nan,0,np.nan,0))
    return best,np.array(out,float)
XA=np.stack([A['X'][:,j0+s:j0+s+nT] for s in (0,1)]); bA,qA=screen(XA,A['cell'],(0,1)); P1=XA[bA,np.arange(len(bA))]
XB=B['o'][:,:,j0:j0+nT].transpose(1,0,2); bB,qB=screen(XB,k.cell.values,None); P2=XB[bB,np.arange(len(bB))]
cc=pd.read_csv(D+'../data/ghcnh-list.csv',dtype=str)[['GHCN_ID','ISO_CODE']]
fips=dict(US='US',AS='AU',CA='CA',NL='NL',GM='DE',SP='ES',FR='FR',SW='SE',RO='RO',UK='GB',SZ='CH',RQ='PR',NO='NO',AU='AT',JA='JP')
df=pd.concat([pd.DataFrame(dict(id=A['id'],iso=[fips.get(s[:2],s[:2]) for s in A['id']],lat=A['lat'],lon=A['lon'],cell=A['cell'],r=qA[:,0],rat=qA[:,2],src='daily',row=np.arange(len(bA)))),
              pd.DataFrame(dict(id=k.GHCN_ID,iso=k.ISO_CODE,lat=k.lat,lon=k.lon,cell=k.cell,r=qB[:,0],rat=qB[:,2],src='hourly',row=np.arange(len(bB))))],ignore_index=True)
P=np.concatenate([P1,P2]); ok=~np.isnan(P); cm=np.stack([ok[:,mon==m].mean(1) for m in range(NS)],1); valid=cm>=.9; df['nm']=valid.sum(1); df['n0']=len(df)
use=(df.nm>=10)&(df.r>.2)&df.rat.between(.5,2)&(C['aei'][df.cell]>=.02)
# drop hourly station when a daily gauge lies within 0.05 deg
key=set(zip((df.lat[use&(df.src=='daily')]*20).round(),(df.lon[use&(df.src=='daily')]*20).round())); dup=np.array([s=='hourly' and any((round(a*20)+i,round(b*20)+j) in key for i in(-1,0,1) for j in(-1,0,1)) for a,b,s in zip(df.lat,df.lon,df.src)]); use=(use&~dup).values
print('candidates',len(df),'with >=10 good months',int((df.nm>=10).sum()),'kept',use.sum(),flush=True)
d=df[use].reset_index(drop=True); P=P[use]; valid=valid[use]; c=d.cell.values; sat=PC[:,c].T; P=np.where(np.isnan(P),sat,P).astype(np.float32).T
order=np.argsort(c,kind='stable'); uc,inv=np.unique(c,return_inverse=True)
et=np.array(ret[i0:i0+nT])[:,c].astype(np.float32)
def pick(name): 
    a=np.array(mm(name)[:,:,uc]); return a[:,:,inv]
def f8(x): return np.stack([np.concatenate([x[j:],np.zeros((j,x.shape[1]),x.dtype)]) for j in range(8)],1)
def sim(E,Pf,L,useP=True,room=0.):
    o=np.stack([simulate(np.ascontiguousarray(E),np.ascontiguousarray(Pf),et,P,mon,np.full(len(c),r),.85,L,min(5,8-L),1.,5.,.5,NS,useP,room) for r in (40.,90.)]).mean(0) # [month,var,station]
    return (o*valid.T[:,None]).sum(0)
R={}; Ce=pick('CE')
for L in range(6):
    R[L,'No forecast']=sim(Ce,Ce,L,False); R[L,'Leave 20 mm room']=sim(Ce,Ce,L,False,20.)
del Ce; gc.collect(); E=f8(et); Q=f8(P)
for L in range(6): R[L,'Perfect']=sim(E,Q,L)
del E,Q; gc.collect()
for n,t in (('aifs-single','AIFS'),('ifs','IFS')):
    E,Q=pick(n+'_E'),pick(n+'_P')
    for L in range(6): R[L,t]=sim(E,Q,L)
    if t=='AIFS':
        for L in (0,3,5): R[L,'AIFS + 10 mm room']=sim(E,Q,L,True,10.)
    del E,Q; gc.collect(); print(t,flush=True)
pickle.dump(dict(R=R,d=d,months=valid.sum(1)),open(D+'gauge2.pkl','wb')); print('saved')
