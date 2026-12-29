"""Runs added after the independent review of 29 December 2026.
sens: average rain in every setting of the sensitivity analysis, and soil water capacities of FAO-56 Table 19; turns: fixed seven-day turns; stages: growth stages and growing roots for three crops."""
import sys; from e1 import *; import agg,gc,e1
from engine3 import simulate3
mm=lambda f:np.load(D+f'm_{f}.npy',mmap_mode='r'); PT=np.nan_to_num(pcp(Tt)); et=RT[:nT]; p=PT[:nT]; del CE; e1.CE=None; gc.collect()
cr=np.load(D+'clim_rain.npy'); CR=np.stack([cr[(T+pd.Timedelta(days=k)).dayofyear.values-1] for k in range(8)],1).astype(np.float32)
F={'No forecast':lambda:(mm('CE'),mm('CE'),False),'Climatological rain':lambda:(mm('CE'),CR,True),'IFS':lambda:(mm('ifs_E'),mm('ifs_P'),True),'AIFS':lambda:(mm('aifs-single_E'),mm('aifs-single_P'),True),'Perfect':lambda:(mm('PE'),mm('PP'),True)}
fn=D+f'rev_{sys.argv[1]}.pkl'; out=pickle.load(open(fn,'rb')) if os.path.exists(fn) else {}
def save(): pickle.dump(out,open(fn+'.tmp','wb')); os.replace(fn+'.tmp',fn)
def show(k,v): a=v.sum((0,2)) if v.ndim==3 else v; print(k,'field irrigation %.1f deficit %.2f events %.2f'%(a[0]+a[2],a[2],a[3]),flush=True)
if sys.argv[1]=='sens':
    c='Climatological rain'; E,P,_=F[c]()
    def go(tag,L,**k):
        if (tag,L,c) in out: return
        H=k.pop('H',min(5,8-L)); pp=k.pop('p',p); PP=k.pop('P',P); out[tag,L,c]=slotvol(run(E,PP,et,pp,mon,L=L,H=H,**k)); save(); show((tag,L),annual(out[tag,L,c]))
    for tag,kw in {'Kc x0.8':dict(kf=.8),'Kc x1.2':dict(kf=1.2),'p=0.35':dict(pf=.35),'p=0.65':dict(pf=.65),'min dose 15':dict(amin=15.),'horizon 3 d':dict(H=3)}.items():
        for L in (3,0): go(tag,L,**dict(kw))
    R0=agg.RAW.copy()
    for f in (.7,1.3):
        agg.RAW=R0*f; [go(f'RAW x{f}',L) for L in (3,0)]
    agg.RAW=R0; loss=lambda x:x-.3*np.maximum(x-20,0)
    for L in (3,0): go('runoff',L,p=loss(p),P=loss(CR))
    for a in (.5,.75,1.25,1.5): go(f'alpha {a}',3,alpha=a)
    # soil water capacity after FAO-56 Table 19 (middle of the range of the matching textures, mm per m)
    A2={0:155,1:115,2:155,3:160,4:160,5:160,6:200,7:200}; aw=np.array([A2[min(max(s,0),7)] for s in agg.st],float); print('FAO-56 capacity, area mean %.0f against %.0f'%(np.average(aw,weights=C['aei_ha']),np.average(AWC,weights=C['aei_ha'])))
    ff=np.load(D+'wt.npz')['s']; W2=np.zeros_like(W)
    for cr_ in range(26):
        if cr_==2: continue
        r=np.clip(ZR[cr_]*PF[cr_]*aw,R0[0],R0[-1]); k=np.clip(np.searchsorted(R0,r,side='right')-1,0,len(R0)-2); w=(r-R0[k])/(R0[k+1]-R0[k]); j=min(np.searchsorted(KCL,KCS[cr_],side='right')-1,len(KCL)-2); u=(KCS[cr_]-KCL[j])/(KCL[j+1]-KCL[j])
        for m in range(12):
            a=C['crop'][cr_,m]*ff
            for jj,uu in ((j,1-u),(j+1,u)): np.add.at(W2[jj][:,m],(k,np.arange(N)),a*(1-w)*uu); np.add.at(W2[jj][:,m],(k+1,np.arange(N)),a*w*uu)
    e1.W=W2; globals()['W']=W2
    for L in (0,3):
        for n in F:
            if ('FAO-56 soil',L,n) in out or (L==0 and n in('AIFS','IFS')): continue
            E_,P_,u=F[n](); o=run(E_,P_,et,p,mon,L=L,H=5,useP=u); out['FAO-56 soil',L,n]=np.stack([(o[:,:,s]*W2[:,:,s2m[s],None]).sum((0,1))*1e-8 for s in range(NS)]).astype(np.float32); save(); show(('FAO-56 soil',L,n),annual(out['FAO-56 soil',L,n]))
if sys.argv[1]=='turns':
    one=np.ones((nT,N),np.uint8); ph=(np.arange(N)*2654435761%7).astype(np.int64)
    for turn in (7,10):
        for L in ((0,1) if turn==7 else ()):
            for n in F:
                if (turn,L,n) in out: continue
                E_,P_,u=F[n](); o=np.stack([np.stack([simulate3(E_,P_,et,p,mon,np.full((nT,N),r,np.float32),np.full((nT,N),k,np.float32),one,L,5,5.,.5,NS,u,turn,ph) for r in RAW]) for k in KCL]).astype(np.float32); out[turn,L,n]=slotvol(o); save(); show((turn,L,n),annual(out[turn,L,n]))
if sys.argv[1]=='stages':
    KS={'Wheat':((.3,1.15,.4),(.15,.25,.40,.20),0,1.2),'Maize':((.3,1.2,.6),(.20,.267,.333,.20),1,1.2),'Cotton':((.35,1.175,.6),(.17,.28,.30,.25),20,1.2)}
    dates=T; mth=T.month.values-1
    for cn,((a_,b_,e_),sh,ci_,zmax) in KS.items():
        zr,pf_=ZR[ci_],PF[ci_]; g=C['crop'][ci_]; mx=g.max(0); act=g>=.5*np.maximum(mx,1e-9)      # months with at least half of the largest monthly area
        ln=act.sum(0); st_=np.array([[act[m,i] and not act[(m-1)%12,i] for m in range(12)] for i in range(N)]); ok=(mx>50)&(ln>=3)&(ln<=9)&(st_.sum(1)==1); idx=np.flatnonzero(ok); s0=st_[idx].argmax(1); le=ln[idx]
        sea=np.zeros((nT,len(idx)),np.uint8); kc=np.zeros((nT,len(idx)),np.float32); rw=np.zeros((nT,len(idx)),np.float32); mid=np.zeros(len(idx))
        for j,i in enumerate(idx):
            for y in (2024,2025,2026):
                d0=pd.Timestamp(y,s0[j]+1,1); d1=d0+pd.DateOffset(months=int(le[j]))-pd.Timedelta(days=1)
                if d0<pd.Timestamp('2025-04-01') or d1>pd.Timestamp('2026-11-30'): continue
                i0_,i1_=(d0-T[0]).days,(d1-T[0]).days+1; n_=i1_-i0_; x=np.cumsum(np.array(sh)*n_); t=np.arange(n_)
                kc[i0_:i1_,j]=np.where(t<x[0],a_,np.where(t<x[1],a_+(b_-a_)*(t-x[0])/(x[1]-x[0]),np.where(t<x[2],b_,b_+(e_-b_)*(t-x[2])/(x[3]-x[2]))))
                z=.3+(zr-.3)*np.minimum(t/x[1],1); rw[i0_:i1_,j]=np.clip(z*pf_*AWC[i],10,None); sea[i0_:i1_,j]=1
        ar=mx[idx]*np.load(D+'wt.npz')['s'][idx]; has=sea.any(0); mon1=np.zeros(nT,int); ph=np.zeros(len(idx),np.int64); r={}
        kcm=(kc*sea).sum(0)/np.maximum(sea.sum(0),1); K2=np.where(sea>0,kcm,0).astype(np.float32); R2=np.repeat(np.clip(zr*pf_*AWC[idx],20,180)[None],nT,0).astype(np.float32); rw[rw==0]=20
        for lab,kk,rr in (('stages',kc,rw),('constant',K2,R2)):
            for n in F:
                E_,P_,u=F[n](); e_=np.ascontiguousarray(np.array(E_[:,:,:][:, :, idx])); q_=np.ascontiguousarray(np.array(P_[:, :, idx]))
                for L in (0,3): o=simulate3(e_,q_,np.ascontiguousarray(et[:,idx]),np.ascontiguousarray(p[:,idx]),mon1,rr,kk,sea,L,5,5.,pf_,1,u,0,ph)[0]; r[lab,L,n]=float(((o[0]+o[2])*ar).sum()); r[lab,L,n,'def']=float((o[2]*ar).sum())
                del e_,q_; gc.collect()
        out[cn]=r; save(); print(cn,'cells',int(has.sum()),'area Mha %.1f'%(ar[has].sum()/1e6))
        for lab in ('stages','constant'): print('  ',lab,'notice cost %.1f%%'%(100*(r[lab,3,'No forecast']/r[lab,0,'No forecast']-1)),{n:round(100*(1-r[lab,3,n]/r[lab,3,'No forecast']),1) for n in list(F)[1:]},'on demand',{n:round(100*(1-r[lab,0,n]/r[lab,0,'No forecast']),1) for n in list(F)[1:]},'deficit share AIFS %.2f%%'%(100*r[lab,3,'AIFS','def']/r[lab,3,'AIFS']),flush=True)
