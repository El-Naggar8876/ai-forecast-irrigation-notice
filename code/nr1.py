"""New rounds of the main experiment for the critical review: (1) climatological rain, (2) operational ensembles, (3) orders that can be withdrawn. Same cells, reference data and rules as e1.py."""
import sys; from e1 import *; from engine2 import simulate2
import gc
mm=lambda f:np.load(D+f'm_{f}.npy',mmap_mode='r')
def run2(E,P,et,p,mon,L=0,H=5,alpha=1.,amin=5.,useP=True,pf=.5,room=0.,LC=-1,HC=5):
    return np.stack([np.stack([simulate2(E,P,et,p,mon,np.full(N,r),k,L,H,alpha,amin,pf,NS,useP,room,0.,0.,LC,HC) for r in RAW]) for k in KCL]).astype(np.float32)
if __name__=='__main__':
    p=np.nan_to_num(pcp(Tt))[:nT]; et=RT[:nT]; CEm=mm('CE'); import e1; e1.CE=None; del CE; gc.collect()
    out=pickle.load(open(D+'nr1.pkl','rb')) if os.path.exists(D+'nr1.pkl') else {}; e0=pickle.load(open(D+'e1_chirps.pkl','rb')); e0.update({(k[1],k[2]):v for k,v in pickle.load(open(D+'e3.pkl','rb')).items() if k[0]=='main'})
    def go(name,L,E,P,**k):
        if (L,name) in out: return
        t=time.time(); out[L,name]=slotvol(run2(E,P,et,p,mon,L=L,H=min(5,8-L),**k)); pickle.dump(out,open(D+'nr1.pkl','wb')); pr(name,L,time.time()-t)
    def pr(name,L,s=0):
        a=annual(e0[L,'No forecast']).sum((0,2)); v=annual(out[L,name]).sum((0,2)); b=a[0]+a[2]; w=v[0]+v[2]; print(f'L{L} {name:28s} net {w:7.1f} saved {b-w:6.1f} km3 {100*(b-w)/b:5.2f}%  events {v[3]/a[3]:.2f} [{s:.0f}s]',flush=True)
    what=sys.argv[1]
    if what=='clim':
        cr=np.load(D+'clim_rain.npy'); CR=np.stack([cr[(T+pd.Timedelta(days=k)).dayofyear.values-1] for k in range(8)],1); print('clim rain mean',CR.mean()*365,'CHIRPS',p.mean()*365,flush=True)
        for L in (3,0,1,2,4,5): go('Climatological rain',L,CEm,CR)
    if what=='combo':      # average rain combined with a rain allowance and with withdrawal of orders
        cr=np.load(D+'clim_rain.npy'); CR=np.stack([cr[(T+pd.Timedelta(days=k)).dayofyear.values-1] for k in range(8)],1)
        for LC in (1,0): go(f'Climatological rain, withdrawn until {LC} d',3,CEm,CR,LC=LC)
        for L in (3,0): 
            for r in (10.,20.): go(f'Climatological rain + {r:.0f} mm room',L,CEm,CR,room=r)
        for L in (0,3): go('IFS + 10 mm room',L,mm('ifs_E'),mm('ifs_P'),room=10.)
        for L in (1,2,4,5): go('Climatological rain + 10 mm room',L,CEm,CR,room=10.)
    if what=='withdraw':
        for LC in (1,0):
            for nm,E,P,u in (('No forecast',CEm,CEm,False),('AIFS',mm('aifs-single_E'),mm('aifs-single_P'),True),('IFS',mm('ifs_E'),mm('ifs_P'),True)): go(f'{nm}, withdrawn until {LC} d',3,E,P,useP=u,LC=LC)
    if what=='ens':
        TH=np.array([1,5,10,20,25,50,100.])
        def mean_from_prob(q):
            """expected rain from exceedance probabilities: integral of P(rain>x); exponential shape between thresholds, exponential tail"""
            q=np.clip(q,0,1)
            s=.5*(np.minimum(1,q[0]*1.35)+q[0])*1.0            # 0-1 mm: P(>0) taken as 1.35 x P(>1), at most 1
            for j in range(6):
                a,b=np.maximum(q[j],1e-4),np.maximum(q[j+1],1e-4); r=np.log(a/b); s=s+(TH[j+1]-TH[j])*np.where(r>1e-3,(a-b)/np.maximum(r,1e-3),a)*(q[j]>0)
            return s+q[6]*30
        for m in sys.argv[2:]:
            F=np.full((nT,8,N),np.nan,np.float32)
            for i,d in enumerate(T):
                fn=D+f'ep/{m}_{d:%Y%m%d}.npy'
                if os.path.exists(fn): x=np.load(fn).astype(np.float32)/200.; F[i]=np.stack([mean_from_prob(x[k]) for k in range(8)])
            miss=[str(d)[:10] for i,d in enumerate(T) if np.isnan(F[i,0,0])]; print(m,'missing',len(miss),miss[-5:],flush=True); np.save(D+f'm_ens-{m}_P.npy',F)
    if what=='ens' or what=='ens2':
        P0=np.load(D+'clim_rain.npy'); CR=np.stack([P0[(T+pd.Timedelta(days=k)).dayofyear.values-1] for k in range(8)],1).astype(np.float32); s0=np.flatnonzero(T=='2025-07-02')[0]
        ok=np.arange(nT)>=s0
        def an(v):   # mean year from the months Aug 2025 - Nov 2026
            dm=np.array([31,28.25,31,30,31,30,31,31,30,31,30,31]); u=[s for s in range(NS) if s>=4]; return np.stack([sum(v[s] for s in u if s2m[s]==m)*dm[m]/sum(nd[s] for s in u if s2m[s]==m) for m in range(12)])
        o2=pickle.load(open(D+'nr2.pkl','rb')) if os.path.exists(D+'nr2.pkl') else {}
        def load_e(m):
            F=np.load(D+f'm_ens-{m}_P.npy'); F[:s0]=CR[:s0]
            for i in range(s0,nT):
                if np.isnan(F[i,0,0]): F[i,:7]=F[i-1,1:]; F[i,7]=CR[i,7]
            assert not np.isnan(F).any(); F[s0:]*=1.046; return F   # the mean derived from probabilities is 4.4% below the true mean of the 50 members (ens_check.py)
        TR=np.nan_to_num(pcp(Tt))
        for m in ('ref','AIFS','IFS','aifs-ens','ifs'):
            if m=='ref': X=None
            elif m in('AIFS','IFS'): X=np.array(mm({'AIFS':'aifs-single_P','IFS':'ifs_P'}[m]))
            else: X=load_e(m)
            if X is not None:
                w=W.sum((0,1,2)); sk=[]
                for k in (0,2,4,6):
                    f=X[s0:nT-8,k]; ob=TR[s0+k:nT-8+k]; a=f-f.mean(0); b=ob-ob.mean(0); r=(a*b).sum(0)/np.sqrt((a*a).sum(0)*(b*b).sum(0)+1e-9); sk.append((round(float(np.average(r,weights=w)),3),round(float(np.average(f.mean(0),weights=w)/np.average(ob.mean(0),weights=w)),2)))
                print(m,'correlation and mean ratio day 1,3,5,7',sk,flush=True)
            for L in (0,1,2,3,4,5):
                if m=='ref':
                    if (L,'No forecast') not in o2: o2[L,'No forecast']=slotvol(run2(CEm,CEm,et,p,mon,L=L,H=min(5,8-L),useP=False))
                    if (L,'Climatological rain') not in o2: o2[L,'Climatological rain']=slotvol(run2(CEm,CR,et,p,mon,L=L,H=min(5,8-L)))
                    if (L,'Perfect rain') not in o2: o2[L,'Perfect rain']=slotvol(run2(CEm,mm('PP'),et,p,mon,L=L,H=min(5,8-L)))
                elif (L,m) not in o2: o2[L,m]=slotvol(run2(CEm,X,et,p,mon,L=L,H=min(5,8-L)))   # climatological ET0 for all, so that only rain differs
                pickle.dump(o2,open(D+'nr2.tmp','wb')); os.replace(D+'nr2.tmp',D+'nr2.pkl')
        net=lambda k:(lambda a:a[0]+a[2])(an(o2[k]).sum((0,2)))
        b0=net((0,'No forecast'))
        for m in ('No forecast','Climatological rain','IFS','ifs','AIFS','aifs-ens','Perfect rain'):
            x=[net((L,m)) for L in range(6)]; b=[net((L,'No forecast')) for L in range(6)]; j=[L for L in range(6) if x[L]>b0]; Ls=5. if not j else (0. if j[0]==0 else j[0]-1+(b0-x[j[0]-1])/(x[j[0]]-x[j[0]-1])); print(f'{m:22s} net',np.round(x,1),'saved %',np.round([100*(1-u/v) for u,v in zip(x,b)],2),'L* %.1f'%Ls)
