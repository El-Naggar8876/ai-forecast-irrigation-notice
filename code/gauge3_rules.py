"""Ordering rules at the rain gauges: withdrawal until the day before delivery, fixed seven-day turns and a 10 mm allowance."""
from paths import *
src=open(HERE+'gauge2.py').read(); exec(src[:src.index("R={}; Ce=pick('CE')")]); from engine2 import simulate2; from engine3 import simulate3
g=pickle.load(open(D+'gauge3.pkl','rb')); assert (g['d'].id.values==d.id.values).all(); VT=valid.T; M=g['M']; n_=len(c); one=np.ones((nT,n_),np.uint8); ph=(np.arange(n_)*2654435761%7).astype(np.int64)
def fin(o): o=np.stack(o).mean(0); return ((o[:,0]+o[:,2])*VT).astype(np.float32)
wd=lambda E,Pf,u:fin([simulate2(E,Pf,et,P,mon,np.full(n_,r),.85,3,5,1.,5.,.5,NS,u,0.,0.,0.,1,5) for r in (40.,90.)])
tu=lambda E,Pf,u:fin([simulate3(E,Pf,et,P,mon,np.full((nT,n_),r,np.float32),np.full((nT,n_),.85,np.float32),one,1,5,5.,.5,NS,u,7,ph) for r in (40.,90.)])
al=lambda E,Pf,u:fin([simulate(E,Pf,et,P,mon,np.full(n_,r),.85,3,5,1.,5.,.5,NS,u,10.) for r in (40.,90.)])
Ce=np.ascontiguousarray(pick('CE')); cr=np.load(D+'clim_rain.npy')[:,c]; CR=np.stack([cr[(T+pd.Timedelta(days=k)).dayofyear.values-1] for k in range(8)],1).astype(np.float32)
def go(n,E,Q,u): E,Q=np.ascontiguousarray(E),np.ascontiguousarray(Q); M['wd',n]=wd(E,Q,u); M['turn',n]=tu(E,Q,u); M['room',n]=al(E,Q,u)
go('No forecast',Ce,Ce,False); go('Average rain',Ce,CR,True); del Ce,CR; gc.collect(); go('Perfect',f8(et),f8(P),True); gc.collect()
for n,t in (('aifs-single','AIFS'),('ifs','IFS')): go(t,pick(n+'_E'),pick(n+'_P'),True); gc.collect()
pickle.dump(g,open(D+'gauge3.pkl','wb'))
b2=(np.floor(d.lat/2)*1000+np.floor(d.lon/2)).astype(int).values; _,i2=np.unique(b2,return_inverse=True); w=1/np.bincount(i2)[i2]/valid.sum(1); b10=(np.floor(d.lat/10)*1000+np.floor(d.lon/10)).astype(int).values; u,k=np.unique(b10,return_inverse=True); K={q:np.stack([np.bincount(k,v[s]*w) for s in range(NS)]) for q,v in M.items()}
r=np.random.default_rng(1); W_=[(np.ones(len(u)),np.ones(NS))]+[(np.bincount(r.integers(0,len(u),len(u)),minlength=len(u)),np.bincount(r.integers(0,NS,NS),minlength=NS)) for _ in range(1000)]; out={}
for rule,ref in (('final',(3,'No forecast')),('wd',(3,'No forecast')),('turn',('turn','No forecast')),('room',(3,'No forecast'))):
    key=lambda n:(3,n) if rule=='final' else (rule,n); X_={n:np.array([t@K[key(n)]@s for s,t in W_]) for n in ('No forecast','Average rain','IFS','AIFS','Perfect')}; b=np.array([t@K[ref]@s for s,t in W_]); q=lambda v:[float(v[0]),*map(float,np.percentile(v[1:],[2.5,97.5]))]
    o={n:q(100*(1-v/b)) for n,v in X_.items()}; o['AIFS-avg']=q(100*(X_['Average rain']-X_['AIFS'])/b); o['AIFS-IFS']=q(100*(X_['IFS']-X_['AIFS'])/b); o['avg-none']=q(100*(X_['No forecast']-X_['Average rain'])/b); out[rule]=o; print(rule,{a:np.round(v,1).tolist() for a,v in o.items()})
json=__import__('json'); json.dump(out,open(OUT+'gauge_ordering_rules.json','w'),indent=1)
