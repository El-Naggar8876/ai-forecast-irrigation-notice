"""Field replays: mean over ten starting depletions, with and without the two shallow-rooted seasons, resampled by site and year. Uses the engine rules of field_run.py."""
from paths import *
from field_run import *
import numba as nb,inspect,engine
es=inspect.getsource(engine).replace('raw[n]*0.5','raw[n]*start').replace('useP,room=0.0)','useP,room=0.0,start=0.5)').replace('cache=True','cache=False'); ns={}; exec(es,ns); sim0=ns['simulate']
def simd(s,Q,L,useP,perfectE,start):
    n=len(s['days']); e=s['etc'].astype('f4'); E=(np.stack([np.r_[e[k:],np.full(k,e[-1])] for k in range(8)],1) if perfectE else exp_et(e)).astype('f4'); Q=np.nan_to_num(Q).astype('f4')
    return sim0(np.ascontiguousarray(E[:,:,None]),np.ascontiguousarray(Q[:,:,None]),e[:,None],s['rain'].astype('f4')[:,None],np.zeros(n,int),np.array([s['raw']]),1.,L,min(5,8-L),1.,5.,.5,1,useP,0.,start)[0,:,0]
ST=np.linspace(0,.9,10); rows=[]
for s in S:
    P=np.stack([np.r_[s['rain'][k:],np.zeros(k)] for k in range(8)],1); A,Ph=fc(s,'AI'),fc(s,'Physics'); r=dict(site=s['site'],crop=s['crop'],year=str(s['year']),plot=s['plot'],aicov=(~np.isnan(A[:,0])).mean(),irr=150. if s['crop']=='barley' else s['irr'].sum(),raw=s['raw'],n=len(P),rain=s['rain'].sum(),etc=s['etc'].sum()); r['act_def']=applied(s,s['irr'])[1]
    for L in range(6):
        for nm,Q,u,pe in (('No forecast',P*0,False,False),('Perfect',P,True,True),('AI',A,True,False),('Physics',Ph,True,False),('Average',avg(s),True,False)):
            v=[simd(s,Q,L,u,pe,x) for x in ST]; r[f'{nm}|{L}']=np.mean([s['etc'].sum()-s['rain'].sum()+o[1]+x*0 for o,x in zip(v,ST)]); r[f'{nm}|{L}|app']=np.mean([o[0] for o in v]); r[f'{nm}|{L}|sd']=np.std([o[1] for o in v])
    rows.append(r)
R=pd.DataFrame(rows); R.to_csv(OUT+'field_seasons.csv',index=False); g=R.groupby(['site','crop','year'],sort=False).mean(numeric_only=True); print(g[['rain','etc','raw','irr','act_def','No forecast|0','No forecast|3','No forecast|3|app','Perfect|3','AI|3','Physics|3','Average|3','aicov']].round(0).to_string())
h=g[g.aicov>.7]; sy=pd.Series([a[:12]+('' if 'Massey' not in a and 'Hawke' not in a else '')+str(y)[-2:] for a,c,y in h.index]); print(list(sy)); import json; out={}
def tab(h,lab,B=4000):
    k0=[f'{a[:8]}{str(y)[-2:]}' for a,c,y in h.index]; u,ix=np.unique(k0,return_inverse=True); rng=np.random.default_rng(4); N_={}
    f=lambda w,n,L=3:100*(1-(h[f'{n}|{L}'].values*w).sum()/(h[f'No forecast|{L}'].values*w).sum()); pen=lambda w:100*((h['No forecast|3'].values*w).sum()/(h['No forecast|0'].values*w).sum()-1)
    W_=[np.bincount(rng.integers(0,len(u),len(u)),minlength=len(u))[ix] for _ in range(B)]; W_=[w for w in W_ if w.sum()>0]; o=np.ones(len(h)); r={}
    for n in ('AI','Physics','Average','Perfect'): r[n]=[f(o,n),*np.percentile([f(w,n) for w in W_],[2.5,97.5])]; r[n+'0']=f(o,n,0)
    r['AI-Physics']=[f(o,'AI')-f(o,'Physics'),*np.percentile([f(w,'AI')-f(w,'Physics') for w in W_],[2.5,97.5])]; r['AI-Average']=[f(o,'AI')-f(o,'Average'),*np.percentile([f(w,'AI')-f(w,'Average') for w in W_],[2.5,97.5])]; r['notice']=[pen(o),*np.percentile([pen(w) for w in W_],[2.5,97.5])]; r['n']=len(h); r['clusters']=len(u); out[lab]=r; print(lab,len(h),'site-years',len(u),{k:np.round(v,1).tolist() if not isinstance(v,int) else v for k,v in r.items()})
tab(h,'eight'); tab(h[~h.index.get_level_values('crop').isin(['almond','potato'])],'without almond and potato'); tab(g,'twelve'); tab(h[~h.index.get_level_values('year').isin(['PEA17','MAIZE17','SWEETCORN17'])],'independent')
json.dump({k:{a:(list(map(float,b)) if not isinstance(b,(int,float)) else float(b)) for a,b in v.items()} for k,v in out.items()},open(OUT+'field_statistics.json','w'),indent=1)
