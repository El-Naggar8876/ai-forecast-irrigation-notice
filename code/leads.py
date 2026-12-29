"""Lead of the AI forecast over average rain for each form of delivery, on the grid and at the gauges, and withdrawal compared with on-demand delivery. Intervals as in stats5.py."""
from paths import *
exec(open(HERE+'stats5.py').read().split('# main ---')[0]); W1,W0=', withdrawn until 1 d',', withdrawn until 0 d'
raw=pickle.load(open(D+'e1_chirps.pkl','rb')); r3={k[1:]:v for k,v in net(pickle.load(open(D+'e3.pkl','rb'))).items() if k[0]=='main'}; n1=P(open(D+'nr1.pkl','rb')); t=P(open(D+'rev_turns.pkl','rb'))
B={}; [B.update({k:v for k,v in red(q).items() if k not in B}) for q in (raw,n1)]; B.update({(L,f'T{L} '+n):v for (L,n),v in red({(k[1],k[2]):v for k,v in t.items() if k[0]==7}).items()}); M=X(B,allw); o={}
lead=lambda L,s='',p='',a='AIFS',b=c:100*(M.tot(L,p+b+s)-M.tot(L,p+a+s))/M.tot(L,p+'No forecast')
G_={'on demand':lead(0),'final 1 d':lead(1),'final 3 d':lead(3),'final 5 d':lead(5),'withdraw 1 d':lead(3,W1),'withdraw 0 d':lead(3,W0),'turn 1 d':lead(1,p='T1 '),'turn 0 d':lead(0,p='T0 ')}
o['grid']={k:M.q(v) for k,v in G_.items()}; o['grid diff']={f'{a} - {b}':M.q(G_[a]-G_[b]) for a,b in (('final 3 d','on demand'),('final 3 d','withdraw 1 d'),('on demand','withdraw 1 d'),('turn 1 d','final 3 d'),('turn 1 d','final 1 d'))}
o['withdraw vs on demand']={n:M.q(100*(M.tot(3,n+W1)/M.tot(0,n)-1)) for n in ('No forecast',c,'AIFS')}; o['deficit withdraw']={n:float(annual(n1[3,n+W1])[:,2].sum()) for n in (c,'AIFS')}
import pandas as pd; g=P(open(D+'gauge3.pkl','rb')); d=g['d']; v=g['valid'].T; w=1/v.sum(0); b2=(np.floor(d.lat/2)*1000+np.floor(d.lon/2)).astype(int).values; _,i2=np.unique(b2,return_inverse=True); w=w/np.bincount(i2)[i2]; b10=(np.floor(d.lat/10)*1000+np.floor(d.lon/10)).astype(int).values; u,k=np.unique(b10,return_inverse=True)
r=np.random.default_rng(1); BB=[(np.ones(len(u)),np.ones(NS))]+[(np.bincount(r.integers(0,len(u),len(u)),minlength=len(u)),np.bincount(r.integers(0,NS,NS),minlength=NS)) for _ in range(NBOOT)]
def tot(x): K=np.stack([np.bincount(k,x[s]*w,minlength=len(u)) for s in range(NS)]); return np.array([tt@K@s for s,tt in BB])
q=X.q; A='Average rain'; Z=g['M']; TT={x:tot(Z[x]) for x in Z if x[0] in (0,1,3,5,'wd','turn')}; L_=lambda x:100*(TT[x,A]-TT[x,'AIFS'])/TT[3 if x=='wd' else x,'No forecast']
o['gauges']={n:q(L_(x)) for n,x in (('on demand',0),('final 1 d',1),('final 3 d',3),('final 5 d',5),('withdraw 1 d','wd'),('turn 1 d','turn'))}; o['gauges withdraw vs on demand']={n:q(100*(TT['wd',n]/TT[0,n]-1)) for n in ('No forecast',A,'AIFS')}
o['share of AI saving']={L:float((M.tot(L,'No forecast')-M.tot(L,c))[0]/(M.tot(L,'No forecast')-M.tot(L,'AIFS'))[0]) for L in (0,3,5)}
json.dump(o,open(OUT+'lead_over_average_rain.json','w'),indent=1); [print(a,{x:np.round(y,2) for x,y in b_.items()}) for a,b_ in o.items()]
