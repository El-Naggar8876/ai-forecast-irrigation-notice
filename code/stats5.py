"""All global and gauge numbers of the paper. Intervals: bootstrap that resamples blocks of 10 degrees and months together (1,000 samples)."""
from paths import *
from post import *
P=pickle.load; J=OUT+''; c='Climatological rain'; F={}; NBOOT=1000
b10=(np.floor(lat/10)*1000+np.floor(lon/10)).astype(int); u,ib=np.unique(b10,return_inverse=True); nb=len(u); bl=lambda x:np.bincount(ib,x,minlength=nb); print('blocks',nb)
dm=np.array([31,28.25,31,30,31,30,31,31,30,31,30,31])
def weights_of(slots): 
    m=[s2m[s] for s in slots]; tot={k:sum(nd[s] for s in slots if s2m[s]==k) for k in set(m)}; return np.array([dm[k]/tot[k] for k in m])
def cross(ref,v):
    if v[0]>ref: return 0.
    for i in range(len(v)-1):
        if v[i]<=ref<v[i+1]: return i+(ref-v[i])/(v[i+1]-v[i])
    return float(len(v)-1)
class X:
    """B[(L,name)] = [months, blocks]"""
    def __init__(s,B,w,LL=None,seed=11,Lx=None):
        s.B=B; s.w=w; nm=len(w); rg=np.random.default_rng(seed); k=next(iter(B.values())).shape[1]; s.t=np.stack([np.ones(nm)]+[np.bincount(rg.integers(0,nm,nm),minlength=nm) for _ in range(NBOOT)]); s.sp=np.stack([np.ones(k)]+[np.bincount(rg.integers(0,k,k),minlength=k) for _ in range(NBOOT)]); s.I={}; s.Lx=Lx
    def tot(s,L,n):
        if (L,n) not in s.I: s.I[L,n]=np.einsum('bm,m,mk,bk->b',s.t,s.w,s.B[L,n].astype(float),s.sp,optimize=True)
        return s.I[L,n]
    q=staticmethod(lambda v:[float(v[0]),*map(float,np.percentile(v[1:],[2.5,97.5]))])
    def pct(s,L,n,ref='No forecast',Lr=None): r=s.tot(L if Lr is None else Lr,ref); return s.q(100*(r-s.tot(L,n))/r)
    def diff(s,L,a,b): return s.q(100*(s.tot(L,b)-s.tot(L,a))/s.tot(L,'No forecast'))      # saving of a minus saving of b, % of irrigation without forecast
    def km(s,L,a,b): return s.q(s.tot(L,b)-s.tot(L,a))
    def lst(s,n,rn='No forecast',Ls=range(6)):
        V=np.stack([s.tot(L,n) for L in Ls]); r=s.tot(0,rn); return np.array([np.interp(cross(r[i],V[:,i]),range(len(list(Ls))),list(Ls)) for i in range(V.shape[1])])
    def cap(s,L,n,per='Perfect'): return s.q(100*(s.tot(L,'No forecast')-s.tot(L,n))/(s.tot(L,'No forecast')-s.tot(L,per)))
    def notice(s,n,L=3): return s.q(s.tot(L,n)-s.tot(0,n)),s.q(100*(s.tot(L,n)/s.tot(0,n)-1))
def red(d,keys=None): return {k:np.stack([bl(v[s,0]+v[s,2]) for s in range(v.shape[0])]) for k,v in d.items() if keys is None or k in keys}
allw=weights_of(range(NS)); N4=('No forecast',c,'IFS','AIFS','Perfect')
# main ------------------------------------------------------------------
raw=pickle.load(open(D+'e1_chirps.pkl','rb')); B=red(raw); r3={(k[1],k[2]):v for k,v in P(open(D+'e3.pkl','rb')).items() if k[0]=='main'}; B.update(red(r3)); n1=P(open(D+'nr1.pkl','rb')); B.update(red(n1)); 
ev=lambda L,n:float(annual((raw if (L,n) in raw else n1 if (L,n) in n1 else r3)[L,n])[:,3].sum()); de=lambda L,n:float(annual((raw if (L,n) in raw else n1 if (L,n) in n1 else r3)[L,n])[:,2].sum())
M=X(B,allw); F['main']={}; m=F['main']
for L in range(6):
    for n in N4: m[f'I|{n}|{L}']=M.q(M.tot(L,n)); m[f'def|{n}|{L}']=de(L,n)
    for n in N4[1:]: m[f'pct|{n}|{L}']=M.pct(L,n); m[f'cap|{n}|{L}']=M.cap(L,n); m[f'ev|{n}|{L}']=100*(ev(L,n)/ev(L,'No forecast')-1)
    for a,b in (('AIFS','IFS'),('AIFS',c),('IFS',c)): m[f'd|{a}-{b}|{L}']=M.diff(L,a,b); m[f'km|{a}-{b}|{L}']=M.km(L,a,b)
for r,lab in (('No forecast','zero'),(c,'avg')):
    V={n:M.lst(n,r) for n in N4[1:4]}; [m.__setitem__(f'L*|{lab}|{n}',M.q(V[n])) for n in V]; m[f'L*|{lab}|AIFS-IFS']=M.q(V['AIFS']-V['IFS'])
for n in N4:
    for L in (1,3,5): m[f'cost|{n}|{L}']=[*M.notice(n,L)]
for n in [k for (L,k) in B if L==3 and k not in N4]: m[f'pct|{n}|3']=M.pct(3,n); m[f'ev|{n}|3']=100*(ev(3,n)/ev(3,'No forecast')-1); m[f'def|{n}|3']=de(3,n); m[f'I|{n}|3']=M.q(M.tot(3,n))
for n in [k for (L,k) in B if L==0 and k not in N4]: m[f'pct|{n}|0']=M.pct(0,n); m[f'ev|{n}|0']=100*(ev(0,n)/ev(0,'No forecast')-1); m[f'def|{n}|0']=de(0,n)
W1,W0=', withdrawn until 1 d',', withdrawn until 0 d'
for w_ in (W1,W0):
    for a,b in (('AIFS',c),('IFS',c),('AIFS','No forecast'),(c,'No forecast'),('AIFS','IFS')): m[f'd|{a}-{b}{w_}']=M.diff(3,a+w_,b+w_)
for a in ('AIFS','IFS'): m[f'd|{a}-avg + 10 mm']=M.diff(3,a+' + 10 mm room',c+' + 10 mm room')
m['wd-vs-ondemand avg']=M.q(100*(M.tot(3,c+W1)/M.tot(0,c)-1)); m['wd-vs-ondemand ai']=M.q(100*(M.tot(3,'AIFS'+W1)/M.tot(0,c)-1))
F['monthly']={n:[float(B[3,n][s].sum()) for s in range(NS)] for n in N4}
for lab,sl in (('2025',range(0,8)),('2026',range(12,20))):
    Y=X({k:v[list(sl)] for k,v in B.items() if k[1] in N4},np.ones(8)); F['y'+lab]={**{f'pct|{n}':Y.pct(3,n) for n in N4[1:]},**{f'd|{a}-{b}':Y.diff(3,a,b) for a,b in (('AIFS','IFS'),('AIFS',c),('IFS',c))},**{f'L*|{l}|{n}':Y.q(Y.lst(n,r)) for l,r in (('zero','No forecast'),('avg',c)) for n in N4[1:4] if not (l=='avg' and n==c)}}
F['better months']=dict(IFS=int(sum(B[3,'AIFS'][s].sum()<B[3,'IFS'][s].sum() for s in range(NS))),avg=int(sum(B[3,'AIFS'][s].sum()<B[3,c][s].sum() for s in range(NS))))
for L in (0,3): 
    for n in N4: a=annual((raw if (L,n) in raw else n1)[L,n]).sum((0,2)); F.setdefault('balance',{})[f'{n}|{L}']=dict(applied=float(a[0]),perc=float(a[1]),deficit=float(a[2]))
# climate classes and countries
A3={(L,n):(lambda a:(a[:,0]+a[:,2]).sum(0))(annual((raw if (L,n) in raw else n1)[L,n])) for L in (0,3) for n in N4}; A3w={n:(lambda a:(a[:,0]+a[:,2]).sum(0))(annual(n1[3,n+W1])) for n in ('No forecast',c,'AIFS')}
F['class']={}
def sel(z):
    k0=np.bincount(ib,z,minlength=nb)>0; return k0
for lab,arr,keys in (('class',cls,('Hyper-arid','Arid','Semi-arid','Dry sub-humid','Humid')),('country',nm,('India','China','United States of America','Pakistan','Egypt','Iran','Turkey','Spain','Australia','Brazil','Mexico','Indonesia','Bangladesh','Italy','France','Uzbekistan'))):
    F[lab]={}
    for k in keys:
        z=arr==k; f=np.where(z,1.,0.); Bk={(L,n):np.stack([bl((( raw if (L,n) in raw else n1)[L,n][s,0]+(raw if (L,n) in raw else n1)[L,n][s,2])*f) for s in range(NS)]) for L in (3,) for n in N4}; Y=X(Bk,allw); b0=A3[3,'No forecast'][z].sum(); F[lab][k]=dict(share=float(100*b0/A3[3,'No forecast'].sum()),**{f'pct|{n}':Y.pct(3,n) for n in N4[1:]},**{f'd|{a}-{b}':Y.diff(3,a,b) for a,b in (('AIFS','IFS'),('AIFS',c))},km={n:float(b0-A3[3,n][z].sum()) for n in N4[1:]},p0=float(100*(1-A3[0,'Perfect'][z].sum()/A3[0,'No forecast'][z].sum())),wd_avg=float(100*(1-A3w[c][z].sum()/b0)),wd_ai=float(100*(1-A3w['AIFS'][z].sum()/b0)),wd_no=float(100*(1-A3w['No forecast'][z].sum()/b0)))
np.savez(J+'grid_cells.npz',**{f"{k}{L}":A3[L,n].astype(np.float32) for L in (0,3) for k,n in (('nf','No forecast'),('avg',c),('ifs','IFS'),('aifs','AIFS'),('per','Perfect'))},wdavg=A3w[c].astype(np.float32),wdai=A3w['AIFS'].astype(np.float32),wdno=A3w['No forecast'].astype(np.float32))
del raw,r3,n1; gc.collect()
import json as js
er=P(open(D+'e1_era5.pkl','rb'))
# other references ------------------------------------------------------
Y=X(red(er),allw); F['era5']={**{f'pct|{n}|3':Y.pct(3,n) for n in N4[1:]},**{f'cap|{n}|3':Y.cap(3,n) for n in N4[1:4]},'d|AIFS-IFS':Y.diff(3,'AIFS','IFS'),'d|AIFS-avg':Y.diff(3,'AIFS',c),'I0':Y.q(Y.tot(0,'No forecast')),'I0avg':Y.q(Y.tot(0,c)),'I3':{n:float(Y.tot(3,n)[0]) for n in N4}}; del er
def full(d,w,per='Perfect',names=None,Ls=range(6)):
    Y=X(red(d) if next(iter(d.values())).ndim==3 else d,w); o={}
    for n in names: o[n]=dict(pct=Y.pct(3,n),pct0=Y.pct(0,n),cap=Y.cap(3,n,per),zero=Y.q(Y.lst(n,'No forecast',Ls)),avg=Y.q(Y.lst(n,c,Ls)) if n!=c else None,d_avg=Y.diff(3,n,c))
    for a in names:
        for b in names:
            if a<b: o[f'{a}-{b}']=dict(d=Y.diff(3,a,b),L=Y.q(Y.lst(a,'No forecast',Ls)-Y.lst(b,'No forecast',Ls)))
    return o,Y
F['cpc'],_=full(P(open(D+'cpc.pkl','rb')),allw,names=(c,'IFS','AIFS')); gc.collect()
n2=P(open(D+'nr2.pkl','rb')); sl=list(range(4,NS)); F['ens'],_=full({k:np.stack([bl(v[s,0]+v[s,2]) for s in sl]) for k,v in n2.items()},weights_of(sl),'Perfect rain',(c,'IFS','ifs','AIFS','aifs-ens')); del n2; gc.collect()
e2=P(open(D+'e2.pkl','rb'))
for y in (2020,2022): nn=sorted({k[2] for k in e2 if k[0]==y and k[2] not in('No forecast','Perfect rain') and 'room' not in k[2]}); F[str(y)],_=full({(k[1],k[2]):np.stack([bl(v[s,0]+v[s,2]) for s in range(12)]) for k,v in e2.items() if k[0]==y},np.ones(12),'Perfect rain',nn,(0,1,3,5)); print(y,nn)
del e2; gc.collect()
# turns, sensitivity -----------------------------------------------------
t=P(open(D+'rev_turns.pkl','rb'))
for L in (0,1): Y=X(red({(k[1],k[2]):v for k,v in t.items() if k[0]==7}),allw); F[f'turn{L}']={**{f'pct|{n}':Y.pct(L,n) for n in N4[1:]},**{f'd|{a}-{b}':Y.diff(L,a,b) for a,b in (('AIFS','IFS'),('AIFS',c),('IFS',c))},'I':{n:float(Y.tot(L,n)[0]) for n in N4},'def':{n:float(annual(t[7,L,n])[:,2].sum()) for n in N4}}
del t; e3=P(open(D+'e3.pkl','rb')); rs=P(open(D+'rev_sens.pkl','rb')); tn=lambda v:float((lambda a:a[0]+a[2])(annual(v).sum((0,2)))); S_={}
for k,v in {**e3,**rs}.items():
    if not k[0].startswith('main'): S_['|'.join(map(str,k))]=tn(v)
F['sens']=S_; json.dump(F,open(J+'grid_statistics.json','w'),indent=1)
def show(d,p=''):
    for k,v in d.items():
        if isinstance(v,dict): show(v,p+k+' :: ')
        elif isinstance(v,(list,tuple)) and v and not isinstance(v[0],(list,tuple)): print(p+k,np.round(v,2).tolist())
        else: print(p+k,v if not isinstance(v,float) else round(v,2))
show(F)
