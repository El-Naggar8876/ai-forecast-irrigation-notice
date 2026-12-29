"""Extra ordering delays (2, 4 days) and sensitivity tests on Experiment 1 (CHIRPS + WaPOR RET truth)."""
from e1 import *
import agg
PT=np.nan_to_num(pcp(Tt)); et=RT[:nT]; p=PT[:nT]
import e1,gc; del CE; e1.CE=None; gc.collect(); mm=lambda f:np.load(D+f'm_{f}.npy',mmap_mode='r'); CE,PE,PP=mm('CE'),mm('PE'),mm('PP'); A=(mm('aifs-single_E'),mm('aifs-single_P')); I=(mm('ifs_E'),mm('ifs_P'))
F={'No forecast':(CE,CE,dict(useP=False)),'Perfect':(PE,PP,{}),'AIFS':(A[0],A[1],{}),'IFS':(I[0],I[1],{}),'Leave 20 mm room':(CE,CE,dict(useP=False,room=20.)),'AIFS + 10 mm room':(A[0],A[1],dict(room=10.))}
out=pickle.load(open(D+'e3.pkl','rb')) if os.path.exists(D+'e3.pkl') else {}
def go(tag,name,L,et=et,p=p,EP=None,**k):
    if (tag,L,name) in out: return
    E,P,kw=F[name]; 
    if EP: E,P=EP
    H=k.pop('H',min(5,8-L)); kk={**kw,**k}; out[tag,L,name]=slotvol(run(E,P,et,p,mon,L=L,H=H,**kk)); pickle.dump(out,open(D+'e3.pkl','wb'))
    v=annual(out[tag,L,name]).sum((0,2)); print(f'{tag:14s} L{L} {name:18s} I {v[0]:7.1f} def {v[2]:.2f} ev {v[3]:.3f}',flush=True)
for L in (2,4):
    for n in F: go('main',n,L)
go('main10','Leave 20 mm room',0,room=1e9,amin=10.)
core=('No forecast','Perfect','AIFS','IFS')
for tag,kw in {'Kc x0.8':dict(kf=.8),'Kc x1.2':dict(kf=1.2),'p=0.35':dict(pf=.35),'p=0.65':dict(pf=.65),'min dose 15':dict(amin=15.),'horizon 3 d':dict(H=3)}.items():
    go(tag,'No forecast',0,**dict(kw)); 
    for n in core: go(tag,n,3,**dict(kw))
R0=agg.RAW.copy()
for f in (.7,1.3):
    agg.RAW=R0*f; go(f'RAW x{f}','No forecast',0); [go(f'RAW x{f}',n,3) for n in core]
agg.RAW=R0
loss=lambda x:x-.3*np.maximum(x-20,0)
def loss2(x): return loss(x)
go('runoff','No forecast',0,p=loss(p)); go('runoff','No forecast',3,p=loss(p)); go('runoff','Perfect',3,p=loss(p),EP=(PE,loss2(PP))); go('runoff','AIFS',3,p=loss(p),EP=(A[0],loss(A[1]))); go('runoff','IFS',3,p=loss(p),EP=(I[0],loss(I[1])))
for a in (.5,.75,1.25,1.5):
    for n in ('AIFS','IFS'): go(f'alpha {a}',n,3,alpha=a)
def late(X):
    l=X[:-1,7].copy(); X=np.array(X)
    for i in range(len(X)-1,0,-1): X[i,:7]=X[i-1,1:]; X[i,7]=l[i-1]
    return X
F.pop('Perfect'); del PE,PP
go('1-day-old run','AIFS',3,EP=(late(A[0]),late(A[1]))); go('1-day-old run','IFS',3,EP=(late(I[0]),late(I[1])))
