"""Engine with three options added: cap = storage above the target level (bunded rice field), loss = constant daily percolation (rice), LC = last day on which an order can still be withdrawn (LC days before delivery; LC=L means no withdrawal)."""
import numpy as np, numba as nb
@nb.njit(fastmath=True)
def order(E,P,kc,alpha,useP,L,H,K,t,n,D0,q,R,cap,loss,amin,room):
    d=max(-cap,D0-q[t]) if L>0 else D0
    for j in range(L):
        if j>0: d=max(-cap,d-q[t+j])
        d=max(-cap,d+kc*E[t,j,n]+loss-(alpha*P[t,j,n] if useP else 0.0))
    e1=kc*E[t,L,n]+loss; r1=alpha*P[t,L,n] if useP else 0.0
    if not d+e1-r1>R: return 0.0
    c=0.0; best=0.0; hb=0
    if useP:
        for h in range(H):
            if L+h>=K: break
            c+=alpha*P[t,L+h,n]-kc*E[t,L+h,n]-loss
            if c-cap>best: best=c-cap; hb=h+1
    I=max(0.0,d-room)
    if hb>0 and best>room:
        c=0.0; mx=0.0
        for h in range(hb):
            c+=kc*E[t,L+h,n]+loss-alpha*P[t,L+h,n]
            mx=max(mx,d+c-R)
        I=max(d-best,mx,0.0)
        if I<amin: I=0.0 if mx<=0.0 else min(amin,max(d,0.0))
    if I<amin and hb==0: I=min(amin,max(d,0.0))
    return I
@nb.njit(parallel=True,fastmath=True,cache=True)
def simulate2(E,P,et,p,mon,raw,kc,L,H,alpha,amin,pf,nm,useP,room=0.0,cap=0.0,loss=0.0,LC=-1,HC=5):
    T,K,N=E.shape; out=np.zeros((nm,5,N),np.float64); canc=LC>=0 and LC<L
    for n in nb.prange(N):
        D=raw[n]*0.5; taw=raw[n]/pf; q=np.zeros(T+L+1); R=raw[n]
        for t in range(T):
            ok=not np.isnan(E[t,0,n])
            if canc and t+LC<T and q[t+LC]>0 and ok:      # withdraw the order when it is no longer needed
                x=q[t+LC]; q[t+LC]=0.0
                if order(E,P,kc,alpha,useP,LC,HC,K,t,n,D,q,R,cap,loss,amin,room)>0: q[t+LC]=x
            if t+L<T and ok: q[t+L]+=order(E,P,kc,alpha,useP,L,H,K,t,n,D,q,R,cap,loss,amin,room)
            I=q[t]; m=mon[t]; dp=max(0.0,I-D-cap); D=max(-cap,D-I)
            ks=1.0 if D<=R else max(0.0,(taw-D)/(taw-R))
            etc=kc*et[t,n]; eta=ks*etc; D=D+eta+loss-p[t,n]
            if D<-cap: dp+=-D-cap; D=-cap
            if D>taw: D=taw
            if m>=0:
                out[m,0,n]+=I; out[m,1,n]+=dp; out[m,2,n]+=etc-eta; out[m,3,n]+=1.0 if I>0 else 0.0; out[m,4,n]+=1
    return out
