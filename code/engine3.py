"""Engine with root-zone storage and crop coefficient that change with time, a cropping season per cell, and fixed delivery turns.
raw, kc: [T,N] or constant; sea[T,N]: 1 inside the season. turn=0: water can be ordered for any day. turn=n: water is delivered only on every n-th day (phase per cell)
and the order has to carry the crop to the next turn."""
import numpy as np, numba as nb
@nb.njit(parallel=True,fastmath=True,cache=True)
def simulate3(E,P,et,p,mon,raw,kc,sea,L,H,amin,pf,nm,useP,turn,phase):
    T,K,N=E.shape; out=np.zeros((nm,5,N),np.float64)
    for n in nb.prange(N):
        D=raw[0,n]*0.5; q=np.zeros(T+L+1); was=False
        for t in range(T):
            if not sea[t,n]:
                was=False; q[t]=0.0; continue
            R=raw[t,n]; taw=R/pf; k0=kc[t,n]
            if not was: D=0.5*R; was=True
            if t+L<T and sea[t+L,n] and (turn==0 or (t+L+phase[n])%turn==0):
                d=max(0.0,D-q[t]) if L>0 else D
                for j in range(L):
                    if j>0: d=max(0.0,d-q[t+j])
                    d=max(0.0,d+k0*E[t,j,n]-(P[t,j,n] if useP else 0.0))
                if turn==0:
                    need=d+k0*E[t,L,n]-(P[t,L,n] if useP else 0.0)>R; hh=H
                else:
                    hh=min(turn,K-L); x=d; need=False
                    for h in range(hh):
                        x=max(0.0,x+k0*E[t,L+h,n]-(P[t,L+h,n] if useP else 0.0))
                        if x>R: need=True; break
                if need:
                    c=0.0; best=0.0; hb=0
                    if useP:
                        for h in range(hh):
                            if L+h>=K: break
                            c+=P[t,L+h,n]-k0*E[t,L+h,n]
                            if c>best: best=c; hb=h+1
                    I=d
                    if hb>0:
                        c=0.0; mx=0.0
                        for h in range(hb):
                            c+=k0*E[t,L+h,n]-P[t,L+h,n]; mx=max(mx,d+c-R)
                        I=max(d-best,mx,0.0)
                        if I<amin: I=0.0 if mx<=0.0 else min(amin,d)
                    elif I<amin: I=min(amin,d)
                    q[t+L]+=I
            I=q[t]; m=mon[t]; dp=max(0.0,I-D); D=max(0.0,D-I)
            ks=1.0 if D<=R else max(0.0,(taw-D)/(taw-R)); etc=k0*et[t,n]; eta=ks*etc; D=D+eta-p[t,n]
            if D<0: dp+=-D; D=0.0
            if D>taw: D=taw
            if m>=0:
                out[m,0,n]+=I; out[m,1,n]+=dp; out[m,2,n]+=etc-eta; out[m,3,n]+=1.0 if I>0 else 0.0; out[m,4,n]+=1
    return out
