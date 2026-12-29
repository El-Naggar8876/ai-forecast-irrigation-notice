"""FAO-56 root-zone water balance with forecast-informed irrigation orders (numba)."""
import numpy as np, numba as nb
@nb.njit(parallel=True,fastmath=True,cache=True)
def simulate(E,P,et,p,mon,raw,kc,L,H,alpha,amin,pf,nm,useP,room=0.0):
    """E,P: forecasts [T,K,N] (ET0, rain) issued at start of day t for day t+k; et,p truth [T,N].
    mon[t] month slot; returns [nm,5,N]: irrigation, deep percolation, ET deficit, events, days."""
    T,K,N=E.shape; out=np.zeros((nm,5,N),np.float64)
    for n in nb.prange(N):
        D=raw[n]*0.5; taw=raw[n]/pf; q=np.zeros(T+L+1); R=raw[n]
        for t in range(T):
            # ---- decision for delivery on day t+L
            if t+L<T and not np.isnan(E[t,0,n]):
                d=max(0.0,D-q[t]) if L>0 else D
                for j in range(L):
                    if j>0: d=max(0.0,d-q[t+j])
                    d=max(0.0,d+kc*E[t,j,n]-(alpha*P[t,j,n] if useP else 0.0))
                e1=kc*E[t,L,n]; r1=alpha*P[t,L,n] if useP else 0.0
                if d+e1-r1>R:
                    c=0.0; best=0.0; hb=0
                    if useP:
                        for h in range(H):
                            if L+h>=K: break
                            c+=alpha*P[t,L+h,n]-kc*E[t,L+h,n]
                            if c>best: best=c; hb=h+1
                    I=max(0.0,d-room)
                    if hb>0 and best>room:
                        c=0.0; mx=0.0
                        for h in range(hb):
                            c+=kc*E[t,L+h,n]-alpha*P[t,L+h,n]
                            mx=max(mx,d+c-R)
                        I=max(d-best,mx,0.0)
                        if I<amin: I=0.0 if mx<=0.0 else min(amin,d)
                    if I<amin and hb==0: I=min(amin,d)
                    q[t+L]+=I
            # ---- actual day
            I=q[t]; m=mon[t]; dp=max(0.0,I-D); D=max(0.0,D-I)
            ks=1.0 if D<=R else max(0.0,(taw-D)/(taw-R))
            etc=kc*et[t,n]; eta=ks*etc; D=D+eta-p[t,n]
            if D<0: dp+=-D; D=0.0
            if D>taw: D=taw
            if m>=0:
                out[m,0,n]+=I; out[m,1,n]+=dp; out[m,2,n]+=etc-eta; out[m,3,n]+=1.0 if I>0 else 0.0; out[m,4,n]+=1
    return out
def eto(es,ea,u10,Rs,T,Ra,z,Tx,Tn):
    """FAO-56 Penman-Monteith daily ET0 (mm) from daily means of es, ea (kPa), 10 m wind, Rs (MJ m-2)."""
    u2=u10*0.748; P=101.3*((293-0.0065*z)/293)**5.26; g=0.000665*P; D=4098*0.6108*np.exp(17.27*T/(T+237.3))/(T+237.3)**2
    Rso=(0.75+2e-5*z)*Ra; rr=np.clip(Rs/np.maximum(Rso,0.1),0.25,1)
    Rnl=4.903e-9*((Tx+273.16)**4+(Tn+273.16)**4)/2*(0.34-0.14*np.sqrt(np.maximum(ea,0)))*(1.35*rr-0.35)
    Rn=0.77*Rs-Rnl
    return np.maximum(0,(0.408*D*Rn+g*900/(T+273)*u2*np.maximum(es-ea,0))/(D+g*(1+0.34*u2)))
def ra(lat,doy):
    ph=np.deg2rad(lat); dr=1+.033*np.cos(2*np.pi/365*doy); de=.409*np.sin(2*np.pi/365*doy-1.39); ws=np.arccos(np.clip(-np.tan(ph)*np.tan(de),-1,1))
    return 24*60/np.pi*.0820*dr*(ws*np.sin(ph)*np.sin(de)+np.cos(ph)*np.cos(de)*np.sin(ws))
