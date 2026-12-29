"""Shared functions of the field replay."""
from field import *
def exp_et(e): # crop water use expected = mean of the last 7 days (known to the farmer)
    n=len(e); a=np.array([e[max(0,i-7):i].mean() if i>0 else e[:3].mean() for i in range(n)]); return np.repeat(a[:,None],8,1)
def sim(s,Q,L,useP=True,perfectE=False,room=0.):
    n=len(s['days']); e=s['etc'].astype('f4'); E=(np.stack([np.r_[e[k:],np.full(k,e[-1])] for k in range(8)],1) if perfectE else exp_et(e)).astype('f4'); Q=np.nan_to_num(Q).astype('f4')
    o=simulate(np.ascontiguousarray(E[:,:,None]),np.ascontiguousarray(Q[:,:,None]),e[:,None],s['rain'].astype('f4')[:,None],np.zeros(n,int),np.array([s['raw']]),1.,L,min(5,8-L),1.,5.,.5,1,useP,room); return o[0,:,0]
def applied(s,I):
    """water balance with a given irrigation record: deep percolation and crop water deficit"""
    D=s['raw']*.5; R=s['raw']; taw=R/.5; dp=df=0
    for i,e,p in zip(I,s['etc'],s['rain']):
        dp+=max(0,i-D); D=max(0,D-i); ks=1 if D<=R else max(0,(taw-D)/(taw-R)); df+=e*(1-ks); D+=ks*e-p
        if D<0: dp-=D; D=0
        D=min(D,taw)
    return dp,df
cr=np.load(D+'clim_rain.npy'); XY={k:tuple(v) for k,v in json.load(open(D+'field/sites.json')).items()}   # latitude and longitude of each site
def avg(s):   # average rain of the season: 1990-2019 climatology of the nearest grid cell
    q=s['fc'] if isinstance(s['fc'],tuple) else XY[s['fc']]; c=np.argmin((la-q[0])**2+(lo-q[1])**2); return np.stack([cr[(s['days']+pd.Timedelta(days=k)).dayofyear.values-1,c] for k in range(8)],1)
