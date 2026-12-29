"""Average rain (climatology 1990-2019) as the expectation of the user, for the other reference data and years."""
from paths import *
import sys,os; w=sys.argv[1]
if w=='cpc':
    src=open(HERE+'cpc.py').read(); exec(src[:src.index('out={}\ndef go')]); out=pickle.load(open(D+'cpc.pkl','rb'))
    cr=np.load(D+'clim_rain.npy'); CR=np.stack([cr[(T+pd.Timedelta(days=k)).dayofyear.values-1] for k in range(8)],1).astype('f4'); CE=mm('CE')
    a=slotvol(run(CE,CE,et,P,mon,L=3,H=5,useP=False)); print('check stored',abs(a-out[3,'No forecast']).max())
    for L in range(6): out[L,'Climatological rain']=slotvol(run(CE,CR,et,P,mon,L=L,H=min(5,8-L))); v=[annual(out[L,n]).sum((0,2)) for n in ('No forecast','Climatological rain','IFS','AIFS')]; print(L,[round(100*(1-(x[0]+x[2])/(v[0][0]+v[0][2])),2) for x in v],flush=True)
    pickle.dump(out,open(D+'cpc.tmp','wb')); os.replace(D+'cpc.tmp',D+'cpc.pkl')
if w=='era5':
    from e1 import *
    cr=np.load(D+'clim_rain.npy'); X=np.stack([np.load(D+f'era5/{d:%Y%m%d}.npy') for d in Tt]); PT=np.maximum(X[:,7],0).astype(np.float32); z=np.maximum(S['geopotential_at_surface'][C['iy'],C['ix']]/9.80665,0); RT=np.stack([eto(x[3],x[4],x[5],x[6],x[0],ra(lat,d.dayofyear),z,x[1],x[2]) for x,d in zip(X,Tt)]).astype(np.float32); del X
    et=RT[:nT]; p=PT[:nT]; CR=np.stack([cr[(T+pd.Timedelta(days=k)).dayofyear.values-1] for k in range(8)],1).astype('f4'); out=pickle.load(open(D+'e1_era5.pkl','rb'))
    for L in (0,3): out[L,'Climatological rain']=slotvol(run(CE,CR,et,p,mon,L=L,H=5)); v=[annual(out[L,n]).sum((0,2)) for n in ('No forecast','Climatological rain','IFS','AIFS')]; print(L,[round(100*(1-(x[0]+x[2])/(v[0][0]+v[0][2])),2) for x in v],flush=True)
    pickle.dump(out,open(D+'era.tmp','wb')); os.replace(D+'era.tmp',D+'e1_era5.pkl')
if w=='e2':
    from agg import *; import pickle
    cl=climET(); out=pickle.load(open(D+'e2.pkl','rb')); cr=np.load(D+'clim_rain.npy')
    for y in (2020,2022):
        T=pd.date_range(f'{y}-01-01',f'{y}-12-21'); p=np.nan_to_num(pcp(T)); i0=RD.get_loc(T[0]); et=np.array(ret[i0:i0+len(T)]); E=np.stack([cl[np.minimum(((T+pd.Timedelta(days=k)).dayofyear-1).values,365)] for k in range(8)],1); CR=np.stack([cr[(T+pd.Timedelta(days=k)).dayofyear.values-1] for k in range(8)],1).astype('f4'); mon=T.month.values-1; nd=np.bincount(mon,minlength=12)
        for L in (0,1,3,5): out[y,L,'Climatological rain']=cellvol(monthly(run(E,CR,et,p,mon,L=L,H=min(5,8-L)),list(range(12)),nd)); v=[out[y,L,n].sum((0,2)) for n in ('No forecast','Climatological rain','HRES','IFS-ENS mean','GraphCast')]; print(y,L,[round(100*(1-(x[0]+x[2])/(v[0][0]+v[0][2])),2) for x in v],flush=True)
    pickle.dump(out,open(D+'e2.tmp','wb')); os.replace(D+'e2.tmp',D+'e2.pkl')
