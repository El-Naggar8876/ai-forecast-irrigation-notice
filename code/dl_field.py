"""Archived rain forecasts (days 1-8) at the field-trial sites: IFS 2016-2019 and GraphCast Nov 2017 - Jan 2019, from WeatherBench 2."""
from paths import *
import sys; from wb import *; import pandas as pd,pickle
from concurrent.futures import ThreadPoolExecutor
D=DATA+''
import json; SITE={k:tuple(v) for k,v in json.load(open(D+'field/sites.json')).items()}   # latitude and longitude of each site
def ij(la,lo,flip): r=round((90-la)*4); return (720-r if flip else r),round((lo%360)*4)%1440
NZ=[('2017-01-05','2017-04-20'),('2017-10-12','2018-04-15'),('2018-11-10','2019-03-02')]; TX=[('2016-05-01','2016-10-15'),('2018-04-25','2018-10-15'),('2019-05-15','2019-10-20')]
def dates(R,h): return [d for a,b in R for d in pd.date_range(a+f' {h}:00',b+f' {h}:00')]
jobs=[(t,'NZ') for t in dates(NZ,'12')]+[(t,'TX') for t in dates(TX,'00')]
out={}
for m,p in (('IFS','hres/2016-2022-0012-1440x721.zarr'),('GraphCast','graphcast/2018/date_range_2017-11-16_2019-02-01_12_hours_derived.zarr')):
    z=Z(p); ti=pd.Index(z.times); L={h:k for k,h in enumerate(z.leadh)}; flip=z.lat[0]<0; q={s:ij(*c,flip) for s,c in SITE.items()}
    def f(a):
        (t,g),k=a
        x=z.chunk('total_precipitation_24hr',(ti.get_loc(t),L[24*(k+1)],0,0))
        if x is None: return t,g,k,None
        x=x.reshape(721,1440); return t,g,k,{s:float(x[i,j])*1000 for s,(i,j) in q.items() if (s=='Bushland')==(g=='TX')}
    J=[(a,k) for a in jobs if a[0] in ti for k in range(8)]; print(m,len(J),flush=True); r={}
    with ThreadPoolExecutor(12) as ex:
        for n,(t,g,k,v) in enumerate(ex.map(f,J)):
            if v: 
                for s,y in v.items(): r[(s,t,k)]=y
            if n%1000==0: print(m,n,flush=True)
    out[m]=r; pickle.dump(out,open(D+'field_fc.pkl','wb'))
print('done',{m:len(v) for m,v in out.items()})
