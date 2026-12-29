"""Headline numbers, confidence intervals, climate/region/income tables."""
from paths import *
from e1 import *
import json,gc; import e1 as _e; _e.CE=None; CE=None; gc.collect()
from shapely.geometry import shape,Point; from shapely.strtree import STRtree
def net(d):
    # a saving that comes from crop water deficit is not a saving: the deficit is added to the applied irrigation
    for v in d.values(): v[:,0]+=v[:,2]
    return d
e1=net(pickle.load(open(D+'e1_chirps.pkl','rb'))); A_={k:annual(v) for k,v in e1.items()}
g=json.load(open(DATA+'geo/ne50.geojson'))['features']; geoms=[shape(f['geometry']) for f in g]; tr=STRtree(geoms); pts=[Point(a,b) for a,b in zip(lon,lat)]; near=tr.nearest(pts)
iso=np.array([g[i]['properties']['ADM0_A3'] for i in near]); nm=np.array([g[i]['properties']['NAME'] for i in near]); inc=np.array([g[i]['properties']['INCOME_GRP'] for i in near])
Pm=np.nan_to_num(pcp(pd.date_range('2025-04-01','2026-11-30'))); a=RD.get_loc(pd.Timestamp('2025-04-01')); m_=pd.date_range('2025-04-01','2026-11-30').month.values
Pc=sum(Pm[m_==k].mean(0) for k in range(1,13))/12; Ec=sum(np.array(ret[a:a+len(m_)])[m_==k].mean(0) for k in range(1,13))/12; AI=Pc/Ec
cls=np.select([AI<.05,AI<.2,AI<.5,AI<.65],['Hyper-arid','Arid','Semi-arid','Dry sub-humid'],'Humid')
np.savez(D+'cellinfo.npz',iso=iso,name=nm,inc=inc,AI=AI,cls=cls,P=Pc*365,E=Ec*365)
def block_ci(num,den=None,B=2000,size=5,seed=1):
    """spatial block bootstrap (5 deg blocks) of sum(num)/sum(den)"""
    b=(np.floor(lat/size)*1000+np.floor(lon/size)).astype(int); u,ix=np.unique(b,return_inverse=True); n=np.bincount(ix,num); d=np.bincount(ix,den) if den is not None else None
    r=np.random.default_rng(seed); s=r.integers(0,len(u),(B,len(u))); x=n[s].sum(1)/(d[s].sum(1) if d is not None else 1); return np.percentile(x,[2.5,97.5])
if __name__=='__main__':
    I=lambda k:A_[k][:,0].sum(0); G=lambda k:A_[k][:,2].sum(0)
    for L in (0,1,3,5):
        b=I((L,'No forecast')); q=b-I((L,'Perfect'))
        for n in ('AIFS','IFS','AIFS-IFS blend','Leave 10 mm room','Leave 20 mm room','AIFS + 10 mm room','Perfect'):
            s=b-I((L,n)); c=block_ci(s,b)*100; f=block_ci(s,q); print(f'L{L} {n:18s} {s.sum():6.1f} km3 = {100*s.sum()/b.sum():.2f}% [{c[0]:.2f},{c[1]:.2f}] captured {s.sum()/q.sum():.2f} [{f[0]:.2f},{f[1]:.2f}]')
        d=I((L,'IFS'))-I((L,'AIFS')); c=block_ci(d); print(f'   AIFS advantage over IFS {d.sum():.1f} km3 [{c[0]:.1f},{c[1]:.1f}], cells better {100*np.average(d>0,weights=b):.0f}% of irrigation')
        s=e1[L,'IFS'][:,0].sum(1)-e1[L,'AIFS'][:,0].sum(1); print('   by month AIFS better in',(s>0).sum(),'of',len(s),np.round(s,1))
    L=3; b=I((L,'No forecast')); print('\nby climate, L=3')
    for c in ('Hyper-arid','Arid','Semi-arid','Dry sub-humid','Humid'):
        m=cls==c; print(f"{c:14s} irrigation {b[m].sum():6.1f} ({100*b[m].sum()/b.sum():.0f}%) ",' '.join(f"{n}: {(b-I((L,n)))[m].sum():.1f} ({100*(b-I((L,n)))[m].sum()/b[m].sum():.1f}%)" for n in ('Perfect','AIFS','IFS','Leave 20 mm room')),' L0nofc->',round(I((0,'No forecast'))[m].sum(),1),'AIFS L3',round(I((3,'AIFS'))[m].sum(),1))
    print('\nby income'); 
    for c in sorted(set(inc)):
        m=inc==c; print(f"{c:28s} irrigation {b[m].sum():6.1f}",' '.join(f"{n}: {(b-I((L,n)))[m].sum():.1f} ({100*(b-I((L,n)))[m].sum()/b[m].sum():.1f}%, cap {(b-I((L,n)))[m].sum()/(b-I((L,'Perfect')))[m].sum():.2f})" for n in ('Perfect','AIFS','IFS')))
    df=pd.DataFrame(dict(n=nm,b=b,perf=b-I((L,'Perfect')),ai=b-I((L,'AIFS')),ifs=b-I((L,'IFS')),room=b-I((L,'Leave 20 mm room')),l0=I((0,'No forecast')),ail3=I((3,'AIFS')))).groupby('n').sum().sort_values('b',ascending=False); df['ai%']=100*df.ai/df.b; df['ifs%']=100*df.ifs/df.b; df['perf%']=100*df.perf/df.b; print(df.head(25).round(2).to_string()); df.to_csv(OUT+'country_L3.csv')
