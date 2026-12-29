"""Decisions replayed on measured field seasons. Rain, crop water use, soil storage and irrigation are field records; forecasts are those issued at the time."""
from paths import *
import os,sys,glob,json,pickle; import numpy as np,pandas as pd; from engine import simulate
D=DATA; F=D+'field/'
KC=dict(pea=((.5,1.15,1.1),(.20,.30,.35,.15)),barley=((.3,1.15,.25),(.20,.25,.35,.20)),bean=((.5,1.05,.9),(.22,.33,.33,.12)),wheat=((.3,1.15,.4),(.15,.25,.40,.20)),maize=((.3,1.2,.6),(.20,.267,.333,.20)),sweetcorn=((.3,1.15,1.05),(.25,.3125,.3125,.125)),potato=((.5,1.15,.75),(.20,.23,.35,.22)),almond=((.4,.9,.65),(.10,.25,.45,.20)))
def kc(c,T): (a,b,e),s=KC[c]; x=np.cumsum(np.array(s)*T); t=np.arange(T); return np.where(t<x[0],a,np.where(t<x[1],a+(b-a)*(t-x[0])/(x[1]-x[0]),np.where(t<x[2],b,b+(e-b)*(t-x[2])/max(x[3]-x[2],1))))
S=[]   # list of field seasons
def add(site,region,crop,year,plot,days,rain,etc,irr,raw,fc,note=''): S.append(dict(site=site,region=region,crop=crop,year=year,plot=plot,days=pd.DatetimeIndex(days),rain=np.nan_to_num(np.asarray(rain,float)),etc=np.asarray(etc,float),irr=np.nan_to_num(np.asarray(irr,float)),raw=float(raw),fc=fc,note=note))
num=lambda s:pd.to_numeric(s,errors='coerce')
# --- New Zealand: list of seasons in the form made by add(); the trial records are not distributed with this code (see README)
if os.path.exists(D+'field/nz_seasons.pkl'): S+=pickle.load(open(D+'field/nz_seasons.pkl','rb'))
# --- Bushland, Texas: weighing lysimeters (measured crop ET)
for fn,c,rw in (('maize__2016_Maize_water_balance','maize',99.),('maize__2018_Maize_water_balance','maize',99.),('soybean__2019_E_Soybean_water_balance_0','soybean',90.),('soybean__2019_W_Soybean_water_balance_0','soybean',90.)):
    a=pd.read_csv(F+f'bushland/{fn}__daily.csv',na_values=['#N/A']); a.columns=[x.strip() for x in a.columns]; dy=pd.to_datetime(a.Year.astype(int).astype(str)+a['Day of year'].astype(int).astype(str).str.zfill(3),format='%Y%j')
    for L in ('NE','SE','NW','SW'):
        if f'{L} ET in mm' not in a: continue
        ic=[x for x in a if x.startswith(f'{L} irrig')][0]; I=num(a[ic]).fillna(0).clip(lower=0); on=np.flatnonzero(I.values>1); 
        if len(on)==0: continue
        i0,i1=max(on[0]-10,0),min(on[-1]+20,len(a)); q=slice(i0,i1)
        add('Bushland, Texas','USA',c,int(a.Year[0]),L,dy[q],num(a[f'{L} precip in mm']).fillna(0).clip(lower=0).values[q],num(a[f'{L} ET in mm']).interpolate(limit_direction='both').clip(lower=0).values[q],I.values[q],rw,'Bushland')
# --- Spain, almond 2025, and Poland, potato 2025: years of the operational AI forecast
a=pd.read_csv(glob.glob(F+'z18099928/s_*2025*/*daily_weather.csv')[0],index_col=0,parse_dates=True).loc['2025-04-15':'2025-10-15']
for s,rw in (('S1',.4*.12*400),('S2',.4*.12*500)):
    m=pd.read_csv(glob.glob(F+f'z18099928/s_*2025*/*{s}_daily_watermeters.csv')[0],index_col=0,parse_dates=True).iloc[:,0].reindex(a.index); add('Lleida, Spain','Europe','almond',2025,s,a.index,a.PPT.values,a.ETo.values*kc('almond',len(a)),m.values,rw,(41.83,1.05))
p=pd.read_csv(F+'z24084003/openagri_meteo_Sielinko_2025.csv',parse_dates=['time']).set_index('time'); d=p.index
for nm,ev in (('Cloud plan',{'2025-06-30':10}),('Edge plan',{'2025-05-06':15,'2025-05-26':15,'2025-07-04':15,'2025-08-21':15})):
    o=np.zeros(len(d)); [o.__setitem__(d.get_loc(pd.Timestamp(k)),v) for k,v in ev.items() if pd.Timestamp(k) in d]; add('Sielinko, Poland','Europe','potato',2025,nm,d,p.pcpn.values,p.et0.interpolate().values*kc('potato',len(d)),o,.35*.09*600,(52.29,16.39))
# --- forecasts
fcst=pickle.load(open(D+'field_fc.pkl','rb')); C=np.load(D+'cells.npz'); la,lo=90-C['iy']/4,((C['ix']/4+180)%360)-180; mm=lambda n:np.load(D+f'm_{n}.npy',mmap_mode='r'); T0=pd.Timestamp('2025-03-01')
def fc(s,m,shift=0):
    n=len(s['days']); X=np.full((n,8),np.nan)
    if isinstance(s['fc'],tuple):
        c=np.argmin((la-s['fc'][0])**2+(lo-s['fc'][1])**2); A=mm({'AI':'aifs-single_P','Physics':'ifs_P'}[m])
        for i,d in enumerate(s['days']): X[i]=A[(d-T0).days,:,c]
    else:
        r=fcst[{'AI':'GraphCast','Physics':'IFS'}[m]]; nz=s['region']=='NZ'
        for i,d in enumerate(s['days']):
            t=d-pd.Timedelta(hours=12) if nz else d      # run of 12 UTC on the day before is 01:00 local time in New Zealand
            t=t+pd.Timedelta(days=shift); X[i]=[r.get((s['fc'],t,k),np.nan) for k in range(8)]
    return X
if __name__=='__main__':
    print(len(S),'field seasons'); 
    # alignment of the rain day
    for site in ('Massey','HawkesBay','Bushland'):
        if not any(s['fc']==site for s in S): continue
        for sh in (-1,0,1):
            v=[(s['rain'],fc(s,'Physics',sh)[:,0]) for s in S if s['fc']==site]; x=np.concatenate([a for a,b in v]); y=np.concatenate([b for a,b in v]); k=~np.isnan(y); print(site,'shift',sh,'r day-1 IFS',np.corrcoef(x[k],y[k])[0,1].round(2),end=' | ')
        print()
    pickle.dump(S,open(D+'field_S.pkl','wb'))
    for s in S: print(s['site'][:12],s['crop'],s['year'],s['plot'],str(s['days'][0])[:10],len(s['days']),'rain %.0f ETc %.0f irr %.0f (%d) RAW %.0f'%(s['rain'].sum(),s['etc'].sum(),s['irr'].sum(),(s['irr']>0).sum(),s['raw']),'AI cover %.2f'%(~np.isnan(fc(s,'AI')[:,0])).mean())
