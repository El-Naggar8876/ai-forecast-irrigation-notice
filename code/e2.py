"""Experiment 2: rain-forecast value for irrigation, 2020 and 2022, physics and AI systems (climatological ET0 for every system)."""
from agg import *; import glob,pickle,time,sys
cl=climET(); out={}
for y in (2020,2022):
    T=pd.date_range(f'{y}-01-01',f'{y}-12-21'); Tr=pd.date_range(f'{y}-01-01',f'{y}-12-28'); p=np.nan_to_num(pcp(Tr)); i0=RD.get_loc(T[0]); et=np.array(ret[i0:i0+len(T)])
    E=np.stack([cl[np.minimum(((T+pd.Timedelta(days=k)).dayofyear-1).values,365)] for k in range(8)],1)
    mon=T.month.values-1; nd=np.bincount(mon,minlength=12); slots=list(range(12)); go=lambda *a,**k: cellvol(monthly(run(*a,**k),slots,nd))
    F={'Perfect rain':fut(p)[:len(T)]}
    for f in sorted(glob.glob(D+f'wb/{y}_*.npy')): F[f.split('_')[-1][:-4]]=f
    for L in (0,1,3,5):
        t=time.time(); H=min(5,8-L)
        out[y,L,'No forecast']=go(E,E,et,p[:len(T)],mon,L=L,H=H,useP=False)
        for rm in (10.,20.): out[y,L,f'Leave {int(rm)} mm room']=go(E,E,et,p[:len(T)],mon,L=L,H=H,useP=False,room=rm)
        for k,v in F.items():
            X=v if not isinstance(v,str) else np.nan_to_num(np.load(v)); out[y,L,k]=go(E,X,et,p[:len(T)],mon,L=L,H=H)
        b=out[y,L,'No forecast'].sum((0,2)); q=out[y,L,'Perfect rain'].sum((0,2))
        print(y,'L',L,'base I %.0f DP %.0f'%(b[0],b[1]),round(time.time()-t),'s')
        for k in [k for k in out if k[0]==y and k[1]==L]:
            v=out[k].sum((0,2)); print('   %-20s saved %6.1f km3 (%5.2f%%) deficit %+.2f events %.2f captured %.2f'%(k[2],b[0]-v[0],100*(b[0]-v[0])/b[0],v[2]-b[2],v[3]/b[3],(b[0]-v[0])/(b[0]-q[0])),flush=True)
        pickle.dump(out,open(D+'e2.pkl','wb'))
