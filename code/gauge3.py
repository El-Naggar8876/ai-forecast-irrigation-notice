"""Gauges again with monthly storage, so that months can be resampled and the crop calendar applied. Same screening and rules as gauge2.py."""
from paths import *
src=open(HERE+'gauge2.py').read(); exec(src[:src.index("R={}; Ce=pick('CE')")])
g=pickle.load(open(D+'gauge2.pkl','rb')); assert (g['d'].id.values==d.id.values).all(); VT=valid.T
def simm(E,Pf,L,useP=True,room=0.):
    o=np.stack([simulate(np.ascontiguousarray(E),np.ascontiguousarray(Pf),et,P,mon,np.full(len(c),r),.85,L,min(5,8-L),1.,5.,.5,NS,useP,room) for r in (40.,90.)]).mean(0); return ((o[:,0]+o[:,2])*VT).astype(np.float32)   # [month,station]
M={}; Ce=pick('CE'); cr=np.load(D+'clim_rain.npy')[:,c]; CR=np.stack([cr[(T+pd.Timedelta(days=k)).dayofyear.values-1] for k in range(8)],1).astype(np.float32)
for L in range(6): M[L,'No forecast']=simm(Ce,Ce,L,False); M[L,'Average rain']=simm(Ce,CR,L)
del Ce,CR; gc.collect(); E=f8(et); Q=f8(P)
for L in range(6): M[L,'Perfect']=simm(E,Q,L)
del E,Q; gc.collect()
for n,t in (('aifs-single','AIFS'),('ifs','IFS')):
    E,Q=pick(n+'_E'),pick(n+'_P')
    for L in range(6): M[L,t]=simm(E,Q,L)
    del E,Q; gc.collect()
for (a,b) in (('No forecast','No forecast'),('Climatological rain','Average rain'),('AIFS','AIFS')): x=g['R'][3,a]; print(b,'difference from the stored run %.4f'%np.abs(x[0]+x[2]-M[3,b].sum(0)).max())
crop=C['nr'][:,c]; cal=np.stack([crop[(3+s)%12]/np.maximum(crop.max(0),1e-9) for s in range(NS)])>=.25     # month belongs to the crop season when at least a quarter of the largest monthly crop area is grown
pickle.dump(dict(M=M,d=d,valid=valid,cal=cal),open(D+'gauge3.pkl','wb')); print('saved',cal.mean())
