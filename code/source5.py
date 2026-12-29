"""Three days of notice for surface water only, wells on demand; intervals as in stats5.py."""
from paths import *
exec(open(HERE+'stats5.py').read().split('# main ---')[0]); fs=np.load(D+'cells_I.npz')['fs']; raw=pickle.load(open(D+'e1_chirps.pkl','rb')); n1=P(open(D+'nr1.pkl','rb')); g=lambda L,n:(raw if (L,n) in raw else n1)[L,n]; B={}
for n in ('No forecast',c,'IFS','AIFS','Perfect',c+', withdrawn until 1 d','AIFS, withdrawn until 1 d'):
    w='withdrawn' in n; base=n.split(',')[0]; B[3,n]=np.stack([bl(fs*(g(3,n)[s,0]+g(3,n)[s,2])+(1-fs)*(g(0,base)[s,0]+g(0,base)[s,2])) for s in range(NS)])
M=X(B,allw); o={n:dict(pct=M.pct(3,n),km=M.km(3,n,'No forecast')) for (_,n) in B if n!='No forecast'}; o['AIFS-avg']=M.diff(3,'AIFS',c); o['AIFS-IFS']=M.diff(3,'AIFS','IFS'); a=g(0,'No forecast'); t=X({(0,'t'):np.stack([bl(a[s,0]+a[s,2]) for s in range(NS)]),(0,'s'):np.stack([bl(fs*(a[s,0]+a[s,2])) for s in range(NS)])},allw); o['share']=M.q(100*t.tot(0,'s')/t.tot(0,'t')); json.dump(o,open(J+'surface_water_statistics.json','w'),indent=1); print(o)
