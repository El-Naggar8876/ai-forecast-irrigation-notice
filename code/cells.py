"""Study cells, monthly crop areas (MIRCA2000 scaled to 2015) and coordinates."""
from paths import *
import zipfile,gzip,numpy as np,sys
D=DATA+''
z=zipfile.ZipFile(D+'mirca_mga.zip')

S=np.load(D+'static.npz'); lat=S['lat']; lon=S['lon']
def to025(a):  # 5' N->S, -180..180 , area -> 0.25 deg ERA5 cells
    b=np.repeat(np.repeat(a,2,0),2,1)/4; b=np.roll(np.roll(b,-4320,1),3,1); p=np.zeros((4326,8640),np.float32); p[3:4323]=b
    return p.reshape(721,6,1440,6).sum((1,3))
M=np.zeros((26,12,721,1440),np.float32)
for c in range(26):
    n=f'monthly_growing_area_grids/crop_{c+1:02d}_irrigated_12.flt.gz'
    x=np.frombuffer(gzip.decompress(z.read(n)),'<f4')
    x=x.reshape(2160,4320,12)
    for m in range(12): M[c,m]=to025(np.where(x[:,:,m]<0,0,x[:,:,m]))
    print(c+1, 'max month Mha',round(M[c].sum((1,2)).max()/1e6,2),'months',np.round(M[c].sum((1,2))/1e6,1))
np.savez_compressed(D+'mirca025.npz',M=M)

f=S['aei']; ha=S['aei_ha']; lsm=S['land_sea_mask']
irr=M.sum(0); nr=irr-M[2]
print('irrigated total by month Mha',np.round(irr.sum((1,2))/1e6,1)); print('non-rice',np.round(nr.sum((1,2))/1e6,1))
L=(np.abs(lat)<=59)[:,None]
for th in (.01,.02,.03,.05,.1):
    k=(f>=th)&L&(lsm>=.5); print(th,k.sum(),'AEI share',round(ha[k].sum()/ha.sum(),3),'non-rice crop-month share',round(nr[:,k].sum()/nr.sum(),3))
k=(f>=.02)&L&(lsm>=.5)
iy,ix=np.nonzero(k); np.savez_compressed(D+'cells.npz',iy=iy,ix=ix,lat=lat[iy],lon=np.where(lon[ix]>=180,lon[ix]-360,lon[ix]),aei=f[k],aei_ha=ha[k],nr=nr[:,k],rice=M[2][:,k],irr=irr[:,k],crop=M[:,:,k])
print('cells',len(iy))
