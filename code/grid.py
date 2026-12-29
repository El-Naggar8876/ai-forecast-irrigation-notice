"""Static fields on the 0.25 deg ERA5 grid (lat descending 90..-90, lon 0..359.75)."""
from paths import *
import sys
from wb import *; import numpy as np, os
D=DATA+''
def aei(fn):
    a=np.loadtxt(D+fn,skiprows=6,dtype=np.float32); a[a<0]=0     # ha per 5 arcmin, north->south, -180..180
    b=np.repeat(np.repeat(a,2,0),2,1)/4                          # 2.5 arcmin
    b=np.roll(b,-4320,1)                                          # 0..360
    b=np.roll(b,3,1)                                              # shift so cell centred on lon=0 starts at col 0
    p=np.zeros((4326,8640),np.float32); p[3:4323]=b
    c=p.reshape(721,6,1440,6).sum((1,3))
    lat=np.linspace(90,-90,721); 
    A=6371.0**2*np.deg2rad(.25)*(np.sin(np.deg2rad(np.clip(lat+.125,-90,90)))-np.sin(np.deg2rad(np.clip(lat-.125,-90,90))))*100 # ha
    return c/A[:,None], c
if __name__=='__main__':
    f,h=aei('G_AEI_2015.ASC'); fm,hm=aei('MEIER_G_AEI_2015.ASC')
    print('total Mha',h.sum()/1e6,hm.sum()/1e6,'max frac',f.max(),fm.max(), 'cells>30%',(f>.3).sum())
    z=Z("era5/1959-2022-6h-1440x721.zarr")
    stat=[k[:-8] for k in z.m if k.endswith('/.zarray') and z.m[k]['shape']==[721,1440]]; print(stat)
    S={v:z.chunk(v,(0,0)).copy() for v in stat}
    np.savez_compressed(D+'static.npz',aei=f,aei_ha=h,aei_meier=fm,lat=z.lat,lon=z.lon,**S)
    for n,(la,lo) in dict(NileDelta=(31,31),Punjab=(31,74.5),CentralValley=(36.5,-119.8),Gezira=(14.5,33),Ebro=(41.75,.75),Nebraska=(40.75,-98)).items():
        i=int(round((90-la)*4)); j=int(round((lo%360)*4)); print(n,round(float(f[i,j]),2),round(float(fm[i,j]),2),S['land_sea_mask'][i,j])
