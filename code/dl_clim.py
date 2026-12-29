"""Rain climatology 1990-2019 (ERA5, WeatherBench 2, 24 h ending 00 UTC, smoothed over days of the year) at the study cells -> clim_rain.npy [366,N] mm/day; row d = rain falling on day-of-year d+1."""
from paths import *
import sys; from wb import *
D=DATA+''; C=np.load(D+'cells.npz'); iy,ix=C['iy'],C['ix']; B="era5-hourly-climatology/1990-2019_6h_1440x721.zarr/"; m=json.loads(get(ROOT+WB+B+".zmetadata"))['metadata']
def co(n): return np.frombuffer(numcodecs.Blosc().decode(get(ROOT+WB+B+n+'/0')),m[n+'/.zarray']['dtype'])
la=co('latitude'); lo=co('longitude'); h=co('hour'); dy=co('dayofyear'); print(la[:2],lo[:2],h,dy[:3],flush=True); jy=(720-iy) if la[0]<0 else iy; assert abs(lo[1]-.25)<1e-6
O=np.zeros((366,len(iy)),np.float32); hi=int(np.flatnonzero(h==0)[0])
for k in range(122):
    x=np.frombuffer(numcodecs.Blosc().decode(get(ROOT+WB+B+f'total_precipitation_24hr/{hi//3}.{k}.0.0')),'<f4').reshape(3,3,721,1440)[hi%3]
    O[3*k:3*k+3]=x[:,jy,ix]*1000
    if k%20==0: print(k,O[3*k].mean(),flush=True)
O=np.roll(O,-1,0)   # value stamped day d+1 00 UTC = rain of day d
np.save(D+'clim_rain.npy',O); print('done',O.mean()*365.25)
