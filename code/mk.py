"""Bias correction of forecast ET0 and memory-mapped arrays used by the later scripts."""
from e1 import *
import gc
for m in ('aifs-single','ifs'):
    E,P=load(m); np.save(D+f'm_{m}_P.npy',P); del P; gc.collect(); B=biascorr(E,RT); np.save(D+f'm_{m}_E.npy',B); del E,B; gc.collect()
np.save(D+'m_CE.npy',CE); PT=np.nan_to_num(pcp(Tt)); np.save(D+'m_PE.npy',fut(RT)[:nT]); np.save(D+'m_PP.npy',fut(PT)[:nT]); print('ok')
