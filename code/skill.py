"""Forecast skill over irrigated cells: ET0 vs WaPOR RET (GEOS-5), rain vs CHIRPS, components vs ERA5, decision variable = 3-day net demand."""
from e1 import *
import json
AW_=W.sum((0,1,2)); w=AW_/AW_.sum(); Pt=np.nan_to_num(pcp(Tt)); sel=np.nonzero((T>='2025-04-01')&(T<='2026-11-30'))[0]; res={}
def wm(x): return float((np.nanmean(x,0)*w).sum())
wet=(np.nanmean(Pt,0)>0)
cells={}
sys_={}
for m in ('aifs-single','ifs'):
    E,P=load(m); B=biascorr(E,RT); r=res[m]={}
    for k in range(8):
        i=sel[(sel+k)<len(Tt)]; o=RT[i+k]; q=Pt[i+k]; e=E[i,k]-o; b=B[i,k]-o; d=P[i,k]-q
        hit=lambda th:[float(((P[i,k]>=th)&(q>=th)).mean(0)@w),float(((P[i,k]>=th)&(q<th)).mean(0)@w),float(((P[i,k]<th)&(q>=th)).mean(0)@w)]
        r[k+1]=dict(et_bias=wm(e),et_rmse=float(np.sqrt((e**2).mean(0))@w),et_rmse_bc=float(np.sqrt((b**2).mean(0))@w),p_bias=wm(d),p_rmse=float(np.sqrt((d**2).mean(0))@w),p_mae=wm(np.abs(d)),p_std=float(P[i,k].std(0)@w),o_std=float(q.std(0)@w),p5=hit(5),p10=hit(10),p1=hit(1),
            r_p=float(np.nan_to_num(((P[i,k]-P[i,k].mean(0))*(q-q.mean(0))).mean(0)/np.maximum(P[i,k].std(0)*q.std(0),1e-6))@w))
        if k in (0,2,4): cells[f'{m}_et{k+1}']=np.sqrt((b**2).mean(0)); cells[f'{m}_p{k+1}']=np.sqrt((d**2).mean(0))
    # 5-day net rain surplus (P-0.85ET0), the quantity the irrigator acts on
    i=sel[(sel+4)<len(Tt)]; nf=(P[i,:5]-.85*B[i,:5]).sum(1); no=sum(Pt[i+k]-.85*RT[i+k] for k in range(5)); r['net5_rmse']=float(np.sqrt(((nf-no)**2).mean(0))@w); r['net5_bias']=wm(nf-no)
c={}
for k in range(8):
    i=sel[(sel+k)<len(Tt)]; o=RT[i+k]; q=Pt[i+k]; pm=np.stack([RT[max(j-7,0):j].mean(0) for j in i]); c[k+1]=dict(et_rmse_clim=float(np.sqrt(((CE[i,k]-o)**2).mean(0))@w),et_rmse_pers=float(np.sqrt(((pm-o)**2).mean(0))@w))
res['ref']=c; json.dump(res,open(D+'skill.json','w'),indent=1); np.savez_compressed(D+'skill_cells.npz',**cells)
for m in ('aifs-single','ifs'):
    print(m); 
    for k in range(1,9):
        x=res[m][k]; f=lambda h:h[0]/(h[0]+h[1]+h[2]); print(k,'ET0 bias %.2f rmse %.2f bc %.2f | rain bias %.2f rmse %.2f sd ratio %.2f r %.2f CSI1 %.2f CSI5 %.2f CSI10 %.2f'%(x['et_bias'],x['et_rmse'],x['et_rmse_bc'],x['p_bias'],x['p_rmse'],x['p_std']/x['o_std'],x['r_p'],f(x['p1']),f(x['p5']),f(x['p10'])))
    print('net5',res[m]['net5_rmse'],res[m]['net5_bias'])
print({k:(round(v['et_rmse_clim'],2),round(v['et_rmse_pers'],2)) for k,v in c.items()})
