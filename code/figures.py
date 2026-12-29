"""Figures of the paper, drawn from the files in results/ (Figs. 1-5, S1-S3, graphical abstract). Fig. 6 needs the field seasons, of which the New Zealand part is not distributed.
Usage: python figures.py fig1 fig2 ..."""
import numpy as np,json,pickle,pandas as pd,matplotlib as mpl; mpl.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch,Rectangle
import os,sys; from paths import *; os.makedirs(os.path.join(ROOT_DIR,'figures'),exist_ok=True)
mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Liberation Sans'],'font.size':8,'axes.labelsize':8,'xtick.labelsize':7.5,'ytick.labelsize':7.5,'legend.fontsize':7.5,'axes.linewidth':.6,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'savefig.dpi':600,'xtick.major.width':.6,'ytick.major.width':.6,'mathtext.default':'regular'})
CO={'No forecast':'#7A7A7A','IFS':'#0072B2','AIFS':'#D55E00','Perfect':'#111111','room':'#009E73','combo':'#CC79A7','clim':'#E69F00'}
mm=1/25.4; F=os.path.join(ROOT_DIR,'figures','')
def save(f,n): f.savefig(F+n+'.png',dpi=300); f.savefig(F+n+'.pdf'); f.savefig(F+n+'.tif',dpi=600,pil_kwargs={'compression':'tiff_lzw'}); plt.close(f)
def lab(ax,s,x=-.12,y=1.04): ax.text(x,y,f'({s})',transform=ax.transAxes,fontweight='bold',fontsize=9,va='bottom')
def geo(ax,lw=.3):
    for f_ in json.load(open(DATA+'geo/land.geojson'))['features']:
        g=f_['geometry']; P=[g['coordinates']] if g['type']=='Polygon' else g['coordinates']
        for p in P: x=np.array(p[0]); ax.fill(x[:,0],x[:,1],fc='#F1F1EF',ec='#9A9A9A',lw=lw,zorder=0)
O=OUT+''; S=json.load(open(O+'grid_statistics.json')); GV=json.load(open(O+'gauge_statistics.json')); m=S['main']; c='Climatological rain'; I=lambda n,L:m[f'I|{n}|{L}'][0]
TX={'No forecast':'#555555',c:'#9A6A00','IFS':CO['IFS'],'AIFS':CO['AIFS'],'Perfect':'#111111'}; CC={'No forecast':CO['No forecast'],c:CO['clim'],'IFS':CO['IFS'],'AIFS':CO['AIFS'],'Perfect':CO['Perfect']}; MK={'No forecast':'X',c:'v','IFS':'s','AIFS':'o','Perfect':'|'}; NM={'No forecast':'No rain expected',c:'Average rain','IFS':'Physics-based forecast (IFS)','AIFS':'AI forecast (AIFS)','Perfect':'Perfect forecast'}; ORD=('No forecast',c,'IFS','AIFS','Perfect')
def box(ax,x,y,w,h,t,fc='#FFFFFF',ec='#555555',fs=7.5,tc='k',lw=.7,bold=False,ha='center'):
    from matplotlib.patches import FancyBboxPatch
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0,rounding_size=1.2',fc=fc,ec=ec,lw=lw)); ax.text(x+(w/2 if ha=='center' else 1.6),y+h/2,t,ha=ha,va='center',fontsize=fs,color=tc,fontweight='bold' if bold else 'normal',linespacing=1.15)
def fig1():
    f=plt.figure(figsize=(180*mm,128*mm)); ax=f.add_axes([0,0,1,1]); ax.set(xlim=(0,180),ylim=(0,128)); ax.axis('off')
    ax.text(3,123.5,'(a)',fontweight='bold',fontsize=9,va='center')
    for x,w,t in ((10,42,'Information on rain'),(68,44,'Farm decision'),(128,48,'Delivery system')): ax.text(x+w/2,123.5,t,ha='center',va='center',fontsize=8.5,fontweight='bold')
    for i,n in enumerate(ORD): box(ax,10,111-i*8.6,42,6.6,NM[n],ec=CC[n],tc=TX[n],lw=1.1)
    box(ax,68,76.6,44,41,'',fc='#F6F3EC',ec='#8A7F66'); ax.text(90,113.6,'Daily root-zone water balance',ha='center',va='center',fontsize=7.5,fontweight='bold')
    ax.text(90,96.6,'Will the root zone be too dry\non the day of delivery?\n\nHow much water can be left out\nbecause rain is expected\nafter the delivery?',ha='center',va='center',fontsize=7.5,linespacing=1.25)
    for i,(t,s) in enumerate((('On demand','water on the day it is needed'),('Order, final','notice of L = 1 to 5 days'),('Order, can be withdrawn','until the day before delivery'),('Fixed turn','every seventh day'))): box(ax,128,109.6-i*11,48,8.4,'',fc='#EAF2F8',ec='#4C7A9C'); ax.text(152,115.6-i*11,t,ha='center',va='center',fontsize=7.5,fontweight='bold'); ax.text(152,112.2-i*11,s,ha='center',va='center',fontsize=7)
    ar=dict(arrowstyle='-|>',lw=1.1,color='#333333',shrinkA=0,shrinkB=0); ax.annotate('',xy=(67,97),xytext=(53.5,97),arrowprops=ar); ax.annotate('',xy=(127,100.5),xytext=(113.4,100.5),arrowprops=ar); ax.annotate('',xy=(113.4,93),xytext=(127,93),arrowprops=ar); ax.text(120.2,102,'order',ha='center',va='bottom',fontsize=7); ax.text(120.2,91.5,'water',ha='center',va='top',fontsize=7)
    ax.annotate('',xy=(90,69.6),xytext=(90,75.6),arrowprops=ar); box(ax,30,61,120,8,'Outcomes: irrigation applied, deep percolation, crop water deficit, number of irrigations',fc='#FFFFFF')
    ax.text(3,55,'(b)',fontweight='bold',fontsize=9,va='center'); x0,dw=44,16
    for d in range(8): ax.text(x0+(d+.5)*dw,55,f'Day {d}',ha='center',va='center',fontsize=7.5)
    def row(y,lab_,ev):
        ax.text(3,y+2.7,lab_,ha='left',va='center',fontsize=7.5)
        for d in range(8): ax.add_patch(Rectangle((x0+d*dw+.3,y),dw-.6,5.4,fc='#F2F2F2',ec='none'))
        for d,t,co,tc in ev: ax.add_patch(Rectangle((x0+d*dw+.3,y),dw-.6,5.4,fc=co,ec='none')); ax.text(x0+(d+.5)*dw,y+2.7,t,ha='center',va='center',fontsize=7,color=tc)
    B='#2F6E9E'; Y='#F3D9A4'; 
    row(45.5,'On demand',[(0,'same day',B,'w')]); row(38,'Order, final (L = 3)',[(0,'order',Y,'k'),(3,'water',B,'w')]); row(30.5,'Order, can be withdrawn',[(0,'order',Y,'k'),(2,'withdraw?',Y,'k'),(3,'water',B,'w')]); row(23,'Fixed turn',[(0,'decide',Y,'k'),(1,'turn',B,'w'),(7,'decide',Y,'k')])
    ax.annotate('',xy=(x0+4*dw,20.2),xytext=(x0,20.2),arrowprops=dict(arrowstyle='<->',lw=.8,color='#555555')); ax.text(x0+1.45*dw,17.2,'rain here decides if water is needed',ha='center',va='center',fontsize=7)
    ax.annotate('',xy=(x0+8*dw,18.0),xytext=(x0+3*dw,18.0),arrowprops=dict(arrowstyle='<->',lw=.8,color='#555555')); ax.text(x0+5.5*dw,15.4,'rain expected here decides how much room is left (final order)',ha='center',va='center',fontsize=7)
    ax.text(3,7.2,'(c)',fontweight='bold',fontsize=9,va='center')
    for i,(a_,b_) in enumerate((('12 field seasons','local records'),('7,018 rain gauges','74 countries and territories'),('31,738 grid cells','0.25°, 25 crops'),('Countries, climates','global sum'))): box(ax,12+i*42,2.4,36,9.4,f'{a_}\n{b_}',fc='#F6F3EC',ec='#8A7F66'); 
    for i in (2,): ax.annotate('',xy=(53.4+i*42,7.1),xytext=(48.6+i*42,7.1),arrowprops=ar)
    save(f,'Fig1')
def fig2():
    f=plt.figure(figsize=(180*mm,112*mm)); a=f.add_axes([.085,.105,.385,.855]); L=np.arange(6)
    for n in ORD: a.plot(L,[I(n,l) for l in L],'-'+('o' if n in('No forecast','Perfect') else MK[n]),color=CC[n],ms=3.8,lw=1.4,zorder=3 if n!=c else 2)
    r0,r1=I('No forecast',0),I(c,0); a.axhline(r0,color='#7A7A7A',ls=(0,(4,3)),lw=.8); a.axhline(r1,color=CO['clim'],ls=(0,(1.5,1.5)),lw=.9)
    e=lambda n:I(n,5)
    for n,t,dy in (('No forecast','No rain\nexpected',0),('IFS','Physics (IFS)',2.6),(c,'Average rain',1.6),('AIFS','AI (AIFS)',-1.6),('Perfect','Perfect\nforecast',0)): a.text(5.16,e(n)+dy,t,color=TX[n],va='center',fontsize=7.5)
    for n in ('IFS','AIFS'):
        for ref,y,dy,va in (('zero',r0,1.2,'bottom'),('avg',r1,-1.4,'top')): v=m[f'L*|{ref}|{n}'][0]; a.plot(v,y,'D',color=CC[n],ms=4.6,mec='w',mew=.6,zorder=5)
    a.set(xlim=(-.15,5.08),ylim=(955,1086),xlabel='Notice needed to order water, L (days)',ylabel='Field irrigation (km$^3$ yr$^{-1}$)',xticks=L); a.annotate('On demand,\nno rain expected',xy=(.02,r0+.8),xytext=(.02,1048),fontsize=7.5,color='#555555',arrowprops=dict(arrowstyle='-|>',lw=.6,color='#555555')); a.text(5.0,r1-1.2,'On demand, average rain expected',fontsize=7.5,color=TX[c],ha='right',va='top'); lab(a,'a',x=-.2,y=1.0)
    b=f.add_axes([.735,.105,.25,.855]); E=S['ens']; Y0,Y2,Cp=S['2020'],S['2022'],S['cpc']; g=GV['All']
    M_={k:{'zero':m[f'L*|zero|{k}'],'avg':m[f'L*|avg|{k}']} for k in('AIFS','IFS')}; Gd={k:{'zero':g[f'L0 {k}'],'avg':g[f'LA {k}']} for k in('AIFS','IFS')}
    rows=[('2025–26, satellite rain',None,None,0),('AIFS',M_['AIFS'],'AIFS',1),('IFS',M_['IFS'],'IFS',1),('2025–26, gauge-based grid',None,None,0),('AIFS',Cp['AIFS'],'AIFS',1),('IFS',Cp['IFS'],'IFS',1),('2025–26, 7,018 gauges',None,None,0),('AIFS',Gd['AIFS'],'AIFS',1),('IFS',Gd['IFS'],'IFS',1),('2025–26, rain forecasts only',None,None,0),('AIFS single run',E['AIFS'],'AIFS',1),('AIFS ensemble mean',E['aifs-ens'],'AIFS',1),('IFS ensemble mean',E['ifs'],'IFS',1),('IFS single run',E['IFS'],'IFS',1),('2022, rain forecasts only',None,None,0),('WeatherNext 2, mean *',Y2['WeatherNext2 mean'],'AIFS',1),('GraphCast',Y2['GraphCast'],'AIFS',1),('IFS ensemble mean',Y2['IFS-ENS mean'],'IFS',1),('IFS single run',Y2['HRES'],'IFS',1),('2020, rain forecasts only',None,None,0),('GenCast, mean',Y0['GenCast mean'],'AIFS',1),('GraphCast *',Y0['GraphCast'],'AIFS',1),('IFS ensemble mean',Y0['IFS-ENS mean'],'IFS',1),('IFS single run',Y0['HRES'],'IFS',1)]; y=0
    for n,v,k,_ in rows:
        if v is None: y-=.35; b.text(-3.3,y,n,fontsize=7.5,fontweight='bold',va='center',clip_on=False,bbox=dict(fc='w',ec='none',pad=.8),zorder=5)
        else:
            w=v['avg']; b.plot([w[1],w[2]],[y,y],color=CC[k],lw=1.2); b.plot(w[0],y,{'AIFS':'o','IFS':'s'}[k],color=CC[k],ms=4.4); z=v['zero'][0]; b.plot(z,y,{'AIFS':'o','IFS':'s'}[k],mfc='w',mec=CC[k],ms=4.2,mew=.9); b.text(-.15,y,n,ha='right',va='center',fontsize=7.5)
        y-=1
    b.set(xlim=(0,5.3),ylim=(y+.4,.9),yticks=[],xticks=range(6),xlabel='Days of notice offset'); b.spines['left'].set_visible(False); lab(b,'b',x=-.80,y=1.0); b.grid(axis='x',lw=.3,color='#DDDDDD'); b.set_axisbelow(True); save(f,'Fig2')
def fig3():
    f=plt.figure(figsize=(180*mm,88*mm)); a=f.add_axes([.250,.135,.345,.70]); t1=S['turn1']; w1,w0=', withdrawn until 1 d',', withdrawn until 0 d'
    R_=[('On demand',{n:I(n,0) for n in ORD}),('Order 3 days ahead, final',{n:I(n,3) for n in ORD}),('Fixed seven-day turn,\ndecision one day ahead',{n:t1['I'][n] for n in ORD}),('Order 3 days ahead, final,\n10 mm left unfilled',{'No forecast':m['I|Leave 10 mm room|3'][0],c:m[f'I|{c} + 10 mm room|3'][0],'IFS':m['I|IFS + 10 mm room|3'][0],'AIFS':m['I|AIFS + 10 mm room|3'][0]}),('Order 3 days ahead,\nwithdrawal until the day before',{n:m[f'I|{n}{w1}|3'][0] for n in ORD[:4]}),('Order 3 days ahead,\nwithdrawal until the\nmorning of delivery',{n:m[f'I|{n}{w0}|3'][0] for n in ORD[:4]})]
    off={'No forecast':0,c:.17,'IFS':-.0,'AIFS':-.17,'Perfect':0}
    for i,(n_,v) in enumerate(R_):
        a.plot([min(v.values()),max(v.values())],[-i,-i],color='#CFCFCF',lw=3.2,zorder=1,solid_capstyle='round')
        for n,x in v.items(): a.plot(x,-i+off[n],MK[n],color=CC[n],ms=11 if n=='Perfect' else 5.2,mew=1.6 if n=='Perfect' else .5,mec=CC[n] if n in('Perfect',) else 'w',zorder=4,label=NM[n] if i==0 else None)
    a.set(yticks=[-i for i in range(6)],ylim=(-5.55,.55),xlim=(968,1052),xlabel='Field irrigation (km$^3$ yr$^{-1}$)'); a.set_yticklabels([r[0] for r in R_],fontsize=7.5); a.grid(axis='x',lw=.3,color='#DDDDDD'); a.set_axisbelow(True); lab(a,'a',x=-.71,y=1.0)
    h,l=a.get_legend_handles_labels(); f.legend(h,l,frameon=False,loc='upper center',ncol=5,bbox_to_anchor=(.5,1.005),handletextpad=.2,columnspacing=1.1)
    b=f.add_axes([.675,.135,.31,.70]); b0='No forecast'
    P=[(c,'',CC[c],'v',c),('IFS','',CC['IFS'],'s','IFS'),('AIFS','',CC['AIFS'],'o','AIFS'),('Perfect','',CC['Perfect'],'|','Perfect'),('Leave 10 mm room','10',CC['No forecast'],'X','No forecast'),('Leave 20 mm room','20',CC['No forecast'],'X','No forecast'),(c+' + 10 mm room','10',CC[c],'v',c),(c+' + 20 mm room','20',CC[c],'v',c),('IFS + 10 mm room','10',CC['IFS'],'s','IFS'),('AIFS + 10 mm room','10',CC['AIFS'],'o','AIFS'),('No forecast'+w1,'w',CC['No forecast'],'X','No forecast'),(c+w1,'w',CC[c],'v',c),('AIFS'+w1,'w',CC['AIFS'],'o','AIFS'),('IFS'+w1,'w',CC['IFS'],'s','IFS')]
    for k,t,co,mk,_ in P:
        x,y=m[f'ev|{k}|3'],m[f'pct|{k}|3'][0]; b.plot(x,y,mk,color=co if t!='w' else 'w',mec=co,ms=11 if mk=='|' else 5.2,mew=1.6 if mk=='|' else 1.1 if t=='w' else .4,zorder=3)
        if t in('10','20'): lf=(k==c+' + 10 mm room'); b.text(x-2.6 if lf else x+2.6,y,t,ha='right' if lf else 'left',va='center',fontsize=7,color='#333333')
    b.plot([],[],'o',color='#555555',ms=5,label='final orders'); b.plot([],[],'o',mfc='w',mec='#555555',ms=5,mew=1.1,label='withdrawal until the day before'); b.legend(frameon=False,loc='lower right',handletextpad=.2,bbox_to_anchor=(1.03,-.01));
    b.axvline(0,color='#7A7A7A',lw=.7,ls='--'); b.set(xlim=(-18,74),ylim=(0,7.6),xlabel='Change in number of irrigations (%)',ylabel='Field irrigation saved (%)'); lab(b,'b',x=-.17,y=1.0); save(f,'Fig3')
def fig4():
    from matplotlib.colors import BoundaryNorm,ListedColormap
    Z=np.load(O+'grid_cells.npz'); C=np.load(DATA+'cells.npz'); lat,lon=C['lat'],C['lon']; b=Z['nf3']; pct=100*(b-Z['aifs3'])/np.maximum(b,1e-9); ok=b>1e-4; b1=(np.round((60-lat)*4).astype(int)//4)*1000+(np.round((lon+180)*4).astype(int)%1440)//4; u,iv=np.unique(b1,return_inverse=True); adv=(100*np.bincount(iv,Z['avg3']-Z['aifs3'])/np.maximum(np.bincount(iv,b),1e-9))[iv]
    f=plt.figure(figsize=(180*mm,196*mm))
    def mp(pos,v,bd,cm,l,lbl,ext):
        ax=f.add_axes(pos); geo(ax); G=np.full((480,1440),np.nan); r=np.round((60-lat)*4).astype(int); q=np.round((lon+180)*4).astype(int)%1440; o=ok&(r<480)&(r>=0); G[r[o],q[o]]=v[o]
        if l=='b':
            for rr,cc,vv in {(int(x)//4,int(y)//4,float(z_)) for x,y,z_ in zip(r[o],q[o],v[o])}: G[rr*4:rr*4+4,cc*4:cc*4+4]=vv
        h=ax.pcolormesh(-180+.25*np.arange(1441)-.125,60.125-.25*np.arange(481),G,cmap=cm,norm=BoundaryNorm(bd,cm.N,extend=ext),rasterized=True,zorder=2); ax.set(xlim=(-128,156),ylim=(-42,60)); ax.set_aspect('equal'); ax.set_xticks(range(-120,151,30)); ax.set_yticks(range(-30,61,30)); ax.set_xticklabels([f'{abs(x)}°'+('W' if x<0 else 'E' if x>0 else '') for x in range(-120,151,30)]); ax.set_yticklabels(['30°S','0°','30°N','60°N'])
        for s_ in ('top','right'): ax.spines[s_].set_visible(True)
        cb=f.colorbar(h,ax=ax,orientation='vertical',shrink=.8,pad=.015,aspect=22); cb.set_label(lbl); cb.ax.tick_params(width=.4,length=2); lab(ax,l,x=-.075,y=1.045)
    q=mpl.colormaps['YlGnBu'](np.linspace(.12,1,7)); mp([.075,.675,.90,.305],pct,[1,2.5,5,10,15,20],ListedColormap(np.vstack([[mpl.colors.to_rgba('#E3D9BF')],q[1:7]])),'a','Saving with the AI forecast (%)','both')
    d=mpl.colormaps['PuOr_r'](np.linspace(.06,.94,9)); mp([.075,.355,.90,.305],adv,[-4,-2,-1,-.25,.25,1,2,4],ListedColormap(np.vstack([d[0],d[1],d[2],d[3],mpl.colors.to_rgba('#EDEDED'),d[5],d[6],d[7],d[8]])),'b','AI forecast minus average rain\n(% of field irrigation)','both')
    ax=f.add_axes([.085,.070,.40,.222]); cl=['Hyper-arid','Arid','Semi-arid','Dry sub-humid','Humid']; x=np.arange(5); K=S['class']
    for k,(n,l) in enumerate((('Perfect','Perfect forecast'),('AIFS','AI forecast (AIFS)'),('IFS','Physics-based (IFS)'),(c,'Average rain'))): ax.bar(x+(k-1.5)*.205,[K[q_]['pct|'+n][0] for q_ in cl],.195,color=CC[n],label=l)
    ax.set_xticks(x); ax.set_xticklabels([f"{q_.replace('Dry sub-','Dry sub-'+chr(10))}\n({K[q_]['share']:.0f}%)" for q_ in cl]); ax.set_ylabel('Field irrigation saved (%)'); ax.legend(frameon=False,loc='upper left'); lab(ax,'c',x=-.15,y=1.0); ax.set_ylim(0,14)
    ax=f.add_axes([.625,.070,.36,.222]); D={k:v for k,v in S['country'].items()}; T=sorted(D,key=lambda k:-D[k]['km']['AIFS'])[:8][::-1]; y=np.arange(8)
    ax.barh(y+.2,[D[k]['km']['AIFS'] for k in T],.38,color=CC['AIFS'],label='AI forecast (AIFS)'); ax.barh(y-.2,[D[k]['km'][c] for k in T],.38,color=CC[c],label='Average rain'); ax.set_yticks(y); ax.set_yticklabels([k.replace('United States of America','United States') for k in T])
    for a_,k in zip(y,T): ax.text(D[k]['km']['AIFS']+.15,a_+.2,f"{D[k]['pct|AIFS'][0]:.0f}%",va='center',fontsize=7)
    ax.set_xlabel('Field irrigation saved (km$^3$ yr$^{-1}$)'); ax.set_xlim(0,13.5); lab(ax,'d',x=-.27,y=1.0); ax.legend(frameon=False,loc='lower right'); save(f,'Fig4'); print(T)
def fig5():
    import pickle; from matplotlib.colors import BoundaryNorm,ListedColormap; g=pickle.load(open(DATA+'gauge3.pkl','rb')); d=g['d']; T={k:g['M'][3,k].sum(0) for k in('No forecast','AIFS')}; sv=100*(1-T['AIFS']/np.maximum(T['No forecast'],.1)); o=np.argsort(sv)
    f=plt.figure(figsize=(180*mm,172*mm)); ax=f.add_axes([.055,.50,.93,.49]); geo(ax); q=mpl.colormaps['YlGnBu'](np.linspace(.18,1,6)); cm=ListedColormap(np.vstack([[mpl.colors.to_rgba('#C9B58B')],q])); h=ax.scatter(d.lon.values[o],d.lat.values[o],c=sv[o],s=4.2,cmap=cm,norm=BoundaryNorm([0,2.5,5,10,15,25],cm.N,extend='both'),lw=.15,edgecolors='#444444',zorder=3)
    ax.set(xlim=(-128,180),ylim=(-48,64)); ax.set_aspect('equal'); ax.set_xticks(range(-120,181,30)); ax.set_yticks(range(-30,61,30)); ax.set_xticklabels([f'{abs(x)}°'+('W' if x<0 else 'E' if 0<x<180 else '') if x<180 else '' for x in range(-120,181,30)]); ax.set_yticklabels(['30°S','0°','30°N','60°N'])
    for s_ in ('top','right'): ax.spines[s_].set_visible(True)
    cb=f.colorbar(h,ax=ax,orientation='horizontal',shrink=.5,pad=.085,aspect=40); cb.set_label('Field irrigation saved with the AI forecast at three days of notice (%)'); cb.ax.tick_params(width=.4,length=2); lab(ax,'a',x=-.05,y=1.0)
    ax=f.add_axes([.265,.062,.70,.385]); K=['All','Outside USA and Australia','North America','Latin America','Europe','Africa','West and Central Asia','South Asia','East and Southeast Asia','Australia and New Zealand']; L=['All gauges','Outside USA and Australia']+K[2:]
    for i,k in enumerate(K):
        y=-i-(.45 if i>1 else 0); v_=GV[k]
        for n,co,mk,dy,l in (('AIFS',CC['AIFS'],'o',.27,'AI forecast (AIFS)'),('IFS',CC['IFS'],'s',0,'Physics-based (IFS)'),('Average rain',CC[c],'v',-.27,'Average rain')): v=v_['sav '+n]; ax.plot(v[1:],[y+dy]*2,color=co,lw=1.1); ax.plot(v[0],y+dy,mk,color=co,ms=4,label=l if i==0 else None)
        ax.plot(v_['sav Perfect'][0],y,'|',color='k',ms=11,mew=1.3,label='Perfect forecast' if i==0 else None); ax.text(-1.0,y,L[i],ha='right',va='center',fontsize=7.5); ax.text(37.6,y,f"{v_['n']:,}",ha='right',va='center',fontsize=7.5)
    ax.text(37.6,.78,'Gauges',ha='right',va='bottom',fontsize=7.5); ax.set(xlim=(-.6,38),ylim=(-9.95,.7),yticks=[],xlabel='Field irrigation saved at three days of notice (%)'); ax.axhline(-1.72,color='#BBBBBB',lw=.5); ax.grid(axis='x',lw=.3,color='#DDDDDD'); ax.set_axisbelow(True); ax.legend(frameon=False,loc='lower left',bbox_to_anchor=(-.02,.985),ncol=4,handletextpad=.2,columnspacing=.9); lab(ax,'b',x=-.335,y=1.02); save(f,'Fig5')
def fig6():
    g=pd.read_csv(O+'field_seasons.csv').groupby(['site','crop','year'],sort=False).mean(numeric_only=True); h=g[g.aicov>.7]; x=np.arange(6); N_=(('Average',c),('Physics','IFS'),('AI','AIFS'))
    f,ax=plt.subplots(1,2,figsize=(180*mm,94*mm),gridspec_kw=dict(width_ratios=[1,1.12])); f.subplots_adjust(left=.075,right=.985,top=.93,bottom=.135,wspace=.62); a=ax[0]; T={n:[h[f'{n}|{L}'].mean() for L in x] for n in ('No forecast','Average','Physics','AI','Perfect')}
    for n,k in (('No forecast','No forecast'),)+N_+(('Perfect','Perfect'),): a.plot(x,T[n],'-'+(MK[k] if k in(c,'IFS','AIFS') else 'o'),color=CC[k],ms=3.7,lw=1.4)
    e=[T[n][-1] for n in ('No forecast','Average','Physics','AI','Perfect')]
    for t,y,k in (('No rain\nexpected',e[0],'No forecast'),('Average rain',e[1]+1,c),('Physics (IFS)',e[2]+1.5,'IFS'),('AI',e[3]-3.5,'AIFS'),('Perfect\nforecast',e[4]-1,'Perfect')): a.text(5.14,y,t,color=TX[k],fontsize=7.5,va='center')
    a.axhline(T['No forecast'][0],color='#7A7A7A',ls=(0,(4,3)),lw=.8); a.set(xlim=(-.15,5.1),xticks=x,xlabel='Notice needed to order water, L (days)',ylabel='Simulated field irrigation (mm per season)'); lab(a,'a',x=-.16,y=1.02)
    a=ax[1]; nm={'Massey, New Zealand':'Massey, New Zealand',"Hawke's Bay, New Zealand":"Hawke’s Bay, New Zealand",'Bushland, Texas':'Bushland, Texas',"Hawke's Bay farm A, New Zealand":'Hawke’s Bay, New Zealand','Lleida, Spain':'Lleida, Spain','Sielinko, Poland':'Sielinko, Poland'}; yr={'PEA17':'2017–18','BEAN18':'2018','BEAN17':'2017','WHEAT18':'2018–19','MAIZE17':'2017–18','SWEETCORN17':'2017–18','BARLEY17':'2017–18'}
    for i,(k,q) in enumerate(g.iterrows()):
        y=-i; b=q['No forecast|3']; a.plot(b-q['Perfect|3'],y,'|',color='k',ms=9,mew=1.3,label='Perfect forecast' if i==0 else None)
        if q.aicov>.7: a.plot(b-q['AI|3'],y+.24,'o',color=CC['AIFS'],ms=4.6,label='AI forecast' if i==0 else None)
        a.plot(b-q['Physics|3'],y,'s',color=CC['IFS'],ms=4,label='Physics-based (IFS)' if i==0 else None); a.plot(b-q['Average|3'],y-.24,'v',color=CC[c],ms=4.2,label='Average rain' if i==0 else None); a.text(-.03,y,f"{nm[k[0]]}\n{k[1].replace('sweetcorn','sweet corn')}, {yr.get(k[2],k[2])}",transform=a.get_yaxis_transform(),ha='right',va='center',fontsize=7,linespacing=1.05)
    a.axvline(0,color='#7A7A7A',lw=.7,ls='--'); a.set(yticks=[],ylim=(-11.6,.6),xlabel='Irrigation avoided at three days of notice (mm)',xlim=(-14,262),xticks=range(0,201,50)); a.grid(axis='x',lw=.3,color='#DDDDDD'); a.set_axisbelow(True); a.legend(frameon=False,loc='upper right',handletextpad=.3,bbox_to_anchor=(1.03,1.0)); lab(a,'b',x=-.60,y=1.02); save(f,'Fig6')
def figS2():
    s=S['sens']; tg=[('Main','Main setting'),('FAO-56 soil','Soil water capacity of FAO-56'),('RAW x0.7','Readily available water −30%'),('RAW x1.3','Readily available water +30%'),('Kc x0.8','Crop coefficients −20%'),('Kc x1.2','Crop coefficients +20%'),('p=0.35','Total available water +43%'),('p=0.65','Total available water −23%'),('min dose 15','Minimum depth 15 mm'),('horizon 3 d','Look-ahead 3 days'),('runoff','30% runoff above 20 mm d$^{-1}$'),('1-day-old run','Forecasts one day old'),('alpha 0.5','50% of the expected rain used'),('alpha 0.75','75% of the expected rain used'),('alpha 1.25','125% of the expected rain used'),('alpha 1.5','150% of the expected rain used')]; g=lambda t,n,L:(I(n,L) if t=='Main' else s.get(f'{t}|{L}|{n}',I(n,L)))
    f,ax=plt.subplots(1,2,figsize=(180*mm,100*mm),sharey=True); f.subplots_adjust(left=.25,right=.985,top=.90,bottom=.115,wspace=.08); y=-np.arange(len(tg))
    for a in ax: a.grid(axis='x',lw=.3,color='#DDDDDD'); a.set_axisbelow(True)
    for n,mk in ((c,'v'),('IFS','s'),('AIFS','o'),('Perfect','|')): ax[0].plot([100*(1-g(t,n,3)/g(t,'No forecast',3)) for t,_ in tg],y,mk,color=CC[n],ms=9 if mk=='|' else 4.5,mew=1.4 if mk=='|' else .5,label=NM[n])
    ax[0].set(xlabel='Field irrigation saved at three days of notice (%)',yticks=y,xlim=(1.5,9.3)); ax[0].set_yticklabels([l for _,l in tg]); f.legend(*ax[0].get_legend_handles_labels(),frameon=False,loc='upper center',ncol=4,bbox_to_anchor=(.6,1.0),handletextpad=.2,columnspacing=1.2); lab(ax[0],'a',x=-.03,y=1.01)
    for n,mk in (('IFS','s'),('AIFS','o')): ax[1].plot([100*(g(t,n,3)/g(t,c,0)-1) for t,_ in tg],y,mk,color=CC[n],ms=4.5); ax[1].plot([100*(g(t,n,3)/g(t,'No forecast',0)-1) for t,_ in tg],y,mk,mfc='w',mec=CC[n],ms=4.5)
    ax[1].axvline(0,color='#7A7A7A',lw=.8,ls='--'); ax[1].set(xlabel='Difference from on-demand delivery (%)',xlim=(-1.6,2.6)); lab(ax[1],'b',x=-.03,y=1.01); save(f,'FigS2')
def figS3():
    q=S['monthly']; k=pd.date_range('2025-04-01',periods=20,freq='MS'); n=np.array(q['No forecast']); f,a=plt.subplots(figsize=(180*mm,64*mm)); f.subplots_adjust(left=.07,right=.985,top=.88,bottom=.16); x=np.arange(20)
    for w in ('Perfect','AIFS','IFS',c): a.plot(x,100*(n-np.array(q[w]))/n,'-'+('o' if w=='Perfect' else MK[w]),ms=3.4,color=CC[w],label=NM[w],lw=1.2)
    for z,t in ((4.33,'27 Aug 2025:\nAIFS 1.1'),(12.88,'12 May 2026:\nAIFS 2, IFS 50r1')): a.axvline(z,color='#7A7A7A',lw=.8,ls='--'); a.text(z+.1,13.6,t,fontsize=7.5,color='#555555',va='top')
    a.set_xticks(x); a.set_xticklabels([t.strftime('%b')+(('\n'+t.strftime('%Y')) if i in(0,9) else '') for i,t in enumerate(k)]); a.set(ylabel='Field irrigation saved (%)',ylim=(0,14.2)); a.legend(frameon=False,loc='lower center',ncol=4,bbox_to_anchor=(.5,.99)); save(f,'FigS3')
def figGA():
    f=plt.figure(figsize=(130*mm,62*mm)); a=f.add_axes([.36,.20,.61,.62]); t1=S['turn1']; w1=', withdrawn until 1 d'
    R_=[('On demand',{n:I(n,0) for n in ORD}),('Order 3 days ahead,\nfinal',{n:I(n,3) for n in ORD}),('Fixed seven-day turn',{n:t1['I'][n] for n in ORD}),('Order 3 days ahead,\ncan be withdrawn',{n:m[f'I|{n}{w1}|3'][0] for n in ORD[:4]})]; off={'No forecast':0,c:.16,'IFS':0,'AIFS':-.16,'Perfect':0}
    for i,(n_,v) in enumerate(R_):
        a.plot([min(v.values()),max(v.values())],[-i,-i],color='#CFCFCF',lw=4,zorder=1,solid_capstyle='round')
        for n,x in v.items():
            if n in('IFS',): continue
            a.plot(x,-i+off[n],MK[n],color=CC[n],ms=12 if n=='Perfect' else 6.5,mew=1.8 if n=='Perfect' else .5,mec=CC[n] if n=='Perfect' else 'w',zorder=4,label={'No forecast':'no rain expected',c:'average rain','AIFS':'AI forecast','Perfect':'perfect forecast'}[n] if i==0 else None)
    a.set(yticks=[-i for i in range(4)],ylim=(-3.5,.5),xlim=(972,1052),xlabel='Irrigation of all crops except paddy rice (km$^3$ yr$^{-1}$)'); a.set_yticklabels([r[0] for r in R_],fontsize=8.5); a.tick_params(labelsize=8.5); a.xaxis.label.set_size(8.5); a.grid(axis='x',lw=.3,color='#DDDDDD'); a.set_axisbelow(True); h,l=a.get_legend_handles_labels(); f.legend(h,l,frameon=False,loc='upper center',ncol=4,bbox_to_anchor=(.52,1.01),fontsize=8.5,handletextpad=.2,columnspacing=1.2); f.savefig(F+'Graphical_abstract.png',dpi=600); f.savefig(F+'Graphical_abstract.pdf'); f.savefig(F+'Graphical_abstract.tif',dpi=600,pil_kwargs={'compression':'tiff_lzw'}); plt.close(f)
def figS1():
    K=json.load(open(DATA+'skill.json')); L=np.arange(1,9); g=lambda m,k:[K[m][str(i)][k] for i in L]; f,ax=plt.subplots(2,2,figsize=(140*mm,118*mm)); f.subplots_adjust(left=.10,right=.98,top=.95,bottom=.09,wspace=.30,hspace=.38); A,I='aifs-single','ifs'
    a=ax[0,0]; a.plot(L,g(A,'et_rmse_bc'),'-o',color=CO['AIFS'],ms=3.5); a.plot(L,g(I,'et_rmse_bc'),'-s',color=CO['IFS'],ms=3.5); a.plot(L,[K['ref'][str(i)]['et_rmse_clim'] for i in L],'--',color='#7A7A7A',lw=1); a.plot(L,[K['ref'][str(i)]['et_rmse_pers'] for i in L],':',color='#7A7A7A',lw=1.2); a.text(3.2,1.035,'Climatology',color='#555555',fontsize=7.5,va='top'); a.text(3.4,1.235,'Mean of last 7 days',color='#555555',fontsize=7.5,ha='left',va='bottom'); a.text(5.1,.64,'AIFS',color=CO['AIFS'],va='top',fontsize=7.5); a.text(3.6,.80,'IFS',color=CO['IFS'],ha='right',fontsize=7.5); a.set(ylabel='ET$_0$ RMSE (mm d$^{-1}$)',ylim=(.4,1.35)); lab(a,'a',x=-.2)
    a=ax[0,1]; a.plot(L,g(A,'r_p'),'-o',color=CO['AIFS'],ms=3.5); a.plot(L,g(I,'r_p'),'-s',color=CO['IFS'],ms=3.5); a.set(ylabel='Correlation of daily rain',ylim=(.2,.75)); a.text(3.2,.62,'AIFS',color=CO['AIFS'],fontsize=7.5); a.text(3.0,.445,'IFS',color=CO['IFS'],fontsize=7.5); lab(a,'b',x=-.2)
    a=ax[1,0]; a.plot(L,np.array(g(A,'p_std'))/g(A,'o_std'),'-o',color=CO['AIFS'],ms=3.5); a.plot(L,np.array(g(I,'p_std'))/g(I,'o_std'),'-s',color=CO['IFS'],ms=3.5); a.axhline(1,color='#7A7A7A',lw=.8,ls='--'); a.text(8.1,1.07,'Forecast as variable as observed rain',ha='right',fontsize=7.5,color='#555555'); a.set(ylabel='Rain variability, forecast / observed',ylim=(.6,1.15),xlabel='Lead time (days)'); a.text(3,.845,'AIFS',color=CO['AIFS'],fontsize=7.5); a.text(1.1,.92,'IFS',color=CO['IFS'],fontsize=7.5); lab(a,'c',x=-.2)
    a=ax[1,1]; c5=lambda m:[h[0]/sum(h) for h in g(m,'p5')]; a.plot(L,c5(A),'-o',color=CO['AIFS'],ms=3.5); a.plot(L,c5(I),'-s',color=CO['IFS'],ms=3.5); a.set(ylabel='CSI for rain ≥ 5 mm d$^{-1}$',ylim=(.2,.55),xlabel='Lead time (days)'); a.text(3.4,.46,'AIFS',color=CO['AIFS'],fontsize=7.5); a.text(3.0,.355,'IFS',color=CO['IFS'],fontsize=7.5); lab(a,'d',x=-.2)
    for a in ax.flat: a.set_xticks(L); a.set_xlim(.8,8.2)
    save(f,'FigS1')
if __name__=='__main__': [globals()[x]() for x in sys.argv[1:]]
