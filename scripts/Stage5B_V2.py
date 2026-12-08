from pathlib import Path
import sys,json
import numpy as np,pandas as pd,rasterio as rio
from scipy.ndimage import map_coordinates
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent.parent
out=Path(__file__).resolve().parent
(out/'figures').mkdir(exist_ok=True)
font='/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc'
if Path(font).exists():
 font_manager.fontManager.addfont(font);plt.rcParams['font.family']=font_manager.FontProperties(fname=font).get_name()
else:
 available={x.name for x in font_manager.fontManager.ttflist}
 for candidate in ['Microsoft YaHei','SimHei','Noto Sans CJK SC','Noto Sans CJK JP','PingFang SC']:
  if candidate in available:
   plt.rcParams['font.family']=candidate; break
plt.rcParams['axes.unicode_minus']=False
R=48.035; moon=1737.4; lon0,lat0=-20.08,9.62
# A: audit original cropped files, do not decode without verified mapping
checks=[]
for f in sorted(Path(sys.argv[2]).glob('Clem*Copernicus_V2.tif')):
 with rio.open(f) as s:
  a=s.read(1,masked=True); checks.append(dict(file=f.name,dtype=s.dtypes[0],bands=s.count,color=s.colorinterp[0].name,scale=s.scales[0],offset=s.offsets[0],unit=s.units[0],minimum=int(a.min()),maximum=int(a.max()),tags=s.tags(1),physical_calibration_verified=False))
(out/'chemical_audit.json').write_text(json.dumps(checks,indent=2,ensure_ascii=False),encoding='utf8')
# B: native DEM, 360 azimuths, geodesic sampling every 0.1 km
with rio.open(root/'Stage2/data/DEM_native_m.tif') as s:
 dem=s.read(1,masked=True).astype('float32').filled(np.nan); t=s.transform
az=np.arange(360); dist=np.arange(0,1.301*R,.1); b=np.deg2rad(az[:,None]); d=dist[None,:]/moon;p=np.deg2rad(lat0);l=np.deg2rad(lon0)
lat=np.arcsin(np.sin(p)*np.cos(d)+np.cos(p)*np.sin(d)*np.cos(b));lon=l+np.arctan2(np.sin(b)*np.sin(d)*np.cos(p),np.cos(d)-np.sin(p)*np.sin(lat))
xx=np.rad2deg(lon);yy=np.rad2deg(lat);cc=(xx-t.c)/t.a-.5;rr=(yy-t.f)/t.e-.5
v=map_coordinates(dem,[rr,cc],order=1,mode='constant',cval=np.nan,prefilter=False)
# local crest candidate: highest sampled point in explicitly chosen annulus
rim=(dist>=.8*R)&(dist<=1.15*R); floor=(dist>=.25*R)&(dist<=.5*R)
idx=np.nanargmax(v[:,rim],axis=1); rim_h=v[:,rim][np.arange(360),idx];rim_r=dist[rim][idx]
# floor reference from actual native raster area (avoid polar oversampling)
x=t.c+(np.arange(dem.shape[1])+.5)*t.a;y=t.f+(np.arange(dem.shape[0])+.5)*t.e
L=np.deg2rad(x[None,:]);P=np.deg2rad(y[:,None]);q=np.sin((P-p)/2)**2+np.cos(P)*np.cos(p)*np.sin((L-l)/2)**2;rad=2*moon*np.arcsin(np.sqrt(q))/R
floor_h=float(np.nanmedian(dem[(rad>=.25)&(rad<=.5)])); peak_h=float(np.nanmax(dem[rad<=.25])); crest=float(np.median(rim_h)); depth=crest-floor_h; diam=np.median(rim_r[:180]+rim_r[180:]);
metrics={'floor_m':floor_h,'rim_median_m':crest,'depth_m':depth,'nominal_D_km':2*R,'depth_to_nominal_D':depth/(2000*R),'crest_to_crest_median_km':diam,'depth_to_crest_D':depth/(diam*1000),'central_max_m':peak_h,'central_relief_m':peak_h-floor_h,'rim_search_boundary_fraction':float(np.mean((idx==0)|(idx==rim.sum()-1)))}
(out/'morphometry.json').write_text(json.dumps(metrics,indent=2),encoding='utf8');pd.DataFrame({'azimuth_deg':az,'crest_distance_km':rim_r,'crest_elevation_m':rim_h}).to_csv(out/'rim_candidates.csv',index=False)
fig,ax=plt.subplots(figsize=(9,5),layout='constrained');ax.plot(dist/R,np.nanmedian(v,axis=0),label='360方向中位高程');ax.fill_between(dist/R,*np.nanpercentile(v,[10,90],axis=0),alpha=.18,label='10–90百分位');ax.axvspan(.25,.5,alpha=.12,label='坑底参考环带');ax.axvspan(.8,1.15,alpha=.12,label='坑缘搜索环带');ax.axhline(floor_h,ls='--',lw=1);ax.axhline(crest,ls='--',lw=1);ax.set(xlabel='归一化径向距离 r/R',ylabel='高程 (m)',title='哥白尼撞击坑形貌：径向高程与参考区间');ax.legend(fontsize=9);fig.savefig(out/'figures/01_morphometry.png',dpi=180);plt.close(fig)
# C: area weighted directional statistics on aligned grid
with rio.open(root/'Stage2/data/DEM.tif') as s:
 h=s.read(1,masked=True).filled(np.nan);t=s.transform
with rio.open(root/'Stage3/data/total_slope.tif') as s: sl=s.read(1,masked=True).filled(np.nan)
with rio.open(root/'Stage2/data/radial_R.tif') as s:r=s.read(1)
X=np.deg2rad(t.c+(np.arange(h.shape[1])+.5)*t.a)[None,:];Y=np.deg2rad(t.f+(np.arange(h.shape[0])+.5)*t.e)[:,None];bearing=(np.rad2deg(np.arctan2(np.sin(X-l)*np.cos(Y),np.cos(p)*np.sin(Y)-np.sin(p)*np.cos(Y)*np.cos(X-l)))+360)%360;sector=((bearing+45)%360//90).astype(int);w=np.broadcast_to(np.cos(Y),h.shape)
rows=[];profiles=[]
for i,name in enumerate('NESW'):
 for j,(lo,hi) in enumerate(zip([0,.5,1,2],[.5,1,2,3])):
  m=(sector==i)&(r>=lo)&(r<hi)&np.isfinite(h)&np.isfinite(sl);rows.append([name,'ABCD'[j],int(m.sum()),np.average(h[m],weights=w[m]),np.average(sl[m],weights=w[m])])
 for lo in np.arange(0,3,.1):
  m=(sector==i)&(r>=lo)&(r<lo+.1)&np.isfinite(h)&np.isfinite(sl);profiles.append([name,lo+.05,np.average(h[m],weights=w[m]),np.average(sl[m],weights=w[m])])
pd.DataFrame(rows,columns=['direction','zone','pixels','mean_elevation_m','mean_slope_deg']).to_csv(out/'sector_statistics.csv',index=False);df=pd.DataFrame(profiles,columns=['direction','r_over_R','mean_elevation_m','mean_slope_deg']);df.to_csv(out/'sector_profiles.csv',index=False)
fig,axs=plt.subplots(2,1,figsize=(9,7),sharex=True,layout='constrained')
for name,label in zip('NESW','北东南西'):
 a=df[df.direction==name];axs[0].plot(a.r_over_R,a.mean_elevation_m,label=label);axs[1].plot(a.r_over_R,a.mean_slope_deg,label=label)
for ax in axs:
 for k in [.5,1,2]:ax.axvline(k,color='gray',ls=':',lw=.8)
 ax.grid(alpha=.2)
axs[0].set(ylabel='平均高程 (m)',title='四方向径向地形差异');axs[1].set(ylabel='平均综合坡度 (°)',xlabel='归一化径向距离 r/R');axs[0].legend(ncol=4);fig.savefig(out/'figures/02_directional_profiles.png',dpi=180);plt.close(fig)
# D: iso-loss contour, fixed grain density, anchor 45%, 20 wt%
phi=np.linspace(.30,.60,61);rho=3.1*(1-phi);logloss=.038*20+.312*3.1*(1-.45)-3.26;S=(logloss+3.26-.312*rho)/.038;eps=1.919**rho;loss=10**logloss
pd.DataFrame({'porosity':phi,'S_wt_pct':S,'bulk_density':rho,'epsilon_real':eps,'epsilon_imag':eps*loss,'loss_tangent':loss}).to_csv(out/'iso_loss.csv',index=False)
fig,ax=plt.subplots(figsize=(8,5),layout='constrained');ax.plot(phi*100,S,lw=2,label=f'等损耗线 tan δ = {loss:.5f}');ax.scatter([35,45,55],np.interp([.35,.45,.55],phi,S),zorder=3);ax.set(xlabel='孔隙率 (%)',ylabel='FeO + TiO$_2$ (wt%)',title='相同介电损耗可对应不同物理化学组合');ax.grid(alpha=.25);ax.legend();fig.savefig(out/'figures/03_iso_loss.png',dpi=180);plt.close(fig)
print(metrics);print(pd.DataFrame(rows,columns=['direction','zone','pixels','mean_elevation_m','mean_slope_deg']).to_string(index=False));print(pd.read_csv(out/'iso_loss.csv').iloc[[10,30,50]].to_string(index=False));print(checks)
