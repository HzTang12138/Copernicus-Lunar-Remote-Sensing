from pathlib import Path
import numpy as np,pandas as pd,rasterio as rio,json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=Path(__file__).resolve().parent
old=pd.read_csv(p.parent/'Stage5/integrated_zones.csv').set_index('zone'); new=pd.read_csv(p/'Stage3/data/zone_statistics.csv'); R=48.035; moon=1737.4
with rio.open(p/'Stage2/data/zones.tif') as f:
 z=f.read(1); t=f.transform; y=t.f+(np.arange(z.shape[0])+.5)*t.e
 area=moon**2*np.deg2rad(t.a)*2*np.sin(np.deg2rad(abs(t.e))/2)*np.cos(np.deg2rad(y))[:,None]
 rows=[]
 for k,(name,lo,hi) in enumerate(zip('ABCD',[0,.5,1,2],[.5,1,2,3]),1):
  m=z==k; a=float(np.sum(m*area)); theoretical=2*np.pi*moon**2*(np.cos(lo*R/moon)-np.cos(hi*R/moon)); e=new[(new.parameter=='elevation')&(new.zone==name)].iloc[0]; s=new[(new.parameter=='total_slope')&(new.zone==name)].iloc[0]; v=old.loc[name]; rows.append([name,v.annulus_coverage_pct_approx,100*a/theoretical,v.elevation_mean_m,e.area_weighted_mean,e.area_weighted_mean-v.elevation_mean_m,v.slope_mean_deg,s.area_weighted_mean,s.area_weighted_mean-v.slope_mean_deg,s.area_weighted_sd,int(m.sum())])
df=pd.DataFrame(rows,columns=['zone','coverage_v1_pct','coverage_v2_pct','elevation_v1_m','elevation_v2_m','delta_elevation_m','slope_v1_deg','slope_v2_deg','delta_slope_deg','slope_sd_v2_deg','pixels_v2']);df.to_csv(p/'comparison.csv',index=False);print(df.to_string(index=False))
fig,axs=plt.subplots(1,2,figsize=(11,5),layout='constrained');x=np.arange(4)
for ax,col,label in [(axs[0],'delta_elevation_m','V2 − V1 mean elevation (m)'),(axs[1],'delta_slope_deg','V2 − V1 mean slope (degrees)')]:
 ax.bar(x,df[col]);ax.axhline(0,color='gray',lw=.8);ax.set_xticks(x,df.zone);ax.set_ylabel(label);ax.grid(axis='y',alpha=.2)
fig.savefig(p/'comparison.png',dpi=180);plt.close(fig)

# Side-by-side real WAC and zone maps; no new raster computations.
fig,axes=plt.subplots(2,2,figsize=(12,11),layout='constrained')
for i,(version,base) in enumerate([('V1',p.parent),('V2',p)]):
 for j,(name,caption) in enumerate([('01_WAC.png','WAC'),('03_zones.png','Zones')]):
  ax=axes[j,i]
  ax.imshow(plt.imread(base/'Stage2/figures'/name))
  ax.set_title(version+' | '+caption)
  ax.axis('off')
fig.savefig(p/'V1_V2_maps.png',dpi=160);plt.close(fig)
