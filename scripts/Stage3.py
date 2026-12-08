from pathlib import Path
import sys,csv
import numpy as np
import rasterio as rio
from rasterio.warp import reproject,Resampling
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
src=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent.parent/'Stage2'/'data'
if (src/'data').is_dir(): src=src/'data'
out=Path(__file__).resolve().parent
for d in ('data','figures'): (out/d).mkdir(exist_ok=True)
def read(n):
 with rio.open(src/(n+'.tif')) as f: return f.read(1),f.profile.copy(),f.transform
h,p,t=read('DEM_native_m'); dem,g,u=read('DEM'); r,_,_=read('radial_R'); z,_,_=read('zones'); wac,_,_=read('WAC')
moon=1737400.; lat=t.f+(np.arange(h.shape[0])+.5)*t.e
# row index increases southward; east and north derivatives use physical arc distances
north=-np.gradient(h,axis=0)/(moon*np.deg2rad(abs(t.e)))
east=np.gradient(h,axis=1)/(moon*np.deg2rad(t.a)*np.cos(np.deg2rad(lat))[:,None])
slopes={'east_slope':np.degrees(np.arctan(east)).astype('float32'),'north_slope':np.degrees(np.arctan(north)).astype('float32'),'total_slope':np.degrees(np.arctan(np.hypot(east,north))).astype('float32')}
# native estimates aggregated by average to common grid (not slope of averaged DEM)
arr={'elevation':dem}; x=u.c+(np.arange(dem.shape[1])+.5)*u.a; y=u.f+(np.arange(dem.shape[0])+.5)*u.e
for n,a in slopes.items():
 with rio.open(out/'data'/f'{n}_native.tif','w',**p) as f:f.write(a,1)
 b=np.full(dem.shape,np.nan,dtype='float32'); reproject(a,b,src_transform=t,src_crs=p['crs'],dst_transform=u,dst_crs=g['crs'],dst_nodata=np.nan,resampling=Resampling.average)
 arr[n]=b
 with rio.open(out/'data'/f'{n}.tif','w',**g) as f:f.write(b,1)
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
def finish(fig,n):fig.savefig(out/'figures'/f'{n}.png',dpi=200,bbox_inches='tight');plt.close(fig)
for n,a in arr.items():
 fig,ax=plt.subplots(figsize=(7.2,6),layout='constrained'); signed=n in ('east_slope','north_slope'); kw={'vmin':-30,'vmax':30} if signed else ({'vmin':0,'vmax':35} if n=='total_slope' else {})
 im=ax.imshow(a,extent=[-25,-15,5,15],cmap='RdBu_r' if signed else ('magma' if n=='total_slope' else 'terrain'),**kw);ax.contour(x,y,r,levels=[.5,1,2,3],colors='white',linewidths=.7);ax.set(xlabel='Longitude (deg E)',ylabel='Latitude (deg N)',title=n.replace('_',' ').title());fig.colorbar(im,ax=ax,label='m' if n=='elevation' else 'Degrees',shrink=.8,extend='both' if signed else ('max' if n=='total_slope' else 'neither'));finish(fig,n)
# area weights proportional to cos latitude for geographic pixels
weights=np.broadcast_to(np.cos(np.deg2rad(y))[:,None],z.shape)
def stats(a,m):
 v=a[m]; w=weights[m]; mu=np.average(v,weights=w); return [len(v),mu,np.sqrt(np.average((v-mu)**2,weights=w)),np.median(v),np.percentile(v,10),np.percentile(v,90)]
with open(out/'data'/'zone_statistics.csv','w',newline='') as f:
 wr=csv.writer(f);wr.writerow(['parameter','zone','count','area_weighted_mean','area_weighted_sd','pixel_median','pixel_p10','pixel_p90']);
 for n,a in arr.items():
  for k in range(1,5):wr.writerow([n,'ABCD'[k-1],*stats(a,(z==k)&np.isfinite(a))])
fig,axs=plt.subplots(2,2,figsize=(10,7),layout='constrained'); bins=np.arange(0,3.0001,.1)
with open(out/'data'/'radial_statistics.csv','w',newline='') as f:
 wr=csv.writer(f);wr.writerow(['parameter','r_over_R','count','area_weighted_mean','area_weighted_sd','pixel_median','pixel_p10','pixel_p90'])
 for ax,(n,a) in zip(axs.flat,arr.items()):
  s=np.array([stats(a,(r>=l)&(r<rr)&np.isfinite(a)) for l,rr in zip(bins[:-1],bins[1:])]); mid=(bins[:-1]+bins[1:])/2
  for m,v in zip(mid,s):wr.writerow([n,m,*v]);
  ax.fill_between(mid,s[:,4],s[:,5],alpha=.18,label='10–90th percentile');ax.plot(mid,s[:,1],label='Area-weighted mean');ax.axvline(1,ls='--',color='gray');ax.set(title=n.replace('_',' ').title(),xlabel='Distance / R',ylabel='m' if n=='elevation' else 'Degrees');ax.legend(fontsize=8)
finish(fig,'radial_profiles')
# east-west and north-south sections through centre on native DEM
lon0=-20.08;lat0=9.62;xx=t.c+(np.arange(h.shape[1])+.5)*t.a;yy=t.f+(np.arange(h.shape[0])+.5)*t.e; i=np.argmin(abs(yy-lat0)); j=np.argmin(abs(xx-lon0)); dx=(xx-lon0)*np.pi/180*moon*np.cos(np.deg2rad(lat0))/1000;dy=(yy-lat0)*np.pi/180*moon/1000
fig,ax=plt.subplots(figsize=(9,4),layout='constrained');ax.plot(dx,h[i,:],label='West–east');ax.plot(dy,h[:,j],label='South–north');
for v in [-48.035,48.035]:ax.axvline(v,ls='--',color='gray')
ax.set(xlabel='Signed distance from centre (km)',ylabel='Elevation (m)',xlim=(-135,135),title='Native DEM cross sections');ax.legend();finish(fig,'cross_sections')
for n,d,v in [('EW',dx,h[i,:]),('NS',dy,h[:,j])]:np.savetxt(out/'data'/f'profile_{n}.csv',np.column_stack([d,v]),delimiter=',',header='distance_km,elevation_m',comments='')
# Display original palette colours only; no inferred physical conversion
fig,axs=plt.subplots(1,3,figsize=(13,4.6),layout='constrained')
for ax,n in zip(axs,['FeO_DN','TiO2_DN','OMAT_DN']):
 a,_,_=read(n)
 with rio.open(src/(n+'.tif')) as f:
  try:pal=f.colormap(1); cmap=ListedColormap([np.array(pal.get(k,(0,0,0,255))[:3])/255 for k in range(256)])
  except ValueError:cmap='gray'
 ax.imshow(a,extent=[-25,-15,5,15],cmap=cmap,vmin=0,vmax=255);ax.contour(x,y,r,levels=[1,2,3],colors='white',linewidths=.6);ax.set(title=n.replace('_DN','')+' | display codes',xlabel='Longitude (deg E)',ylabel='Latitude (deg N)')
finish(fig,'chemical_display_only')
