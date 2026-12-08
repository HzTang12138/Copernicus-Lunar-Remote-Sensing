from pathlib import Path
import sys,csv
import numpy as np
import rasterio as rio
from rasterio.transform import from_bounds
from rasterio.windows import from_bounds as window_bounds
from rasterio.warp import reproject,Resampling
from rasterio.crs import CRS
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap,BoundaryNorm
from matplotlib.patches import Patch
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent.parent
out=Path(__file__).resolve().parent
for d in ['data','figures']: (out/d).mkdir(exist_ok=True)
B=(-25,5,-15,15); N=1516; R=48.035; lon0=-20.08; lat0=9.62; moon=1737.4
crs=CRS.from_string('+proj=longlat +a=1737400 +b=1737400 +no_defs')
t=from_bounds(*B,N,N)
rows=[]; arrays={}
def save(name,a,transform=t,nodata=None,palette=None):
 with rio.open(out/'data'/f'{name}.tif','w',driver='GTiff',height=a.shape[0],width=a.shape[1],count=1,dtype=a.dtype,crs=crs,transform=transform,compress='deflate',nodata=nodata) as dst:
  dst.write(a,1)
  if palette: dst.write_colormap(1,palette)
for name,pattern in [('WAC','LRO_WAC*.tif'),('DEM','SLDEM*.JP2'),('FeO_DN','Clem*FeO*Copernicus.tif'),('TiO2_DN','Clem*TiO2*Copernicus.tif'),('OMAT_DN','Clem*Optical*Copernicus.tif')]:
 p=next(root.glob(pattern))
 with rio.open(p) as s:
  shift=360 if name=='DEM' else 0
  w=window_bounds(B[0]+shift,B[1],B[2]+shift,B[3],s.transform)
  from rasterio.windows import Window
  c0=int(np.floor(w.col_off)); r0=int(np.floor(w.row_off)); c1=int(np.ceil(w.col_off+w.width)); r1=int(np.ceil(w.row_off+w.height)); w=Window(c0,r0,c1-c0,r1-r0)
  a=s.read(1,window=w); st=s.window_transform(w); st=rio.Affine(st.a,st.b,st.c-shift,st.d,st.e,st.f)
  palette=s.colormap(1) if s.colorinterp[0].name=='palette' else None
  nd=s.nodata
  if name=='DEM':
   a=a.astype('float32')*0.5; save('DEM_native_m',a,st)
  dest=np.zeros((N,N),dtype=a.dtype)
  reproject(a,dest,src_transform=st,src_crs=crs,dst_transform=t,dst_crs=crs,src_nodata=nd,dst_nodata=nd,resampling=Resampling.bilinear if name=='DEM' else Resampling.nearest)
  save(name,dest,nodata=nd,palette=palette); arrays[name]=dest
  rows.append([name,p.name,s.width,s.height,abs(s.transform.a),str(s.bounds),str(s.dtypes[0]),float(dest.min()),float(dest.max()),'m relative to 1737.4 km; DN x 0.5' if name=='DEM' else 'DN only; no physical calibration'])
  print(name, dest.min(),dest.max(),flush=True)
x=B[0]+(np.arange(N)+.5)*10/N;y=B[3]-(np.arange(N)+.5)*10/N
L,P=np.meshgrid(np.radians(x),np.radians(y)); q=np.sin((P-np.radians(lat0))/2)**2+np.cos(P)*np.cos(np.radians(lat0))*np.sin((L-np.radians(lon0))/2)**2
r=(2*moon*np.arcsin(np.sqrt(q))/R).astype('float32'); z=np.digitize(r,[.5,1,2,3],right=False).astype('uint8')+1; z[z==5]=0
save('radial_R',r); save('zones',z,nodata=0)
with open(out/'data'/'metadata.csv','w',newline='',encoding='utf-8-sig') as f:
 writer=csv.writer(f);writer.writerow(['layer','source','width','height','degree_per_pixel','source_bounds','source_dtype','grid_min','grid_max','interpretation']);writer.writerows(rows)
with open(out/'data'/'zone_counts.csv','w',newline='') as f:
 w=csv.writer(f);w.writerow(['zone','r_over_R','pixels']);w.writerows([(i,s,int((z==i).sum())) for i,s in enumerate(['0-0.5','0.5-1','1-2','2-3'],1)])
plt.rcParams.update({'font.size':10,'figure.dpi':160})
def plot(name,a,title,cmap,label=None,contours=False,zone=False):
 fig,ax=plt.subplots(figsize=(7.5,6.6),layout='constrained'); im=ax.imshow(a,extent=[-25,-15,5,15],cmap=cmap,origin='upper',interpolation='nearest',aspect=1/np.cos(np.radians(lat0)))
 if contours:
  ax.contour(x,y,r,levels=[.5,1,2,3],colors=['#64d8ff','#64d8ff','#f4d35e','#ff9b71'],linewidths=1.1); ax.plot(lon0,lat0,'+',color='white',ms=9)
 if label: fig.colorbar(im,ax=ax,shrink=.82,label=label)
 if zone: ax.legend(handles=[Patch(color=c,label=l) for c,l in zip(['#2878b5','#76b7df','#edb949','#d77d55'],['A: 0–0.5R','B: 0.5–1R','C: 1–2R','D: 2–3R'])],loc='lower right',fontsize=8)
 ax.set(xlabel='Longitude (deg; east positive)',ylabel='Latitude (deg N)',title=title,xlim=(-25,-15),ylim=(5,15)); ax.plot([-24.6,-24.6+50/(moon*np.pi/180*np.cos(np.radians(5.5)))],[5.5,5.5],color='white' if name!='03_zones' else 'black',lw=3);ax.text(-24.6,5.65,'50 km',color='white' if name!='03_zones' else 'black',fontsize=8)
 fig.savefig(out/'figures'/f'{name}.png',dpi=220);plt.close(fig)
plot('01_WAC',arrays['WAC'],'Copernicus | LROC WAC mosaic','gray',contours=True)
plot('02_DEM',arrays['DEM'],'Copernicus | SLDEM2015 elevation','terrain','Elevation (m)',True)
plot('03_zones',z,'Radial sampling zones',ListedColormap(['#eeeeee','#2878b5','#76b7df','#edb949','#d77d55']),zone=True)
plot('04_radial_distance',r,'Normalized great-circle distance','viridis','Distance / R',True)
for n in ['FeO_DN','TiO2_DN','OMAT_DN']:
 plot('05_'+n,arrays[n],n+' | uncalibrated pixel codes','gray','Raw DN (not physical units)',True)
print('Done',flush=True)
