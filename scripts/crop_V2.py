# -*- coding: utf-8 -*-
"""Crop lunar GeoTIFFs without resampling or changing pixel values."""
from pathlib import Path
import json
import math
import sys
import traceback
try:
    import rasterio
    from rasterio.windows import from_bounds, Window
    from rasterio.warp import transform_bounds
    import numpy as np
except ImportError:
    print('Please install dependencies: python -m pip install rasterio numpy')
    pass
    sys.exit(1)

ROOT = Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path(__file__).resolve().parent
OUT = ROOT
OUT.mkdir(exist_ok=True)
# Copernicus study region: 26 W to 14 W, 4 N to 16 N
print('V2 region: 26 W to 14 W, 4 N to 16 N', flush=True)
REPORT = []
for path in sorted(ROOT.iterdir()):
    if not path.is_file() or path.suffix.lower() not in ('.tif', '.tiff') or not path.name.lower().startswith('clem_uvvis') or '_copernicus' in path.name.lower():
        continue
    info = {'file': path.name}
    REPORT.append(info)
    print('\nProcessing:', path.name, flush=True)
    try:
        with rasterio.open(path) as src:
            info.update(crs=str(src.crs), bounds=list(src.bounds), shape=[src.height,src.width], bands=src.count, dtypes=list(src.dtypes), colorinterp=[x.name for x in src.colorinterp], scales=list(src.scales), offsets=list(src.offsets), units=list(src.units), nodata=str(src.nodata), tags=src.tags(), band_tags=[src.tags(i) for i in src.indexes])
            if not src.crs:
                raise ValueError('No CRS; cannot safely crop by coordinates.')
            if src.crs.is_geographic:
                box = (334,4,346,16) if src.bounds.left >= -0.01 and src.bounds.right > 180 else (-26,4,-14,16)
            else:
                # Derive geographic CRS from the source lunar datum, never use Earth WGS84.
                from rasterio.crs import CRS
                from rasterio.warp import transform_bounds
                from pyproj import CRS as PyCRS
                geo = PyCRS.from_wkt(src.crs.to_wkt()).geodetic_crs
                if geo is None:
                    raise ValueError('Cannot identify lunar geographic CRS')
                box = transform_bounds(CRS.from_wkt(geo.to_wkt()), src.crs, -26,4,-14,16, densify_pts=21)
            if not (src.bounds.left <= box[0] and src.bounds.right >= box[2] and src.bounds.bottom <= box[1] and src.bounds.top >= box[3]):
                raise ValueError(f'Requested region not fully covered: {box}')
            print('Requested bounds:', box, flush=True)
            w = from_bounds(*box, transform=src.transform)
            x0,y0=math.floor(w.col_off),math.floor(w.row_off)
            x1,y1=math.ceil(w.col_off+w.width),math.ceil(w.row_off+w.height)
            w=Window(x0,y0,x1-x0,y1-y0).intersection(Window(0,0,src.width,src.height))
            profile=src.profile.copy()
            profile.update(driver='GTiff',height=int(w.height),width=int(w.width),transform=src.window_transform(w),compress='deflate',tiled=True,blockxsize=256,blockysize=256)
            profile.pop('photometric',None)
            profile.pop('interleave',None)
            target=OUT / (path.stem+'_Copernicus_V2.tif')
            data=src.read(window=w)
            with rasterio.open(target,'w',**profile) as dst:
                dst.write(data)
                dst.scales=src.scales; dst.offsets=src.offsets
                dst.colorinterp=src.colorinterp
                dst.update_tags(**src.tags())
                for i in src.indexes:
                    dst.update_tags(i,**src.tags(i))
                    if src.descriptions[i-1]: dst.set_band_description(i,src.descriptions[i-1])
                    if src.units[i-1]: dst.set_band_unit(i,src.units[i-1])
                    try: dst.write_colormap(i,src.colormap(i))
                    except ValueError: pass
                dst.write_mask(src.dataset_mask(window=w))
            info.update(output=target.name,output_bytes=target.stat().st_size,crop_bounds=list(rasterio.transform.array_bounds(int(w.height),int(w.width),profile['transform'])), raw_min_max=[[float(np.min(a)),float(np.max(a))] for a in data], status='OK')
            print('Saved:',target.name,round(target.stat().st_size/1024**2,2),'MiB',flush=True)
    except Exception as e:
        info['status']='ERROR'; info['error']=str(e)
        print('ERROR:',e,flush=True)
        traceback.print_exc()
(OUT/'data_check_V2.json').write_text(json.dumps(REPORT,ensure_ascii=False,indent=2,default=str),encoding='utf-8')
print('\nDone. Files found:',len(REPORT),'Output:',OUT)
if not REPORT: print('Put crop.py in the folder containing the Clementine TIFF files.')
pass
