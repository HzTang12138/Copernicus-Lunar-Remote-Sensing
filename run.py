"""Reproduce Copernicus V1/V2 analysis; run from any working directory."""
from pathlib import Path
import argparse, subprocess, sys, shutil, os, json
import importlib.metadata as md

BASE=Path(__file__).resolve().parent
S=BASE/'scripts'
parser=argparse.ArgumentParser(description=__doc__)
g=parser.add_mutually_exclusive_group(required=True)
g.add_argument('--step',type=int,choices=range(1,8))
g.add_argument('--all',action='store_true')
parser.add_argument('--data',type=Path,default=BASE/'data/raw',help='Input directory')
parser.add_argument('--output',type=Path,default=BASE/'results',help='Output directory')
args=parser.parse_args()
raw=args.data.resolve(); out=args.output.resolve(); v2=out/'Stage7'
if raw==out or raw in out.parents or out in raw.parents:
    parser.error('Input and output directories must be separate.')
out.mkdir(parents=True,exist_ok=True)
env=dict(os.environ,MPLBACKEND='Agg',PYTHONUTF8='1')
def call(src, dest, *params):
    dest.parent.mkdir(parents=True,exist_ok=True)
    if src.resolve()!=dest.resolve(): shutil.copy2(src,dest)
    print('RUN:',dest,flush=True)
    subprocess.run([sys.executable,str(dest),*map(str,params)],check=True,env=env)
def one(pattern):
    files=sorted(raw.glob(pattern))
    if len(files)!=1:
        raise RuntimeError(f'Expected one input matching {pattern} in {raw}; found {len(files)}. Remove duplicates or configure --data.')
    return files[0]
def check():
    import rasterio as rio
    raw.mkdir(parents=True,exist_ok=True)
    # Generate missing local chemical crops only when the original global products exist.
    for version,suffix in [('V1','Copernicus.tif'),('V2','Copernicus_V2.tif')]:
        patterns=[f'Clem*{q}*{suffix}' for q in ['FeO','TiO2','Optical']]
        if not all(list(raw.glob(q)) for q in patterns):
            print(f'Missing {version} chemical crops; trying global products.',flush=True)
            subprocess.run([sys.executable,str(S/f'crop_{version}.py'),str(raw)],check=True,env=env)
    inputs=[one('LRO_WAC*.tif'),one('SLDEM*.JP2'),one('SLDEM*.LBL')]
    for q in ['FeO','TiO2','Optical']:
        inputs.extend([one(f'Clem*{q}*Copernicus.tif'),one(f'Clem*{q}*Copernicus_V2.tif')])
    records=[]
    for f in inputs:
        if f.suffix.lower()=='.lbl': continue
        with rio.open(f) as ds:
            bounds=list(ds.bounds)
            if f.name.startswith('Clem'):
                need=(-26,4,-14,16) if f.name.endswith('_V2.tif') else (-25,5,-15,15)
            else:
                need=(334,4,346,16) if f.suffix.lower()=='.jp2' else (-26,4,-14,16)
            if not (bounds[0]<=need[0]+1e-7 and bounds[1]<=need[1]+1e-7 and bounds[2]>=need[2]-1e-7 and bounds[3]>=need[3]-1e-7):
                raise ValueError(f'{f.name}: insufficient geographic coverage {bounds}, need {need}')
            records.append(dict(name=f.name,shape=[ds.height,ds.width],bounds=bounds,dtype=ds.dtypes[0],crs=str(ds.crs),units=ds.units))
    (out/'input_metadata.json').write_text(json.dumps(records,indent=2,ensure_ascii=False),encoding='utf8')
    (out/'environment.json').write_text(json.dumps({x:md.version(x) for x in ['numpy','rasterio','scipy','pandas','matplotlib','pyproj']},indent=2),encoding='utf8')
    print('Input validation passed.',flush=True)
def step(n):
    if n==1: check()
    elif n==2:
        check()
        call(S/'Stage2.py',out/'Stage2/run.py',raw)
        call(S/'Stage2_V2.py',v2/'Stage2/run.py',raw)
    elif n==3:
        call(S/'Stage3.py',out/'Stage3/run.py',out/'Stage2/data')
        call(S/'Stage3_V2.py',v2/'Stage3/run.py',v2/'Stage2/data')
    elif n==4:
        call(S/'Stage5B.py',out/'Stage5B/run.py',out,raw)
        call(S/'Stage5B_V2.py',v2/'Stage5B/run.py',v2,raw)
    elif n==5:
        call(S/'Stage4.py',out/'Stage4/run.py')
    elif n==6:
        call(S/'Stage5C.py',out/'Stage5C/run.py')
    elif n==7:
        call(S/'Stage5.py',out/'Stage5/run.py',out)
        call(S/'compare.py',v2/'compare.py')
    print(f'Step {n} complete.',flush=True)
for n in (range(1,8) if args.all else [args.step]): step(n)
