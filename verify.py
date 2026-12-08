"""Compare regenerated numeric outputs with archived reference results."""
import argparse,json
from pathlib import Path
import pandas as pd,numpy as np
base=Path(__file__).resolve().parent
p=argparse.ArgumentParser()
p.add_argument('--output',type=Path,default=base/'results')
args=p.parse_args()
output=args.output.resolve()
reference=base/'reference_results'
items=[]
for ver,loc in [('V1',output),('V2',output/'Stage7')]:
    for file in sorted((reference/ver).rglob('*')):
        if not file.is_file() or file.suffix not in ('.csv','.json') or file.name=='metadata.csv': continue
        relative=file.relative_to(reference/ver)
        target=loc/relative
        result={'version':ver,'file':str(relative)}
        if not target.exists(): result['status']='MISSING'
        elif file.suffix=='.json':
            a=json.loads(file.read_text(encoding='utf8')); b=json.loads(target.read_text(encoding='utf8'))
            result['status']='PASS' if a.keys()==b.keys() and all(np.isclose(a[k],b[k],rtol=1e-6,atol=1e-6) for k in a) else 'DIFFERENT'
        else:
            a=pd.read_csv(file); b=pd.read_csv(target)
            ok=a.shape==b.shape and list(a.columns)==list(b.columns)
            if ok:
                for c in a.columns:
                    if pd.api.types.is_numeric_dtype(a[c]) and pd.api.types.is_numeric_dtype(b[c]):
                        # Cross-platform tolerance only for terrain statistics.
                        atol=1e-6
                        rtol=1e-6
                        if file.name in ('radial_statistics.csv','zone_statistics.csv'):
                            if c=='count':
                                atol=1 if file.name=='radial_statistics.csv' else 0
                                rtol=0
                            elif c in ('area_weighted_mean','area_weighted_sd','pixel_median','pixel_p10','pixel_p90'):
                                tolerances=np.where(a['parameter'].eq('elevation'),0.02,0.0003)
                                ok=ok and bool(np.all(np.abs(a[c]-b[c]).le(tolerances) | (a[c].isna() & b[c].isna())))
                                continue
                        elif file.name=='sector_profiles.csv':
                            if c=='mean_elevation_m': atol=0.02
                            elif c=='mean_slope_deg': atol=0.0003
                            rtol=0
                        ok=ok and np.allclose(a[c],b[c],rtol=rtol,atol=atol,equal_nan=True)
                    else:
                        ok=ok and a[c].fillna('').astype(str).equals(b[c].fillna('').astype(str))
            result['status']='PASS' if ok else 'DIFFERENT'
        items.append(result);print(ver,result['status'],relative)
output.mkdir(parents=True,exist_ok=True)
(output/'verification.json').write_text(json.dumps(items,indent=2,ensure_ascii=False),encoding='utf8')
fail=[i for i in items if i['status']!='PASS']
print(f'{len(items)-len(fail)}/{len(items)} numerical reference files matched.')
raise SystemExit(1 if fail else 0)
