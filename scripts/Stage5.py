from pathlib import Path
import csv, math, sys
import numpy as np
import rasterio
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent.parent
out=Path(__file__).resolve().parent
with open(root/'Stage3/data/zone_statistics.csv',encoding='utf-8-sig') as f: rows=list(csv.DictReader(f))
lookup={(r['parameter'],r['zone']):r for r in rows}
with rasterio.open(root/'Stage2/data/zones.tif') as f:
 z=f.read(1); t=f.transform
 lat=t.f+(np.arange(z.shape[0])+.5)*t.e
 weights=np.broadcast_to(np.cos(np.deg2rad(lat))[:,None],z.shape)
 area_factor=1737.4**2*abs(t.a*t.e)*(math.pi/180)**2
bounds=[0,.5,1,2,3]; R=48.035
with open(out/'integrated_zones.csv','w',newline='',encoding='utf-8-sig') as f:
 w=csv.writer(f);w.writerow(['zone','r_min_R','r_max_R','pixels','area_km2_approx','annulus_coverage_pct_approx','elevation_mean_m','slope_mean_deg','slope_sd_deg'])
 for i,k in enumerate('ABCD'):
  a=weights[z==i+1].sum()*area_factor
  ideal=2*math.pi*1737.4**2*(math.cos(bounds[i]*R/1737.4)-math.cos(bounds[i+1]*R/1737.4))
  e=lookup['elevation',k];s=lookup['total_slope',k]; w.writerow([k,bounds[i],bounds[i+1],e['count'],a,a/ideal*100,e['area_weighted_mean'],s['area_weighted_mean'],s['area_weighted_sd']])
with open(root/'Stage4/data/selected_scenarios.csv',encoding='utf-8-sig') as f: cases=list(csv.DictReader(f))
def case(p,s):return next(r for r in cases if float(r['porosity_fraction'])==p and float(r['FeO_plus_TiO2_wt_pct'])==s)
with open(out/'model_checks.csv','w',newline='',encoding='utf-8-sig') as f:
 w=csv.writer(f);w.writerow(['quantity','contrast','ratio_after_before','percent_change'])
 for name,a,b in [('epsilon_real',case(.35,20),case(.55,20)),('loss_tangent',case(.35,20),case(.55,20)),('loss_tangent',case(.45,10),case(.45,28))]:
  v=float(b[name])/float(a[name]);w.writerow([name,f"phi {a['porosity_fraction']} to {b['porosity_fraction']}; S {a['FeO_plus_TiO2_wt_pct']} to {b['FeO_plus_TiO2_wt_pct']}",v,(v-1)*100])
print('Done')
