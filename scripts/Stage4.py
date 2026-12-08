from pathlib import Path
import numpy as np
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
P=Path(__file__).resolve().parent
D=P/'data'; F=P/'figures'; D.mkdir(exist_ok=True); F.mkdir(exist_ok=True)
from matplotlib import font_manager
fontpath=Path('/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc')
if fontpath.exists(): font_manager.fontManager.addfont(str(fontpath))
plt.rcParams.update({'font.family':['Noto Sans CJK JP','Microsoft YaHei','SimHei','DejaVu Sans'],'axes.unicode_minus':False,'figure.dpi':150,'savefig.dpi':220,'axes.spines.top':False,'axes.spines.right':False})
def model(phi,S,g=3.1):
    rho=(1-phi)*g
    real=1.919**rho
    loss=10**(0.038*S+0.312*rho-3.26)
    return rho,real,real*loss,loss

def savecsv(name,rows):
    with (D/name).open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.writer(f); w.writerow(['porosity_fraction','FeO_plus_TiO2_wt_pct','grain_density_g_cm3','bulk_density_g_cm3','epsilon_real','epsilon_imag','loss_tangent']); w.writerows(rows)
def row(p,s,g=3.1): return [p,s,g,*model(p,s,g)]
ps=np.linspace(.30,.60,61); ss=np.linspace(8,28,81)
savecsv('parameter_grid.csv',[row(p,s) for p in ps for s in ss]); savecsv('selected_scenarios.csv',[row(p,s) for p in [.35,.45,.55] for s in [10,20,28]])
savecsv('grain_density_sensitivity.csv',[row(p,20,g) for g in [2.9,3.1,3.3] for p in ps])
colors=['#3976a8','#c47b32','#8b4b86']
for idx,name,ylabel in [(1,'01_real_vs_porosity','相对介电常数实部 ε′'),(2,'02_imag_vs_porosity','相对介电常数虚部 ε″'),(3,'03_loss_vs_porosity','损耗角正切 tan δ')]:
    fig,ax=plt.subplots(figsize=(7.8,4.6));
    if idx==1:
        for g,c in zip([2.9,3.1,3.3],colors): ax.plot(ps*100,model(ps,20,g)[idx],label=f'颗粒密度 {g:.1f} g/cm³',color=c,lw=2.2)
    else:
        for s,c in zip([10,20,28],colors): ax.plot(ps*100,model(ps,s)[idx],label=f'FeO + TiO₂ = {s} wt%',color=c,lw=2.2)
    ax.set(xlabel='孔隙率 (%)',ylabel=ylabel,title=ylabel+'随孔隙率变化（理论模拟）'); ax.grid(alpha=.2); ax.legend(frameon=False); fig.text(.12,.015,'情景计算，非哥白尼撞击坑实测值'+('；固定颗粒密度 3.1 g/cm³' if idx!=1 else '；铁钛含量不直接进入实部公式'),fontsize=9); fig.tight_layout(rect=[0,.05,1,1]); fig.savefig(F/(name+'.png')); plt.close(fig)
Pgrid,Sgrid=np.meshgrid(ps,ss); rho,er,ei,loss=model(Pgrid,Sgrid)
for values,name,label in [(loss,'04_loss_parameter_space','tan δ'),(ei,'05_imag_parameter_space','ε″')]:
    fig,ax=plt.subplots(figsize=(7.8,4.8)); im=ax.pcolormesh(ps*100,ss,values,shading='auto',cmap='viridis'); cb=fig.colorbar(im,ax=ax,label=label); ax.set(xlabel='孔隙率 (%)',ylabel='FeO + TiO₂ (wt%)',title=label+' 的双参数响应（理论模拟）'); fig.text(.12,.015,'固定颗粒密度 3.1 g/cm³；非空间分布地图',fontsize=9); fig.tight_layout(rect=[0,.05,1,1]); fig.savefig(F/(name+'.png')); plt.close(fig)
assert np.allclose(ei,er*loss)
assert np.all(np.diff(er,axis=1)<0)
assert np.all(np.diff(loss,axis=0)>0)
for p,s in [(.45,20),(.35,20),(.55,20),(.45,10),(.45,28)]: print(row(p,s))
print('range',[(float(a.min()),float(a.max())) for a in [rho,er,ei,loss]])
