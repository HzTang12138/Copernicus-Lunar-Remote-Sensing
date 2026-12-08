from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib import font_manager
P=Path(__file__).resolve().parent
F=P/'figures'; F.mkdir(exist_ok=True)
fonts={x.name for x in font_manager.fontManager.ttflist}
for name in ['Noto Sans CJK SC','Microsoft YaHei','SimHei','Noto Sans CJK JP']:
    if name in fonts:
        plt.rcParams['font.family']=name; break
plt.rcParams.update({'axes.unicode_minus':False,'figure.dpi':150,'font.size':11})
source='Hawke et al. (2007), LPSC XXXVIII, abstract 1133, p.1'
materials=[('北部辐射纹',12,16,2,4),('邻近雨海玄武岩',17,19,4,6)]
rows=[dict(material=n,FeO_min=a,FeO_max=b,TiO2_min=c,TiO2_max=d,S_min=a+c,S_max=b+d,source=source) for n,a,b,c,d in materials]
rows.append(dict(material='原始溅射物覆盖层',FeO_min=8,FeO_max=8,source=source))
pd.DataFrame(rows).to_csv(P/'literature_composition.csv',index=False,encoding='utf-8-sig')
def model(phi,S,g=3.1):
    rho=g*(1-phi); real=1.919**rho; loss=10**(.038*S+.312*rho-3.26)
    return rho,real,real*loss,loss
out=[]
for n,a,b,c,d in materials:
    for phi in np.linspace(.30,.60,61):
        for label,S in [('low',a+c),('mid',(a+b+c+d)/2),('high',b+d)]:
            out.append([n,phi,S,label,*model(phi,S)])
df=pd.DataFrame(out,columns=['material','porosity','S_wt_pct','scenario','bulk_density','epsilon_real','epsilon_imag','loss_tangent']); df.to_csv(P/'scenarios.csv',index=False,encoding='utf-8-sig')
base=df[np.isclose(df.porosity,.45)]; base.to_csv(P/'baseline.csv',index=False,encoding='utf-8-sig')
f=np.linspace(0,1,101); pd.DataFrame({'ejecta_mass_fraction':f,'FeO_mare17':17*(1-f)+8*f,'FeO_mare18':18*(1-f)+8*f,'FeO_mare19':19*(1-f)+8*f}).to_csv(P/'mixing.csv',index=False)
fig,ax=plt.subplots(figsize=(7.5,4.6)); ax.fill_between(f*100,17*(1-f)+8*f,19*(1-f)+8*f,alpha=.2,label='月海端元17–19 wt%'); ax.plot(f*100,18-10*f,label='月海端元18 wt%'); ax.axhspan(12,16,alpha=.15,color='gray',label='文献辐射纹范围'); ax.set(xlabel='溅射物质量比例 (%)',ylabel='混合物 FeO (wt%)',title='两端元质量混合：文献范围与模型'); ax.legend(); ax.grid(alpha=.2); fig.tight_layout(); fig.savefig(F/'01_mixing.png'); plt.close(fig)
fig,ax=plt.subplots(figsize=(7.5,4.6));
for n,*_ in materials:
    s=base[base.material==n].set_index('scenario').loss_tangent; ax.bar(n,s['mid'],yerr=[[s['mid']-s['low']],[s['high']-s['mid']]],capsize=6)
ax.set(ylabel='损耗角正切',title='固定孔隙率45%：区域组成约束下的模型估算'); ax.grid(axis='y',alpha=.2); fig.tight_layout(); fig.savefig(F/'02_baseline.png'); plt.close(fig)
fig,ax=plt.subplots(figsize=(7.5,4.6));
for n,*_ in materials:
    p=df[df.material==n].pivot(index='porosity',columns='scenario',values='loss_tangent'); x=p.index.to_numpy()*100; ax.plot(x,p.mid.to_numpy(),label=n); ax.fill_between(x,p.low.to_numpy(),p.high.to_numpy(),alpha=.2)
ax.set(xlabel='孔隙率 (%)',ylabel='损耗角正切',title='孔隙率与组成范围的联合影响'); ax.legend(); ax.grid(alpha=.2); fig.tight_layout(); fig.savefig(F/'03_porosity_envelopes.png'); plt.close(fig)
print(base.to_string(index=False)); print(df.groupby('material').loss_tangent.agg(['min','max'])); print('mixing envelope', (17-16)/(17-8),(19-12)/(19-8))
