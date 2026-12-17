from imagecheck import summarize
from geometry import *
from pathlib import Path
import pandas as pd, numpy as np,json
from scipy.stats import fisher_exact
def summaries():
 f=pd.read_csv('summary/plants.csv')
 m=f.program=='slow'
 a=pd.read_csv('deep/S14/slowinj/aperture_eff.csv')
 assert np.allclose(f.distance[m],a.distance)
 f.loc[m,'passed']=a.aperture.values
 for label,keys in [('bin',['band']),('mag',['band','r']),('direction',['group','band']),('program',['band','program']),('group_mag',['band','r','group'])]:
  x=summarize(f,keys).drop(columns='covered')
  x.to_csv(f'summary/final_{label}.csv',index=False)
  if label in ['bin','mag','program']:print(x.round(3).to_string(index=False))
 print(f[f.distance==100000].groupby(['group','program']).passed.agg(['size','sum']))
 print(f.groupby(['group','band']).passed.sum().unstack())
 d=pd.read_csv('summary/fields.csv')
 print(pd.crosstab(d.beta>0,d.beta.abs()>60),d.beta.abs().min(),d.beta.abs().max())
 print(pd.read_csv('summary/model_band_north.csv').groupby('band').sum())
 b=pd.read_csv('run/S011_exception13.csv')
 k=json.loads(Path('cache/S011.json').read_text())
 t=b.mid.values;R=axes(k['ra'],k['dec']);row=pd.read_csv('run/S011_excess.csv').iloc[13]
 y=radec(pos(row['X':'Z'].values.astype(float),row['vx':'vz'].values.astype(float),t-t[0])@R-obs(t))
 print(y[-1]);np.savetxt('target/original_prediction.csv',y,delimiter=',',header='ra,dec',comments='')
 rec=[]
 for file in Path('checks').glob('*exception*/positions.csv'):
  field,idx=file.parent.name.split('_exception')
  q=pd.read_csv(file); sign=pd.read_csv(f'run/{field}_excess.csv').iloc[int(idx)].sign
  rec.append([file.parent.name,sign,q.four_resid.iloc[-1],','.join(q.id)])
 z=pd.DataFrame(rec,columns=['seed','sign','fifth_arcsec','ids']);print(z.to_string(index=False));z.to_csv('target/equivalents.csv',index=False)
 print(fisher_exact([[5,2824],[3,2953]]))
def inspect_n1():
 import matplotlib.pyplot as plt
 d=Path('deep/N1/slow');rot=axes(98.930372895656,-51.04957541796248)
 rows=[]
 fig,axs=plt.subplots(4,5,figsize=(9,7))
 for sign in [1,-1]:
  v=np.load(d/f'values{sign}_6000.npz');q=np.load(d/f'flux{sign}_6000.npz')
  a=pd.read_csv(d/f'peaks{sign}_6000.csv')
  b=pd.read_csv(d/'aperture.csv')
  for j in b.peak[(b.sign==sign)&b.passed]:
   k=np.where(q['peak']==j)[0][0];x=v['xx'][j];y=v['yy'][j]
   coords=radec(np.stack([(x-1280)*.39,(y-640)*.39,np.full(19,S)],axis=-1)@rot)
   print(sign,j,a.loc[j].values[:7],coords[0],q['nightpass'][k])
   for i,(ra,dec) in enumerate(coords):rows.append([sign,j,i,x[i],y[i],ra,dec,q['on'][k,i],q['ref'][k,i],q['sig'][i]])
   if sign==1 and j==877:
    im=np.load(d/'1_6000_877.npz')['images']
    print(np.round(q['on'][k]/q['sig'],1),np.round(q['ref'][k]/q['sig'],1))
    for i,m in enumerate(im):
     ax=axs.flat[i];ax.imshow(m,origin='lower',cmap='gray',vmin=-.18,vmax=.65);ax.set(xticks=[],yticks=[]);ax.plot([20],[20],marker='o',ms=15,mfc='none',mec='orange')
 axs.flat[-1].axis('off');fig.tight_layout();fig.savefig('summary/N1.png',dpi=100)
 pd.DataFrame(rows,columns='sign peak frame x y ra dec on ref sig'.split()).to_csv('summary/N1.csv',index=False)
if __name__=='__main__':summaries();inspect_n1()
