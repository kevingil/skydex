"""Compare injected full-pipeline runs to the matching distance sub-search.
Counts include edges, loss of stationary templates, and masked stars."""
import numpy as np,pandas as pd,sys
from pathlib import Path
from scipy.spatial import cKDTree
from scipy.stats import norm
def assess(label,far):
 path=Path(label)
 deep=path.name=="inj"
 f=pd.read_csv(path/'plants.csv')
 t=np.load(path/'truth.npy')
 maps=np.load(path/'maps.npy',mmap_mode='r')
 tab=pd.read_csv(path/'stats.csv')
 _,h,w=maps.shape;scale=.39 if path.name=="slowinj" else (.4 if far else (.39 if deep else .45))
 xx,yy=np.rint(t[:,:,:2]).astype(int).transpose(2,0,1)
 inside=(xx>=0)&(yy>=0)&(xx<w)&(yy<h)
 valid=(maps[np.arange(len(tab))[:,None],np.clip(yy,0,h-1),np.clip(xx,0,w-1)]!=0)&inside
 hold=tab.hold.values
 f['n_search']=valid[~hold].sum(axis=0);f['n_hold']=valid[hold].sum(axis=0)
 f['geometry']=(f.n_search>=(9 if far else (16 if deep else 12)))&(f.n_hold>=(2 if far else (4 if deep else 3)))
 f['passed']=False;f['peak']=False;f['idx']=-1;f['band']=0;f['template_au']=np.nan
 for lo,hi in ([(6000,100000)] if far else [(100,500),(500,1000),(1000,6000)]):
  sel=f.distance.between(lo,hi);f.loc[sel,'band']=lo
  q=pd.read_csv(path/f'peaks1_{lo}.csv')
  values=np.load(path/f'values1_{lo}.npz')
  x=values['xx'];y=values['yy']
  tree=cKDTree(np.c_[x.mean(axis=1),y.mean(axis=1)])
  for i in np.flatnonzero(sel):
   for j in tree.query_ball_point(t[:,i,:2].mean(axis=0),6):
    ds=scale*np.hypot(x[j]-t[:,i,0],y[j]-t[:,i,1])
    if np.median(ds)<=1.2 and np.percentile(ds,90)<=2.:
     f.loc[i,'peak']=True;f.loc[i,'idx']=j
     f.loc[i,'template_au']=206264.806247/q.p[j] if far else q.d[j]
     if q.passed[j]:
      f.loc[i,'passed']=True;break
  print(label,lo,int(q.passed.sum()),'passed peaks;',int(f[sel].passed.sum()),'planted matches')
 f['run']=label
 f.to_csv(path/'efficiency.csv',index=False)
 return f
def summarize(f,cols):
 b=f.groupby(cols).agg(n=('passed','size'),covered=('geometry','sum'),peaks=('peak','sum'),recovered=('passed','sum')).reset_index()
 p=b.recovered/b.n;z=norm.ppf(.975);n=b.n
 mid=(p+z*z/2/n)/(1+z*z/n)
 delta=z/(1+z*z/n)*np.sqrt(p*(1-p)/n+z*z/(4*n*n))
 b['fraction']=p;b['low']=np.maximum(0,mid-delta);b['high']=np.minimum(1,mid+delta)
 return b
if __name__=='__main__':
 f=pd.concat([assess(l,l.startswith('fake')) for l in sys.argv[1:]],ignore_index=True)
 print(summarize(f,['band','r']).round(3).to_string(index=False))
