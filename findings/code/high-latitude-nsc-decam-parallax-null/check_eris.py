from search import *
from horizon import eph
from scipy.spatial import cKDTree
from scipy.interpolate import CubicSpline
from io import StringIO
info=json.loads((base/'Eris.json').read_text())
raw=pd.read_pickle(base/'Eris.pkl.gz')
det=clean('Eris')
b,_,_=prep('Eris',det,info)
path=Path('eris_daily.txt')
if not path.exists():path.write_text(eph('136199','2012-01-01','2020-01-01','1d'))
lines=path.read_text().split('$$SOE')[1].split('$$EOE')[0]
arr=np.loadtxt(StringIO(lines),delimiter=',',usecols=(3,4,7))
t0=Time('2012-01-01').mjd
predict=CubicSpline(np.arange(len(arr))+t0,arr)
for name,d in [('raw',raw),('clean',det),('b',b)]:
 t=d['mid'] if 'mid' in d else d.mjd
 pred=predict(t)
 sep=np.linalg.norm((pred[:,:2]-d[['ra','dec']].values)*[.999,1],axis=1)*3600
 print(name,'hits',sum(sep<1),sum(sep<5))
 if name=='b':
  use=sep<1
  c=d[use].copy();c['offset']=sep[use];c['distance']=pred[use,2]
  print(c[['mid','ra','dec','band','mag','offset','distance']].round(4).to_string()[:1500]);c.to_csv('eris_hits.csv')
  for suff in ['pos','rev']:
   fp=Path('run/Eris_'+suff+'.csv')
   if fp.exists():
    f=pd.read_csv(fp)
    print(suff,len(f),len(f[f[['a','b','c','d']].isin(c.index).all(axis=1)]))
