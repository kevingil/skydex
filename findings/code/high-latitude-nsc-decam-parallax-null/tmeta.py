from pathlib import Path
import pandas as pd,requests,concurrent.futures
from dl import get
b=pd.read_csv('run/S011_exception13.csv')
from geometry import *
import json,numpy as np
from astropy.time import Time
from scipy.spatial import cKDTree
p=Path('target')
url='https://www.legacysurvey.org/viewer/'
def cc(ra,dec,name):
 path=p/(name+'.json')
 if not path.exists():
  r=requests.get(url+'ccds/',params=dict(ralo=ra-.001,rahi=ra+.001,declo=dec-.001,dechi=dec+.001,layer='ls-dr10'),timeout=50)
  r.raise_for_status();path.write_bytes(r.content)
 rows=[]
 for c in json.loads(path.read_bytes())['polys']:
  cam,other=c['name'].split();num,ccd,band=other.split('-')
  v=np.array(c['radecs']);a=project(unit(*v.T)@axes(ra,dec).T)
  rows.append([int(num),ccd,band,min(*a.max(axis=0),*(-a.min(axis=0)))])
 return pd.DataFrame(rows,columns=['expnum','ccd','band','margin'])
def choices(i):
 r=b.iloc[i]
 a=cc(r.ra,r.dec,'cc'+str(i))
 t=pd.read_csv('exp2.csv')
 d=a.merge(t)
 d['site']=i;d['target']=d.expnum==r.expnum;d['use']=d.target|(d.margin>24)
 d.to_csv(p/f'frames{i}.csv',index=False)
 print(i,len(a),len(d),d[d.target].ccd.tolist(),d[d.band==r.band].expnum.tolist(),flush=True)
if __name__=='__main__':
 with concurrent.futures.ThreadPoolExecutor(2) as pool:list(pool.map(choices,range(5)))
