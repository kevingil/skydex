from geometry import *
import pandas as pd, requests,json
from pathlib import Path
def choose(name,ra,dec,t0,span):
 layer='ls-dr9' if dec>0 else 'ls-dr10'
 p=Path('raw/'+name+'.json')
 if not p.exists():
  r=requests.get('https://www.legacysurvey.org/viewer/ccds/',params=dict(ralo=ra-.01,rahi=ra+.01,declo=dec-.01,dechi=dec+.01,layer=layer),timeout=30);r.raise_for_status();p.write_bytes(r.content)
 ls=[]
 for c in json.loads(p.read_bytes())['polys']:
  cam,other=c['name'].split()
  num,ccd,band=other.split('-')
  v=np.array(c['radecs'])
  a=project(unit(*v.T)@axes(ra,dec).T)
  ls.append([cam,int(num),ccd,band,*a.min(axis=0),*a.max(axis=0)])
 l=pd.DataFrame(ls,columns='cam expnum ccd band xmin ymin xmax ymax'.split())
 a=pd.read_csv('north.csv' if dec>0 else 'exp2.csv')
 b=l.merge(a)
 b=b[b.mjd.between(t0,t0+span)].sort_values('mjd')
 b.to_csv('raw/'+name+'_opt.csv',index=False)
 print(name,len(l),len(b),b.groupby([b.mjd.astype(int),'band']).size().to_dict())
 print(b[['cam','expnum','ccd','band','mjd','xmin','xmax','ymin','ymax','fwhm','depth10sig']].round(2).to_string(index=False)[:520])
if __name__=='__main__':
 for a in [('A',52.38,-53.08,56243,10),('B',100.,-51.,57789,10),('C',242.69,69,58223,10),('D',101.18,-59.81,58122,7)]:
  try:choose(*a)
  except Exception as e:print(e)
