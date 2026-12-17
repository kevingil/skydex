import pandas as pd, numpy as np,json
from geometry import *
from pathlib import Path
from itertools import combinations
def measure():
 out=Path('summary')
 f=pd.read_csv(out/'frames.csv')
 fields=pd.read_csv(out/'fields.csv')
 tiles=f.drop_duplicates(['ra0','dec0'])
 areas=[];shapes=[]
 caps=unit(fields.ra,fields.dec)
 for t in tiles.itertuples():
  ref=axes(t.ra0,t.dec0)
  e,w=t.xc+np.array([-1.,1.])*t.w*t.scale/2
  s,n=t.yc+np.array([-1.,1.])*t.h*t.scale/2
  pts=np.array([[e,s,S],[e,n,S],[w,n,S],[w,s,S]])@ref
  pts/=np.linalg.norm(pts,axis=1)[:,None]
  for older in shapes:
   # Great circles of the TAN rectangle. Require a separating edge.
   def separated(poly,other):
    test=np.cross(poly,np.roll(poly,1,axis=0))
    same=np.sign(test@poly.mean(axis=0))
    return np.any(np.max((test@other.T)*same[:,None],axis=1)<0)
   assert separated(older,pts) or separated(pts,older),(t.grid,older)
  shapes.append(pts)
  rho=np.max(np.arccos(pts@ref[-1]))*180/np.pi
  sep=np.degrees(np.arccos(np.clip(caps@ref[-1],-1,1)))
  included=(sep+rho<fields.r.values)
  assert np.all(included|(sep-rho>fields.r.values)),t.grid
  areas.append((t.grid,t.ra0,t.dec0,t.w*t.h*(t.scale/3600.)**2,included.any()))
 g=pd.DataFrame(areas,columns=['grid','ra','dec','deg2','in_catalog_cone'])
 g.to_csv(out/'areas.csv',index=False)
 x={'tiles':len(g),'pixels_deg2':g.deg2.sum(),'catalog_deg2':fields.cap_deg2.sum(),'union_deg2':fields.cap_deg2.sum()+g.loc[~g.in_catalog_cone,'deg2'].sum(),'fields':len(fields),'detectors':f.ccd.nunique(),'exposures':f.expnum.nunique(),'images':len(f.drop_duplicates(['expnum','ccd'])),'nights':f.night.nunique()}
 print(x)
 (out/'area.json').write_text(json.dumps(x,indent=2))
if __name__=='__main__':measure()
