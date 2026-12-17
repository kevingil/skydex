import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from geometry import unit
from astropy.coordinates import SkyCoord
def plan(path,key,r,n):
 d=pd.read_csv(path+'.csv')
 d=d[(d.elat.abs()>60+r)&(d.glat.abs()>26+r)&(d.fwhm<1.62)&(d.depth10sig.between(19.6,24.5))&(d.nmeas< (128000 if key=='S' else 19000))]
 if key=='N': d=d[d.elat>60]
 d=d.reset_index(drop=True)
 pts=unit(d.ra,d.dec);tree=cKDTree(pts)
 tab=[]
 for i in range(0,len(pts),4):
  j=tree.query_ball_point(pts[i],np.deg2rad(.72 if key=='S' else .48))
  if len(j)<8:continue
  t=d.mjd.values[j];dep=d.depth10sig.values[j];ng=np.unique(t.astype(int)).size
  if ng<6 or np.ptp(t)<365:continue
  peak=np.max(np.searchsorted(np.sort(t),np.sort(t)+150)-np.arange(len(t)))
  phase=np.abs(np.mean(np.exp(2j*np.pi*t/365.25)))
  score=(np.log(ng)+.5*np.log(peak)+.8*(1-phase)+.65*np.median(dep)-.9*np.median(d.fwhm.values[j])-.25*np.median(d.nmeas.values[j])/(75000 if key=='S' else 6000))
  tab.append((score,i,len(j),ng,round(np.ptp(t)),round(np.median(dep),2)))
 out=[]
 used=[unit([72 if key=='S' else 214.5],[-49 if key=='S' else 53.5])[0]]
 for score,i,num,ng,span,depth in sorted(tab,reverse=True):
  if np.min(np.linalg.norm(np.array(used)-pts[i],axis=1))<np.deg2rad(2*r+.005):continue
  used.append(pts[i])
  out.append((key+str(len(out)+1).zfill(3),round(d.ra[i],5),round(d.dec[i],5),r,round(d.elat[i],3),round(d.glat[i],3),num,ng,span,depth,round(score,4)))
  if len(out)==n:break
 return pd.DataFrame(out,columns='name ra dec r elat glat num nights baseline depth score'.split())
if __name__=='__main__':
 s=plan('exp2','S',.85,350);n=plan('north','N',.85,180)
 print(len(s),len(n));print(s.head(),n.head())
 pd.concat([s,n]).sort_index(kind='stable').to_csv('fields.csv',index=False)
