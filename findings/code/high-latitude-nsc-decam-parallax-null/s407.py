"""Post-hoc audit of discarded 4-night seeds from two early fields."""
from pathlib import Path
import json,sys,requests,time
from dl import get
from geometry import *
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
def audit():
 a=[]
 for key,num in [('S407_pos',29)]:
  f=pd.read_csv(f'run/{key}_orbit.csv',index_col=0).loc[num]
  d=pd.read_csv('run/S407_pos_added.csv',index_col=0)
  d['key']=key
  a.append(d)
 t=pd.concat(a,ignore_index=True)
 out=Path('checks/S407');out.mkdir(exist_ok=True)
 q=' or '.join(f'q3c_radial_query(ra,dec,{r.ra:.9f},{r.dec:.9f},{3/3600:.9f})' for r in t.itertuples())
 for label,cols,table in [('des','ra,dec,coadd_object_id,mag_auto_g,mag_auto_r,mag_auto_i,mag_auto_z,spread_model_r','des_dr2.main'),('gaia','ra,dec,source_id,phot_g_mean_mag,pmra,pmdec','gaia_dr3.gaia_source')]:
  f=get('checks/S407/'+label,'select '+cols+' from '+table+' where '+q)
  if not f:continue
  m=pd.read_csv(f)
  if len(m)>0:
   from scipy.spatial import cKDTree
   dist,ii=cKDTree(unit(m.ra,m.dec)).query(unit(t.ra,t.dec))
   t[label+'_arcsec']=np.where(S*dist<=3,dist*S,np.nan)
  else:t[label+'_arcsec']=np.nan
 for i,r in enumerate(t.itertuples()):
  p=out/f'{r.expnum}.txt'
  if not p.exists():
   try:
    d=requests.get('https://ssp.imcce.fr/webservices/skybot/api/conesearch.php',params={'-ra':r.ra,'-dec':r.dec,'-rd':.04,'-ep':r.mid+2400000.5,'-loc':'W84','-mime':'text','-output':'all'},timeout=45)
    d.raise_for_status();p.write_bytes(d.content)
    time.sleep(2)
   except Exception as e:print(e)
  p=out/f'{r.expnum}.fits'
  if not p.exists():
   try:
    res=requests.get('https://www.legacysurvey.org/viewer/cutout.fits',params=dict(ra=r.ra,dec=r.dec,layer='ls-dr10',size=80,pixscale=.262,bands=r.band),timeout=40)
    res.raise_for_status();p.write_bytes(res.content)
    fits.getheader(p);time.sleep(2)
   except Exception as e:print(e)
 t.to_csv(out/'rejected.csv',index=False)
 print(t[['key','expnum']+[c for c in t if c.endswith('_arcsec')]])
if __name__=='__main__':audit()
