"""Test incidental fifth-night coincidences for transverse-excess seeds."""
from search import *
from dl import get
import requests,glob
from scipy.spatial import cKDTree
from astropy.io import fits
from astropy.wcs import WCS
def follow(path):
 field=path.name.split('_')[0]
 b=pd.read_csv(path)
 out=Path('checks')/path.stem;out.mkdir(parents=True,exist_ok=True)
 if (out/'positions.csv').exists():return
 info=json.loads((base/(field+'.json')).read_text())
 R=axes(info['ra'],info['dec'])
 f=pd.read_csv('run/'+field+'_excess.csv')
 row=f.loc[int(path.stem.split('exception')[1])]
 sign=1 if row.sign=='pos' else -1
 t=b.mid.values
 E=sign*obs(t,field[0]=='N')@R.T
 x=project(unit(b.ra,b.dec)@R.T)
 state=row['X':'Z'].values.astype(float)
 v=row['vx':'vz'].values.astype(float)
 pred=project(pos(state,v,t-t[0])-E)
 b['four_resid']=np.linalg.norm(x-pred,axis=1)
 sol=fit(t,x,E,row.par,row.vz/row.Z)
 print(field,row.sign,'joint unconstrained',sol[:5],flush=True)
 b['all_resid']=np.linalg.norm(x-project(pos(np.array(sol[5:8]),np.array(sol[8:11]),t-t[0])-E),axis=1)
 b['ns_error']=np.hypot(b.raerr,b.decerr)
 print(b[['id','four_resid','all_resid','ns_error']].round(4).to_string(index=False),flush=True)
 (out/'fit.json').write_text(json.dumps(dict(zip('au sdAu vesc rms linear X Y Z vx vy vz par'.split(),sol))))
 q=' or '.join(f'q3c_radial_query(ra,dec,{r.ra:.9f},{r.dec:.9f},{3/3600:.9f})' for r in b.itertuples())
 for label,cols,table in [('des','ra,dec,coadd_object_id,mag_auto_g,mag_auto_r,mag_auto_i,mag_auto_z,spread_model_r','des_dr2.main'),('gaia','ra,dec,source_id,phot_g_mean_mag,pmra,pmdec','gaia_dr3.gaia_source'),('nsc','ra,dec,id,ndet,pmra,pmdec,gmag,rmag,imag,zmag','nsc_dr2.object')]:
  p=get(str(out/label),'select '+cols+' from '+table+' where ('+q+')'+(' and ndet>=2' if label=='nsc' else ''))
  if not p:continue
  m=pd.read_csv(p)
  if len(m):
   dist,idx=cKDTree(unit(m.ra,m.dec)).query(unit(b.ra,b.dec))
   b[label+'_arcsec']=np.where(dist*S<=3,dist*S,np.nan)
   print(label,b[label+'_arcsec'].values,flush=True)
  else:b[label+'_arcsec']=np.nan
 if sign==1:
  for i,r in enumerate(b.itertuples()):
   for label,url,par in [('skybot','https://ssp.imcce.fr/webservices/skybot/api/conesearch.php',{'-ra':r.ra,'-dec':r.dec,'-rd':.1,'-ep':r.mid+2400000.5,'-loc':'W84' if field[0]!='N' else '695','-mime':'text','-output':'all'}),('legacy','https://www.legacysurvey.org/viewer/cutout.fits',dict(ra=r.ra,dec=r.dec,layer='ls-dr10' if field[0]!='N' else 'ls-dr9',size=96,pixscale=.262,bands=r.band))]:
    fn=out/(str(i)+('.txt' if label=='skybot' else '.fits'))
    if fn.exists():continue
    try:
     d=requests.get(url,params=par,timeout=50)
     b.loc[i,label+'_status']=d.status_code
     b.loc[i,label+'_size']=len(d.content)
     d.raise_for_status()
     if d.content:fn.write_bytes(d.content)
     time.sleep(1)
    except Exception as ex:print(ex)
 b.to_csv(out/'positions.csv',index=False)
if __name__=='__main__':
 for p in sorted(Path('run').glob('*exception*.csv')):follow(p)
