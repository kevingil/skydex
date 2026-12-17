from dl import get
from pathlib import Path
import pandas as pd,numpy as np
from scipy.spatial import cKDTree
from astropy.coordinates import SkyCoord
from astropy import units as u
from io import BytesIO
import hashlib,sys,json,time
base=Path('cache');base.mkdir(exist_ok=True)
cols='id,mjd,ra,dec,raerr,decerr,gmag,rmag,imag,zmag,gerr,rerr,ierr,zerr,fwhm,flags,asemi,bsemi,class_star'
def cone(ra,dec,r):
 return f'q3c_radial_query(ra,dec,{ra},{dec},{r})'
def objects(ra,dec,r):
 return f'select {cols} from nsc_dr2.object where {cone(ra,dec,r)} and ndet=1 and flags<4'
def meta():
 return pd.concat([pd.read_csv(f+'.csv') for f in ['exp2','north','control']],ignore_index=True)
def download(name,ra,dec,r):
 dst=base/(name+'.pkl.gz')
 if dst.exists():return
 stem=str(base/name)
 sql=objects(ra,dec,r)
 if name=='S000' and Path('one.csv').exists() and Path('one.sql').read_text()==sql:
  Path(stem+'.csv').write_bytes(Path('one.csv').read_bytes());Path(stem+'.sql').write_text(sql)
 path=get(stem,sql)
 if not path:raise ValueError(name)
 d=pd.read_csv(path)
 if len(d)==0 or len(d)%50000==0 or not path.read_bytes().endswith(b'\n'):raise ValueError('truncation?')
 check=get(stem+'_n',sql.replace(cols,'count(*)'))
 assert int(pd.read_csv(check).iloc[0,0])==len(d)==d.id.nunique()
 print(name,len(d),flush=True)
 Path(stem+'.json').write_text(json.dumps(dict(ra=ra,dec=dec,r=r,n=len(d),sql=sql,sha256=hashlib.sha256(path.read_bytes()).hexdigest())))
 d.to_pickle(dst,compression=dict(method='gzip',compresslevel=1));path.unlink()
if __name__=='__main__':
 get('control',"select ra,dec,elat,glat,mjd,expnum,exptime,filter,fwhm,depth95,depth10sig,nmeas,exposure from nsc_dr2.exposure where q3c_radial_query(ra,dec,25,-3,4) and instrument='c4d'")
 for row in [('S000',72,-49,0.65),('N000',214.5,53.5,0.7),('Eris',25,-3.2,1.5)]:
  try:download(*row)
  except Exception as e:print('fail',e)
