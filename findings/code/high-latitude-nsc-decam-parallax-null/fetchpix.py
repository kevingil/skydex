import requests,time,hashlib,sys,os
from pathlib import Path
import pandas as pd,numpy as np,json,fitsio
from astropy.wcs import WCS
from astropy.io import fits
from dl import get
import warnings
warnings.filterwarnings('ignore',category=Warning,module='astropy')
def data(ra,dec,label):
 url='https://www.legacysurvey.org/viewer/'
 path=Path('raw');path.mkdir(exist_ok=True)
 polys=path/(label+'.json')
 if not polys.exists():
  r=requests.get(url+'ccds/',params=dict(ralo=ra-.01,rahi=ra+.01,declo=dec-.01,dechi=dec+.01,layer='ls-dr10'),timeout=60);r.raise_for_status();polys.write_bytes(r.content)
 l=pd.DataFrame([x['name'].split()[1].split('-') for x in json.loads(polys.read_bytes())['polys']],columns=['expnum','ccd','band']);l.expnum=l.expnum.astype(int)
 a=l.merge(pd.read_csv('exp2.csv'))
 a=a[(a.band.isin(['g','r','i']))&(a.fwhm<=1.55)].sort_values('mjd')
 log=[]
 for x in a.itertuples():
  fn=path/f'{x.expnum}-{x.ccd}.fits.gz'
  link=url+f'image-data/ls-dr10-south/decam-{x.expnum}-{x.ccd}'
  try:
   if not fn.exists():
    r=requests.get(link,timeout=125);r.raise_for_status()
    assert r.content[:2]==b'\x1f\x8b'
    fn.write_bytes(r.content)
    time.sleep(1)
   with fits.open(fn) as f:
    h=f[0].header;c=f[1].header
    assert h['EXPNUM']==x.expnum and abs(h['MJD-OBS']-x.mjd)<1/86400
    assert h['FILTER'][0]==x.band
    px,py=WCS(c).all_world2pix(ra,dec,0)
    print(x.expnum,x.band,int(px),int(py),flush=True)
    log.append(dict(url=link,file=fn.name,sha256=hashlib.sha256(fn.read_bytes()).hexdigest(),expnum=x.expnum,ccd=x.ccd,band=x.band,utc=h['DATE-OBS'],mjd=h['MJD-OBS'],exptime=h['EXPTIME'],seeing=x.fwhm,depth=x.depth10sig,program=h['PROPID'],observer=h.get('OBSERVER'),x=float(px),y=float(py)))
    pd.DataFrame(log).to_csv(path/(label+'.csv'),index=False)
  except Exception as e: print(x.expnum,str(e),flush=True)
if __name__=='__main__':
 data(72,-49,'S000')
