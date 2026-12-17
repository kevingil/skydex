from fetchpix import *
from geometry import *
from dl import get
def tile(ccd):
 tab=pd.read_csv('raw/deepopt.csv')
 t=tab[tab.ccd==ccd].sort_values('mjd').copy()
 assert len(t)==30
 ra,dec=radec(np.array([t.x.mean(),t.y.mean(),S])@axes(100.412,-50.974))
 t=t.rename(columns={'fwhm':'seeing','filter':'band'})
 t['mid']=t.mjd+t.exptime/172800
 t['night']=np.floor(t.mid).astype(int);t['hold']=t.night==57798
 return t.reset_index(drop=True),ra,dec
def fetch(ccd):
 path=Path('deep')/ccd;path.mkdir(parents=True,exist_ok=True)
 t,ra,dec=tile(ccd)
 print(ccd,ra,dec,flush=True)
 get(str(path/'refs'),f"select ra,dec,gmag,rmag,imag,zmag,asemi,bsemi,class_star,ndet from nsc_dr2.object where q3c_radial_query(ra,dec,{ra:.7f},{dec:.7f},0.22) and ndet>=5 and flags<4 and imag between 16 and 22")
 log=[]
 for x in t.itertuples():
  fn=path/f'{x.expnum}.fits.gz'
  link=f'https://www.legacysurvey.org/viewer/image-data/ls-dr10-south/decam-{x.expnum}-{ccd}'
  if not fn.exists():
   for rep in range(3):
    try:
     r=requests.get(link,timeout=100);r.raise_for_status()
     assert r.content[:2]==b'\x1f\x8b'
     fn.write_bytes(r.content);time.sleep(4)
     break
    except Exception as e:print(e,flush=True);time.sleep(20)
  if not fn.exists():raise ValueError(link)
  with fits.open(fn) as f:
   h=f[0].header;c=f[1].header
   assert h['EXPNUM']==x.expnum and abs(h['MJD-OBS']-x.mjd)<1/86400
   assert h['FILTER'][0]==x.band
   px,py=WCS(c).all_world2pix(ra,dec,0)
   print(x.expnum,x.band,int(px),int(py),flush=True)
   log.append(dict(url=link,file=fn.name,sha256=hashlib.sha256(fn.read_bytes()).hexdigest(),expnum=x.expnum,ccd=x.ccd,band=x.band,utc=h['DATE-OBS'],mjd=h['MJD-OBS'],exptime=h['EXPTIME'],seeing=x.seeing,depth=x.depth10sig,program=h['PROPID'],observer=h.get('OBSERVER'),x=float(px),y=float(py),mid=h['MJD-OBS']+h['EXPTIME']/172800.,night=x.night,hold=x.hold))
   pd.DataFrame(log).to_csv(path/'frames.csv',index=False)
if __name__=='__main__':fetch(sys.argv[1])
