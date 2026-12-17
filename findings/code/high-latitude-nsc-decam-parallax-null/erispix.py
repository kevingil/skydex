from fetchpix import *
from scipy.ndimage import map_coordinates
from astropy.time import Time
from geometry import *
import sep
def erispix():
 tab=pd.read_csv('eris_hits.csv')
 url='https://www.legacysurvey.org/viewer/'
 path=Path('erispix');path.mkdir(exist_ok=True)
 rows=[]
 for r in tab.itertuples():
  ra,dec=r.ra,r.dec
  pref=path/str(r.expnum)
  if len(rows)>=5:break
  if any(abs(z['mid']-r.mid)<55 for z in rows):continue
  try:
   if not pref.with_suffix('.json').exists():
    res=requests.get(url+'ccds/',params=dict(ralo=ra-.001,rahi=ra+.001,declo=dec-.001,dechi=dec+.001,layer='ls-dr10'),timeout=40)
    res.raise_for_status();pref.with_suffix('.json').write_bytes(res.content)
   for c in json.loads(pref.with_suffix('.json').read_bytes())['polys']:
    if not c['name'].startswith(f'decam {r.expnum}-'):continue
    ccd=c['name'].split('-')[1]
    link=url+f'image-data/ls-dr10-south/decam-{r.expnum}-{ccd}'
    fn=path/f'{r.expnum}-{ccd}.fits.gz'
    if not fn.exists():
     d=requests.get(link,timeout=90);d.raise_for_status();fn.write_bytes(d.content)
    with fits.open(fn) as f:
     w=WCS(f[1].header);h=f[0].header
     x,y=w.all_world2pix(ra,dec,0)
     x,y=float(x),float(y)
     if x<60 or x>1986 or y<60 or y>4034:continue
     mid=h['MJD-OBS']+h['EXPTIME']/172800.
     assert abs(mid-r.mid)<1/86400 and h['EXPNUM']==r.expnum
     # Save original pixels, plus exact WCS adjusted for cutout origin.
     x0,y0=round(x)-50,round(y)-50
     v=f[1].data[y0:y0+101,x0:x0+101].astype('f4')
     hw=f[1].header.copy();hw['CRPIX1']-=x0;hw['CRPIX2']-=y0
     hw['MIDMJD']=mid;hw['DATE-OBS']=h['DATE-OBS'];hw['EXPTIME']=h['EXPTIME'];hw['BAND']=r.band
     fits.writeto(pref.with_suffix('.fits'),v,hw,overwrite=True,output_verify='silentfix')
     px,py,flag=sep.winpos(v-np.median(v),np.array([x-x0]),np.array([y-y0]),1.75)
     xr,yd=w.all_pix2world(px+x0,py+y0,0)
     offset=3600*np.hypot((xr[0]-ra)*np.cos(np.radians(dec)),yd[0]-dec)
     rows.append(dict(exp=r.expnum,mid=mid,utc=h['DATE-OBS'],exptime=h['EXPTIME'],objectid=r.id,band=r.band,ns_ra=ra,ns_dec=dec,centroid_ra=xr[0],centroid_dec=yd[0],offset_arcsec=offset,flags=flag[0],propid=h['PROPID'],url=link,sha256=hashlib.sha256(fn.read_bytes()).hexdigest()))
     print(r.expnum,offset,flush=True)
     break
  except Exception as e:print(r.expnum,e,flush=True)
 pd.DataFrame(rows).to_csv(path/'controls.csv',index=False)
if __name__=='__main__':erispix()
