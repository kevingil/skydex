import time
from tmeta import *
from astropy.io import fits
from astropy.wcs import WCS
import warnings,hashlib,io,sep
from scipy.ndimage import map_coordinates,gaussian_filter
warnings.filterwarnings('ignore',category=Warning,module='astropy')
s=.262
def extract(tag,num,ccd,ra,dec,band,refs):
 out=p/f'{tag}_{num}_{ccd}.fits'
 if out.exists():return
 link=url+f'image-data/ls-dr10-south/decam-{num}-{ccd}'
 r=requests.get(link,timeout=80);r.raise_for_status()
 import gzip
 with fits.open(io.BytesIO(gzip.decompress(r.content))) as f:
  h=f[0].header;w=WCS(f[1].header)
  im=f[1].data.astype('f4')
  assert h['EXPNUM']==num and h['FILTER'][0]==band
  px,py=w.all_world2pix(ra,dec,0);px=float(px);py=float(py)
  if min(px,py,im.shape[1]-px,im.shape[0]-py)<25:raise ValueError('edge')
  bg=sep.Background(im)
  sky=bg.globalback;noise=bg.globalrms
  x0,y0=round(px)-70,round(py)-70
  x0=max(0,x0);y0=max(0,y0)
  orig=im[y0:y0+141,x0:x0+141].copy()
  hw=f[1].header.copy();hw['CRPIX1']-=x0;hw['CRPIX2']-=y0
  bg.subfrom(im)
  r0=refs
  x,y=w.all_world2pix(r0.ra.values,r0.dec.values,0,quiet=True)
  mag=r0['mag_auto_'+band].values
  use=(x>20)&(x<im.shape[1]-20)&(y>20)&(y<im.shape[0]-20)&(mag>17)&(mag<21.3)&(abs(r0.spread_model_r.values)<.003)
  x=x[use];y=y[use];mag=mag[use]
  seeing=f[1].header.get('FWHM',4.)*s
  xx,yy,flag=sep.winpos(im,x,y,seeing/2.355/s)
  flux,err,fl=sep.sum_circle(im,xx,yy,9,err=noise)
  dx,dy=xx-x,yy-y
  good=(flag==0)&(fl==0)&(flux>20*err)&(np.hypot(dx,dy)<5)
  zp=mag+2.5*np.log10(np.maximum(flux,1))
  for _ in range(3):
   mx,my,mz=[np.median(v[good]) for v in (dx,dy,zp)]
   good&=(np.hypot(dx-mx,dy-my)<1)&(abs(zp-mz)<.2)
  assert good.sum()>=5,good.sum()
  y,x=np.mgrid[-50:51,-50:51]
  coords=radec(np.stack([-x*s,y*s,np.full_like(x,S,dtype=float)],axis=-1)@axes(ra,dec))
  qx,qy=w.all_world2pix(coords[...,0],coords[...,1],0,quiet=True)
  img=map_coordinates(im,[qy+my,qx+mx],order=1,cval=np.nan)/10**(.4*(mz-24))
  hdr=fits.Header()
  for key in ['EXPNUM','PROPID','DATE-OBS','MJD-OBS','EXPTIME','OBJECT','OBSERVER','DTPI']:hdr[key]=h.get(key,'')
  for key,v in dict(BAND=band,CCD=ccd,SEEING=seeing,NSTAR=int(good.sum()),SKY=sky,NOISE=noise,PHOTZP=mz,DX=mx,DY=my,RA0=ra,DEC0=dec,CRPIX1=51.,CRPIX2=51.,CRVAL1=ra,CRVAL2=dec,CTYPE1='RA---TAN',CTYPE2='DEC--TAN',CDELT1=-s/3600,CDELT2=s/3600,SHA256=hashlib.sha256(r.content).hexdigest(),URL=link).items():hdr[key]=v
  fits.HDUList([fits.PrimaryHDU(img,header=hdr),fits.ImageHDU(orig,header=hw,name='NATIVE')]).writeto(out,overwrite=True,output_verify='silentfix')
  print(tag,num,ccd,band,h['DATE-OBS'],h.get('PROPID'),round(seeing,2),round(mz,3),good.sum(),flush=True)
def reference(tag,ra,dec):
 fn=get('target/ref'+tag,'select ra,dec,mag_auto_g,mag_auto_r,mag_auto_i,mag_auto_z,spread_model_r from des_dr2.main where '+f'q3c_radial_query(ra,dec,{ra},{dec},0.285) and mag_auto_r<21.6 and abs(spread_model_r)<0.003')
 return pd.read_csv(fn)
def work(i):
 d=pd.read_csv(f'target/frames{i}.csv')
 row=b.iloc[i];tag=f'L{i}'
 refs=reference(tag,row.ra,row.dec)
 preferred=[[233630,586676,903407,262324,576662],[253909,268846,674077,775565,277023],[277024,576662,711276,599054,259410],[406544,513372,694368,263587,504047],[589386,600612,711276,259410,277017]][i]
 for num in preferred:
  r=d[d.expnum==num].iloc[0]
  try:extract(tag,num,r.ccd,row.ra,row.dec,r.band,refs)
  except Exception as e:print(tag,num,'ERR',str(e),flush=True)
  time.sleep(1)
if __name__=='__main__':
 with concurrent.futures.ThreadPoolExecutor(2) as pool:list(pool.map(work,range(5)))
