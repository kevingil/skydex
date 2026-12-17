"""Calibrate public Legacy Survey single-CCD images to DES reference stars.
The source injection precedes background, astrometric, photometric and
stationary-sky estimation. Coordinates and dates in the manifest are fixed."""
import os,sys,json
from pathlib import Path
from geometry import *
import sep,pandas as pd, fitsio, warnings
from astropy.wcs import WCS
from astropy.io import fits
from scipy.ndimage import gaussian_filter,map_coordinates
from scipy.interpolate import RectBivariateSpline
from scipy.spatial import cKDTree
from scipy.stats import median_abs_deviation
from hashlib import sha256
warnings.filterwarnings('ignore',category=Warning,module='astropy')
root=Path('raw')
H,W=1344,2304
scale=.4
cx,cy=-80.,-30.
hold=[261347,590749,698506,795395]
sun={'g':.46,'r':0,'i':-.12}
def layout(name='S000'):
 tab=pd.read_csv(root/(name+'.csv')).copy()
 tab['mid']=tab.mjd+tab.exptime/172800.
 tab['hold']=tab.expnum.isin(hold)
 tab['night']=np.floor(tab.mid).astype(int)
 return tab
rot=axes(72,-49)
def sky(x,y):
 return radec(np.stack([(x-W/2)*scale+cx,(y-H/2)*scale+cy,np.full_like(x,S,dtype=float)],axis=-1)@rot)
def stats(x):
 return np.median(x),median_abs_deviation(x,scale='normal')
def pixels(x,y,frame):
 f=frame[0];dx,dy=frame[1:]
 a=sky(x,y)
 px,py=f.all_world2pix(a[...,0],a[...,1],0,quiet=True)
 return px+dx,py+dy
def calibrate(im,wcs,ref,row):
 bg=sep.Background(im,bw=64,bh=64,fw=3,fh=3)
 bg.subfrom(im)
 noise=bg.globalrms
 mag=ref['mag_auto_'+row.band].values
 xx,yy=wcs.all_world2pix(ref.ra.values,ref.dec.values,0,quiet=True)
 sel=(xx>35)&(xx<im.shape[1]-35)&(yy>35)&(yy<im.shape[0]-35)&(mag>17.4)&(mag<21.3)&(abs(ref.spread_model_r.values)<.003)
 x=xx[sel];y=yy[sel];m=mag[sel]
 xx,yy,flag=sep.winpos(im,x,y,row.seeing/(2.355*.263))
 dx,dy=xx-x,yy-y
 flux,err,flags=sep.sum_circle(im,xx,yy,10,err=noise)
 good=(flag==0)&(flags==0)&(flux>18*err)&(np.hypot(dx,dy)<5)
 zp=m+2.5*np.log10(np.maximum(flux,1))
 for _ in range(2):
  mx,my,mz=[np.median(v[good]) for v in (dx,dy,zp)]
  good&=(np.hypot(dx-mx,dy-my)<1)&(abs(zp-mz)<.22)
 assert good.sum()>=8,(row.expnum,good.sum())
 f24=10**(.4*(mz-24-sun[row.band]))
 rec=dict(dx=mx,dy=my,nstar=good.sum(),sig_ast=.263*np.hypot(stats(dx[good])[1],stats(dy[good])[1]),zp=mz,sig_zp=stats(zp[good])[1],f24=f24,noise=noise)
 return rec
def plant(im,x,y,flux,fwhm,beta=3.5):
 # circular Moffat normalized to calibration aperture. No Poisson realization.
 h=28;alpha=fwhm/(2*np.sqrt(2**(1/beta)-1))
 for u,v,a in zip(x,y,flux):
  if not(h+1<u<im.shape[1]-h-1 and h+1<v<im.shape[0]-h-1):continue
  i=int(round(u));j=int(round(v))
  yy,xx=np.mgrid[j-h:j+h+1,i-h:i+h+1]
  d2=(xx-u)**2+(yy-v)**2
  profile=(1+d2/alpha**2)**(-beta)
  im[j-h:j+h+1,i-h:i+h+1]+=a*profile/profile[d2<=100].sum()
def reproject(im,wcs,c):
 # interpolate smooth TPV mapping on sparse lattice
 ys=np.arange(0,H+1,64);xs=np.arange(0,W+1,64)
 x,y=np.meshgrid(xs,ys)
 px,py=pixels(x,y,(wcs,c['dx'],c['dy']))
 full=lambda u:RectBivariateSpline(ys,xs,u)(np.arange(H),np.arange(W)).astype('f4')
 xx,yy=full(px),full(py)
 val=map_coordinates(im,[yy,xx],order=1,cval=0)
 edge=(xx<20)|(xx>im.shape[1]-21)|(yy<20)|(yy>im.shape[0]-21)
 val[edge]=np.nan
 return val*(scale/.263)**2/c['f24']
def reduce(label,inject=None):
 out=Path(label);out.mkdir(exist_ok=True)
 ref=pd.read_csv('desrefs.csv')
 tab=layout()
 res=[]
 for i,row in enumerate(tab.itertuples()):
  fn=root/row.file
  assert sha256(fn.read_bytes()).hexdigest()==row.sha256
  with fitsio.FITS(str(fn)) as fitsfile:
   ext=fitsfile[1]
   wcs=WCS(fits.Header.fromstring(str(ext.read_header()),sep='\n'))
   im=ext.read().astype('f4')
  if inject is not None:
   truth=inject[i]
   c=pd.read_csv('real/cal.csv').iloc[i]
   x,y=pixels(truth[:,0],truth[:,1],(wcs,c.dx,c.dy))
   plant(im,x,y,c.f24*10**(.4*(24-truth[:,2])),row.seeing/.263)
  c=calibrate(im,wcs,ref,row)
  val=reproject(im,wcs,c)
  np.save(out/(str(i)+'.npy'),val.astype('f4'))
  print(i,row.expnum,'Nstars',c['nstar'],'ast,zp,szp,f24,noise,area',np.round([c[k] for k in ['sig_ast','zp','sig_zp','f24','noise']]+[np.isfinite(val).mean()],3),flush=True)
  res.append(c)
 pd.concat([tab,pd.DataFrame(res)],axis=1).to_csv(out/'cal.csv',index=False)
if __name__=='__main__':reduce('real')
