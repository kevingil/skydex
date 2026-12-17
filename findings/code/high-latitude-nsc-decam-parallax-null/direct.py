"""Post-hoc aperture test for extra-season shift-stack survivors."""
import numpy as np,pandas as pd,sys,json
from pathlib import Path
from scipy.stats import median_abs_deviation
from scipy.spatial import cKDTree
def flux(im,x,y):
 yy,xx=np.mgrid[-9:10,-9:10]
 rr=np.hypot(xx,yy)
 ap=rr<=2.21;ann=(rr>=5.1)&(rr<=9)
 ok=(x>=10)&(y>=10)&(x<im.shape[1]-10)&(y<im.shape[0]-10)
 x=np.clip(x,10,im.shape[1]-11);y=np.clip(y,10,im.shape[0]-11)
 v=im[y[...,None]+yy[ann],x[...,None]+xx[ann]]
 p=im[y[...,None]+yy[ap],x[...,None]+xx[ap]]-np.median(v,axis=-1)[...,None]
 a=p.sum(axis=-1);a[~ok]=np.nan
 return a,np.hypot(p@xx[ap],p@yy[ap])/np.maximum(1.e-9,a)
def direct(ccd,label='slow'):
 d=Path('deep')/ccd/label
 rng=np.random.default_rng(53487)
 stats=pd.read_csv(d/'stats.csv')
 t=stats.mid.values
 n=len(t);nights=stats.night.values;hold=stats.hold.values
 records=[]
 for sign in ([1] if label=='slowinj' else [1,-1]):
  tag=str(sign)+'_6000'
  p=pd.read_csv(d/('peaks'+tag+'.csv'));p=p[p.passed]
  if not len(p):continue
  v=np.load(d/('values'+tag+'.npz'))
  x,y=v['xx'][p.index],v['yy'][p.index]
  allflux=[];center=[];sig=[]
  for i in range(n):
   im=np.load(d/f'{i}.npy',mmap_mode='r')
   amp,moment=flux(im,x,y)
   allflux.append(amp);center.append(moment[:,i])
   noise=flux(im,rng.integers(15,im.shape[1]-15,6000),rng.integers(15,im.shape[0]-15,6000))[0]
   sig.append(median_abs_deviation(noise,scale='normal',nan_policy='omit'))
  allflux=np.stack(allflux,axis=-1)
  center=np.array(center).T;sig=np.array(sig)
  on=np.diagonal(allflux,axis1=1,axis2=2)
  dist=np.hypot(x[:,:,None]-x[:,None,:],y[:,:,None]-y[:,None,:])*.39
  use=(dist>=1.5)&np.isfinite(allflux)&(~hold[None,None,:])
  import warnings
  with warnings.catch_warnings():
   warnings.simplefilter('ignore')
   ref=np.nanmedian(np.where(use,allflux,np.nan),axis=2)
  usable=(use.sum(axis=2)>=3)&np.isfinite(on)
  sn=np.where(usable,(on-ref)/sig,0)
  good=(usable&(on>0)&(ref<.5*on)&(center<.9))
  accepted=[]
  for night in np.unique(nights):
   ii=nights==night
   score=(np.clip(sn[:,ii],-6,6)*good[:,ii]).sum(axis=1)/np.sqrt(np.maximum(1,usable[:,ii].sum(axis=1)))
   accepted.append((score>=2)&(good[:,ii].sum(axis=1)>=2))
  ok=np.array(accepted).T
  train=ok[:,:5].sum(axis=1);test=ok[:,5:].sum(axis=1)
  passed=(train>=3)&(test>=1)
  np.savez_compressed(d/('flux'+tag+'.npz'),peak=p.index.values,on=on,ref=ref,sig=sig,centroid=center,usable=usable,good=good,nightpass=ok)
  for i,j in enumerate(p.index):
   records.append([sign,j,train[i],test[i],passed[i]])
  print(ccd,label,sign,len(p),int(sum(passed)),flush=True)
 result=pd.DataFrame(records,columns='sign peak ntrain ntest passed'.split())
 result.to_csv(d/'aperture.csv',index=False)
 if label=='slowinj':
  a=pd.read_csv(d/'efficiency.csv')
  a['aperture']=False
  truth=np.load(d/'truth.npy')
  for idx in result.peak[result.passed]:
   ds=np.hypot(v['xx'][idx,:,None]-truth[:,:,0],v['yy'][idx,:,None]-truth[:,:,1])*.39
   a.loc[(np.median(ds,axis=0)<=1.2)&(np.percentile(ds,90,axis=0)<=2.),'aperture']=True
  a.to_csv(d/'aperture_eff.csv',index=False)
 return result
if __name__=='__main__':direct(sys.argv[1],*sys.argv[2:])
