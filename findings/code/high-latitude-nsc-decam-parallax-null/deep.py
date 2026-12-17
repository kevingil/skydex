import reduce as tools
from reduce import *
from directions import motion,labels
from scipy.ndimage import maximum_filter
from scipy.spatial import cKDTree
import time,ctypes as ct
H,W=1280,2560
scale=.39
cx,cy=0.,0.
from deepfetch import tile
ccd=sys.argv[1]
field=Path('deep')/ccd
_,ra0,dec0=tile(ccd)
rot=axes(ra0,dec0)
for k in ('H','W','scale','cx','cy','rot'):setattr(tools,k,globals()[k])
def layout():
 t=pd.read_csv(field/'frames.csv')
 t['mid']=t.mjd+t.exptime/172800
 t['night']=np.floor(t.mid).astype(int)
 t['hold']=t.night==57798
 assert len(t)==30 and len(t[t.hold])==6
 return t
def reduce_near(label,inject=None):
 out=Path(label);out.mkdir(exist_ok=True)
 ref=pd.read_csv(field/'refs.csv')
 ref['mag_auto_i']=ref.imag;ref['mag_auto_r']=ref.rmag
 ref['spread_model_r']=np.where(ref.class_star>.75,0.,1.)
 tab=layout()
 res=[]
 for i,row in enumerate(tab.itertuples()):
  fn=field/row.file
  assert sha256(fn.read_bytes()).hexdigest()==row.sha256
  with fitsio.FITS(str(fn)) as f:
   wcs=WCS(fits.Header.fromstring(str(f[1].read_header()),sep='\n'))
   im=f[1].read().astype('f4')
  if inject is not None:
   c=pd.read_csv(field/'sky/cal.csv').iloc[i];t=inject[i]
   x,y=pixels(t[:,0],t[:,1],(wcs,c.dx,c.dy))
   plant(im,x,y,c.f24*10**(.4*(24-t[:,2])),row.seeing/.263)
  c=calibrate(im,wcs,ref,row)
  v=reproject(im,wcs,c)
  np.save(out/f'{i}.npy',v.astype('f4'))
  print(i,c['nstar'],np.round([c['sig_ast'],c['zp'],c['sig_zp'],c['f24'],np.isfinite(v).mean()],3),flush=True)
  res.append(c)
 pd.concat([tab,pd.DataFrame(res)],axis=1).to_csv(out/'cal.csv',index=False)
def prepare(label):
 out=Path(label);tab=pd.read_csv(out/'cal.csv')
 maps=np.zeros((len(tab),H,W),np.int16)
 for band in 'i':
  ii=tab.index[tab.band==band]
  a=[]
  for i in ii:
   im=np.load(out/f'{i}.npy')
   fwhm=2.05 if band=='r' else 1.38
   a.append(gaussian_filter(im,np.sqrt(fwhm**2-tab.seeing[i]**2)/(2.355*scale)))
  a=np.stack(a)
  d=~tab.hold.values[ii];nights=tab.night.values[ii]
  with warnings.catch_warnings():
   warnings.simplefilter('ignore')
   master=np.nanmedian(a[d],axis=0)
   mask=maximum_filter(np.nan_to_num(master,nan=0.),size=11)>.19
   for nt in np.unique(nights):
    # leave out the entire night and all withheld epochs
    sel=(nights!=nt)&d
    med=np.nanmedian(a[sel],axis=0)
    good=(np.isfinite(a[sel]).sum(axis=0)>=2)&(~mask)
    for j in np.flatnonzero(nights==nt):
     i=ii[j]
     v=a[j]-med
     use=good&np.isfinite(v)
     bg,sig=stats(v[use])
     maps[i][use]=1024+np.rint(5*np.clip((v[use]-bg)/sig,-4.2,4.2)).astype('i2')
     tab.loc[i,'sigma']=sig;tab.loc[i,'usable']=use.mean()
     print(i,band,round(use.mean(),3),round(sig,4),flush=True)
 np.save(out/'maps.npy',maps)
 tab.to_csv(out/'stats.csv',index=False)
def epoch(tab,sign=1):
 t=tab.mid.values;dt=t-(t[0]+t[23])/2
 E=sign*obs(t)@rot.T
 return dt,E
def templates(rlo,rhi,step=.56):
 # Tangent-plane endpoint increments in arcsec over the discovery span.
 # Log grid. Compress the degenerate Earth-parallel velocity component
 # by the orbital curvature tolerance, retaining a full speed disc.
 t=layout().mid.values
 span=t[23]-t[0]
 dists=np.geomspace(rlo,rhi,1+int(np.ceil(np.log(rhi/rlo)/.12)))
 result=[]
 for D in dists:
  radius=span*S*np.sqrt(2*MU/D)/D
  result.append([D,0.,0.])
  rings=int(np.ceil(radius/step))
  for j in range(1,rings+1):
   r=radius*j/rings*.999
   m=max(6,2*int(np.ceil(np.pi*r/step)))
   th=(np.arange(m)+.5*(j%2))*(2*np.pi/m)
   result.extend(np.column_stack([np.full(m,D),r*np.cos(th),r*np.sin(th)]))
 return np.array(result)
def shifts(bank,tab,sign):
 dt,E=epoch(tab,sign)
 s=dt[23]-dt[0]
 p=S/bank[:,0]
 # Reference ray through field centre as viewed from mean discovery observer.
 origin=E[:24].mean(axis=0)
 r=np.sqrt(bank[:,0]**2-np.sum(origin[:2]**2))
 y=(origin[None,None,:2]-E[None,:,:2])*p[:,None,None]+bank[:,None,1:]*dt[None,:,None]/s
 y/=((r[:,None]-E[None,:,2])/bank[:,0,None])[:,:,None]
 return np.rint(y/scale).astype('i4')
def seed(label,number):
 path=Path(label);path.mkdir(exist_ok=True)
 rng=np.random.default_rng(number)
 tab=layout();dt,E=epoch(tab)
 n=1200
 # Place 120 objects of each geometry with 40 in each distance interval.
 k=rng.permutation(n);group=k%10;bins=k//10%3
 bounds=np.array([100.,500.,1000.,6000.])
 d=np.exp(rng.uniform(np.log(bounds[bins]),np.log(bounds[bins+1])))
 mags=np.array([22.,23.,23.5,24.,24.5])[k//30%5]
 x=rng.uniform(0,W,n);y=rng.uniform(0,H,n)
 ray=unit(*sky(x,y).T)@rot.T
 origin=E[:24].mean(axis=0);dot=ray@origin
 X=origin+ray*(np.sqrt(d*d-origin@origin+dot**2)-dot)[:,None]
 V,inc,ecc,vr,vt=motion(X,rot,group,rng)
 p=project(pos(X,V,dt[:,None])-E[:,None,:])
 truth=np.stack([p[:,:,0]/scale+W/2,p[:,:,1]/scale+H/2,np.broadcast_to(mags,p.shape[:2])],axis=-1)
 pd.DataFrame(dict(group=np.array(labels)[group],x=x,y=y,distance=d,r=mags,inc=inc,e=ecc,vr=vr,vt=vt,vx=V[:,0],vy=V[:,1],vz=V[:,2])).to_csv(path/'plants.csv',index=False)
 np.save(path/'truth.npy',truth)
 return truth
near_lib=ct.CDLL('./deepstack.so')
i2=np.ctypeslib.ndpointer(dtype='i2',flags='C_CONTIGUOUS')
i4=np.ctypeslib.ndpointer(dtype='i4',flags='C_CONTIGUOUS')
near_lib.stack.argtypes=[i2,ct.c_int,ct.c_int,ct.c_int,ct.c_int,i4,i2,i4]
near_lib.stack.restype=None
def search(label,sign,lo,hi,step=.56):
 path=Path(label);key=str(sign)+'_'+str(lo)
 if (path/('peaks'+key+'.csv')).exists():return
 tab=layout()
 bank=templates(lo,hi,step)
 off=shifts(bank,tab,sign)
 pad=int(np.max(abs(off))//32+1)*32
 print(label,key,'templates',len(bank),'pad',pad,flush=True)
 maps=np.load(path/'maps.npy',mmap_mode='r')
 data=np.pad(maps[:24],((0,0),(pad,pad),(pad,pad)))
 stride=data.shape[2]
 ptr=np.ascontiguousarray(((off[:,:,1]+pad)*stride+off[:,:,0]+pad)[:,:24]+np.arange(24)*stride*data.shape[1],dtype='i4')
 best=np.zeros((H,W),dtype='i2');arg=np.full((H,W),-1,'i4')
 chk=path/('part'+key+'.npz');tic=time.time();start=0
 if chk.exists():
  z=np.load(chk);start=int(z['done']);best=z['best'];arg=z['arg']
 for k in range(start,len(bank),4096):
  sub=ptr[k:k+4096];prior=best.copy()
  near_lib.stack(data,stride,W,H,len(sub),sub,best,arg)
  arg[best>prior]+=k
  print(k+len(sub),round(time.time()-tic,2),int((arg>=0).sum()),best.max()/500,flush=True)
  np.savez(path/('partial'+key+'.npz'),done=k+len(sub),best=best,arg=arg)
  (path/('partial'+key+'.npz')).replace(chk)
 y,x=np.where((best>=3500)&(maximum_filter(best,7)==best))
 idx=arg[y,x]
 xx=x[:,None]+off[idx,:,0];yy=y[:,None]+off[idx,:,1]
 inside=(xx>=0)&(xx<W)&(yy>=0)&(yy<H)
 pts=maps[np.arange(len(tab)),np.clip(yy,0,H-1),np.clip(xx,0,W-1)]*inside
 used=pts>0
 z=(pts-1024*used)/5.
 d=~tab.hold.values
 groups=(tab.night.values[None,:]==np.unique(tab.night.values[d])[:,None]).astype(float)
 nightz=(z@groups.T)/np.maximum(1,np.sqrt(used@groups.T))
 nh=(nightz>=2.).sum(axis=1)
 nights=np.unique(tab.night.values[d])
 span=np.max(np.where(nightz>=2.,nights,0),axis=1)-np.min(np.where(nightz>=2.,nights,100000),axis=1)
 hv=used[:,~d].sum(axis=1);hz=z[:,~d].sum(axis=1)/np.maximum(1,np.sqrt(hv))
 s=z[:,d].sum(axis=1)/np.maximum(1,np.sqrt(used[:,d].sum(axis=1)))
 assert np.all(abs(s-best[y,x]/500)<.001)
 ok=(nh>=3)&(span>=2)&(hv>=4)&(hz>=4)&((z[:,~d]>0).sum(axis=1)>=4)&(np.max(z@groups.T,axis=1)<.60*z[:,d].sum(axis=1))
 f=pd.DataFrame(dict(x=x,y=y,template=idx,d=bank[idx,0],vx=bank[idx,1],vy=bank[idx,2],score=s,nights=nh,span=span,test_n=hv,test_score=hz,passed=ok))
 print('peaks,pass',len(f),sum(ok),flush=True)
 np.savez_compressed(path/('values'+key+'.npz'),xx=xx,yy=yy,used=used,z=z)
 f.to_csv(path/('peaks'+key+'.csv'),index=False)
def run(label,seednum=0):
 path=Path(label)
 if not (path/'cal.csv').exists():reduce_near(label,seed(label,seednum) if seednum else None)
 if not (path/'stats.csv').exists():prepare(label)
 for lo,hi in [(1000,6000),(500,1000),(100,500)]:
  search(label,1,lo,hi)
  if not seednum:search(label,-1,lo,hi)
if __name__=='__main__':
 from deepfetch import fetch
 if not (field/'frames.csv').exists() or len(pd.read_csv(field/'frames.csv'))<30:fetch(ccd)
 run(field/'sky')
 if ccd in ('N25','S21','N14'):run(field/'inj',int(sys.argv[2]))
 else:
  import slow
  slow.run(ccd)
