from reduce import *
from scipy.ndimage import maximum_filter
import ctypes as ct,time
lib=ct.CDLL('./libstack.so')
i2=np.ctypeslib.ndpointer(dtype='i2',flags='C_CONTIGUOUS')
i4=np.ctypeslib.ndpointer(dtype='i4',flags='C_CONTIGUOUS')
lib.stack.argtypes=[i2,ct.c_int,ct.c_int,ct.c_int,ct.c_int,i4,i2,i4]
lib.stack.restype=None
def factors(tab):
 t=tab.mid.values
 E=obs(t)@rot.T
 sel=~tab.hold.values
 dt=(t-t[sel].mean())/365.25
 P=-E[:,:2]
 P-=P[sel].mean(0)
 return dt,P
def templates(rlo=6000,rhi=100000):
 # log-spaced parallax grid further subdivided for sub-arcsecond steps
 ps=np.geomspace(S/rhi,S/rlo,31)
 bank=[]
 for a,b in zip(ps,ps[1:]):
  for p in np.linspace(a,b,int(np.ceil((b-a)/.44)),endpoint=False):
   vmax=365.25*np.sqrt(2*MU*p/S)*p
   step=.24
   n=int(np.floor(vmax/step))
   for i in range(-n,n+1):
    for j in range(-n,n+1):
     if (i*i+j*j)*step**2 < vmax**2:bank.append([p,i*step,j*step])
 return np.array(bank)
def shifts(bank,dt,P,sign):
 return np.rint((bank[:,None,0:1]*P*sign+bank[:,None,1:]*dt[None,:,None])/scale).astype('i4')
def search(label,sign=1,test=None,rlo=6000,rhi=100000):
 path=Path(label)
 tab=pd.read_csv(path/'stats.csv');dt,P=factors(tab)
 maps=np.load(path/'maps.npy',mmap_mode='r')
 assert sum(~tab.hold)==15 and W%32==0
 bank=templates(rlo,rhi);off=shifts(bank,dt,P,sign)
 pad=(np.max(abs(off))//32+1)*32
 print(label,sign,len(bank),'pad',pad,flush=True)
 if test:bank=bank[:test];off=off[:test]
 data=np.pad(maps[~tab.hold],((0,0),(pad,pad),(pad,pad)))
 stride=data.shape[2]
 ptr=np.ascontiguousarray(((off[:,:,1]+pad)*stride+off[:,:,0]+pad)[:,~tab.hold]+np.arange(15)*stride*data.shape[1],dtype='i4')
 key=str(sign)+'_'+str(rlo)
 chk=path/('part'+key+'.npz')
 best=np.zeros((H,W),dtype='i2');arg=np.full((H,W),-1,'i4')
 tic=time.time()
 start=0
 if not test and chk.exists():
  z=np.load(chk);start=int(z['done']);best=z['best'];arg=z['arg']
 for k in range(start,len(bank),2048):
  sub=ptr[k:k+2048];prior=best.copy()
  lib.stack(data,stride,W,H,len(sub),sub,best,arg)
  arg[best>prior]+=k
  print(k+len(sub),round(time.time()-tic,2),int((arg>=0).sum()),best.max()/1200,flush=True)
  if not test:
   np.savez(path/'partial.npz',done=k+len(sub),best=best,arg=arg)
   (path/'partial.npz').replace(chk)
 y,x=np.where((best>=8400)&(maximum_filter(best,7)==best))
 idx=arg[y,x]
 xx=x[:,None]+off[idx,:,0];yy=y[:,None]+off[idx,:,1]
 inside=(xx>=0)&(xx<W)&(yy>=0)&(yy<H)
 pts=maps[np.arange(len(tab)),np.clip(yy,0,H-1),np.clip(xx,0,W-1)]*inside
 used=pts>0
 z=(pts-2048*used)/12.
 d=~tab.hold.values
 nights=tab.night.values
 n=np.unique(nights[d])
 groups=np.array([np.logical_and(nights==j,d) for j in n],float)
 nightz=(z@groups.T)/np.maximum(1,np.sqrt(used@groups.T))
 nh=(nightz>=1.5).sum(axis=1)
 span=np.max(np.where(nightz>=1.5,n,0),axis=1)-np.min(np.where(nightz>=1.5,n,100000),axis=1)
 hv=used[:,~d].sum(axis=1);hz=z[:,~d].sum(axis=1)/np.maximum(1,np.sqrt(hv))
 s=z[:,d].sum(axis=1)/np.maximum(1,np.sqrt(used[:,d].sum(axis=1)))
 assert np.all(abs(s-best[y,x]/1200)<.001)
 # At least 3 supporting nights spanning 30 d, two usable withheld images,
 # at least two positive withheld, and no single night dominates.
 ok=(nh>=3)&(span>=30)&(hv>=2)&(hz>=3)&((z[:,~d]>0).sum(axis=1)>=2)&(np.max(z@groups.T,axis=1)<.5*z[:,d].sum(axis=1))
 f=pd.DataFrame(dict(x=x,y=y,template=idx,p=bank[idx,0],vx=bank[idx,1],vy=bank[idx,2],score=s,nights=nh,span=span,test_n=hv,test_score=hz,passed=ok))
 print('peaks,pass',len(f),sum(ok),flush=True)
 if not test:
  f.to_csv(path/('peaks'+key+'.csv'),index=False)
  np.savez_compressed(path/('values'+key+'.npz'),xx=xx,yy=yy,used=used,z=z)
 return f
if __name__=='__main__':
 search(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]) if len(sys.argv)>3 else None)
