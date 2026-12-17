from inspectcat import clean,meta,base
from geometry import *
from pathlib import Path
import pandas as pd,ctypes as ct,time,json,sys
from scipy.optimize import least_squares
lib=ct.CDLL('./link.so')
array=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
lib.link4.argtypes=[ct.c_int,array,ct.c_double,ct.c_char_p,np.ctypeslib.ndpointer(dtype=np.int64)]
lib.link4.restype=None
solar={'g':.46,'r':0.,'i':-.12,'z':-.15}
def prep(name,b,info):
 e=meta().iloc[b.exp]
 b=b.copy()
 b['mid']=e.mjd.values+e.exptime.values/172800
 b['expnum']=e.expnum.values
 b['mr']=b.mag-b.band.map(solar)
 if name=='Eris':b=b[b.mr<21]
 b=b.sort_values(['mid','id']).reset_index(drop=True)
 rot=axes(info['ra'],info['dec'])
 x=project(unit(b.ra,b.dec)@rot.T)
 t,ind=np.unique(b.mid,return_inverse=True)
 E=(obs(t,name.startswith('N'))@rot.T)[ind]
 return b,x,E
def link(name,b,x,E,reverse=False,rmin=100):
 key=name+('_rev' if reverse else '_pos')
 out='run/'+key+'.dat'
 matrix=np.ascontiguousarray(np.column_stack([b.mid,x,x*E[:,2:]/S-E[:,:2],b.mr]),dtype=float)
 count=np.zeros(3,np.int64)
 lib.link4(len(b),matrix,rmin,out.encode(),count)
 return count.tolist(),np.fromfile(out).reshape(-1,6)
def fit(t,x,E,par,w):
 t=t-t[0]
 from scipy.optimize import least_squares
 vz=w*S
 a=x+par*(E[:,:2]-x*E[:,2:]/S)+vz*t[:,None]*(x-x[0])/S
 v,z=np.polyfit(t,a,1)
 def state(P):
  u,v,p,dx,dy,dz=P
  return np.array([u,v,S])/p,np.array([dx+u*dz/S,dy+v*dz/S,dz])/p
 def residual(P):
  X,V=state(P)
  return (project(pos(X,V,t)-E)-x).ravel()
 init=np.r_[z,par,v,vz]
 sol=least_squares(residual,init,x_scale='jac',max_nfev=15)
 X,V=state(sol.x)
 dist=np.linalg.norm(X)
 fesc=np.linalg.norm(V)/np.sqrt(2*MU/dist)
 rms=np.sqrt(np.mean(sol.fun**2)*2)
 slope,inter=np.polyfit(t,x,1)
 straight=np.sqrt(np.mean((x-inter-t[:,None]*slope)**2)*2)
 cov=np.linalg.pinv(sol.jac.T@sol.jac)
 errp=.16*np.sqrt(abs(cov[2,2]))
 return [dist,dist**2/S*errp,fesc,rms,straight,*X,*V,sol.x[2]]
def run(name,write=True):
 start=time.time()
 info=json.loads((base/(name+'.json')).read_text())
 b,x,E=prep(name,clean(name),info)
 print(name,'input',len(b),flush=True)
 for rev in (False,True):
  key=name+('_rev' if rev else '_pos')
  ee=E*(-1 if rev else 1)
  rmin=85 if name=='Eris' else 100
  counts,rows=link(name,b,x,ee,rev,rmin)
  print(key,counts,'time',round(time.time()-start,2),flush=True)
  res=[]
  for row in rows:
   i=row[:4].astype(int)
   r=fit(b.mid.values[i],x[i],ee[i],*row[4:])
   res.append([*i,*r])
  f=pd.DataFrame(res,columns='a b c d au sdAu vesc rms linear X Y Z vx vy vz par'.split())
  good=f[(f.au.between(rmin,1.e5))&(f.par>0)&(f.vesc<1)&(f.rms<=.4)&(f.linear>=.8)]
  print(key,'bound',len(good),flush=True)
  if write:
   f.to_csv('run/'+key+'.csv',index=False)
   b.iloc[np.unique(rows[:,:4].astype(int))].to_csv('run/'+key+'_obs.csv')
   Path('run/'+key+'.json').write_text(json.dumps(dict(**info,nsel=len(b),nights=int(np.floor(b.mid).nunique()),pairs=counts[0],triples=counts[1],quads=counts[2],bound=len(good))))
if __name__=='__main__':
 Path('run').mkdir(exist_ok=True)
 for name in sys.argv[1:]:run(name)
