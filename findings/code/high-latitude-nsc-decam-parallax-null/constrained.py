"""Admissible orbit fit. Profile out two coordinates and inverse distance.
Use a speed-constrained linear least squares update with two-body correction."""
from geometry import *
def bound_fit(t,x,E,par,w):
 t=t-t[0]
 n=len(t)
 A=np.tile(np.eye(2),(n,1))
 P=x*E[:,2:]/S-E[:,:2]
 L=np.column_stack([A,P.ravel()])
 B=np.column_stack([A,-x.ravel()/S])*np.repeat(t,2)[:,None]
 inv=np.linalg.pinv(L)
 C=B-L@(inv@B)
 lam,R=np.linalg.eigh(C.T@C)
 def solve(y,limit):
  # Minimize sum of squared residuals within a sphere in velocity space.
  a=R.T@(C.T@y)
  dv=a/np.maximum(lam,1.e-15)
  if dv@dv>limit*limit:
   lo=0;hi=np.linalg.norm(a)/limit
   for _ in range(44):
    mid=(lo+hi)*.5
    v=a/(lam+mid)
    if v@v>limit*limit:lo=mid
    else:hi=mid
   dv=a/(lam+hi)
  vel=R@dv
  z=inv@(y-B@vel)
  return z,vel
 p=max(1,par);y=x.ravel()
 for i in range(6):
  vmax=.998*np.sqrt(2*MU*p/S)*p
  z,vel=solve(y,vmax)
  if z[2]<.1:return [np.nan]*12
  X=np.r_[z[:2],S]/z[2];V=vel/z[2]
  accel=pos(X,V,t)-X-V*t[:,None]
  y=(x-z[2]*(accel[:,:2]-x*accel[:,2:]/S)).ravel()
  if i>=2 and abs(z[2]-p)<p*1e-7:break
  p=z[2]
 dist=np.linalg.norm(X)
 rms=np.sqrt(np.sum((project(pos(X,V,t)-E)-x)**2)/n)
 fesc=np.linalg.norm(V)/np.sqrt(2*MU/dist)
 straight=np.linalg.norm(x-np.column_stack([t,np.ones(n)])@np.linalg.lstsq(np.column_stack([t,np.ones(n)]),x,rcond=None)[0])/np.sqrt(n)
 sd=.16*dist**2/S*np.linalg.norm(np.linalg.pinv(np.column_stack([L,B]))[2])
 return [dist,sd,fesc,rms,straight,*X,*V,z[2]]
