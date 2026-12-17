from geometry import *
labels=['prograde','retrograde','polar','eccentric_in','eccentric_out','radial_in','radial_out','fast_pro','fast_retro','isotropic']
pole=np.array([0.,-np.sin(np.deg2rad(23.43929)),np.cos(np.deg2rad(23.43929))])
def motion(X,rot,group,rng):
 r=np.linalg.norm(X,axis=-1)
 radial=X/r[...,None]
 east=np.cross(pole@rot.T,radial)
 east/=np.linalg.norm(east,axis=-1,keepdims=True)
 north=np.cross(radial,east)
 n=len(X)
 th=rng.uniform(0,2*np.pi,n)
 vt=rng.uniform(.42,.87,n);vr=rng.uniform(-.28,.28,n)
 for i,g in enumerate(group):
  if g in (0,1,7,8):
   th[i]=rng.uniform(-1.37,1.37)+(np.pi if g in (1,8) else 0.)
   if g>=7:vt[i]=rng.uniform(.961,.997);vr[i]=0.
  if g==2:th[i]=rng.choice([-1.,1.])*np.pi/2
  if g in (3,4):vt[i]=rng.uniform(.17,.37);vr[i]=(-1 if g==3 else 1)*rng.uniform(.74,.91)
  if g in (5,6):vt[i]=rng.uniform(.001,.035);vr[i]=(-1 if g==5 else 1)*rng.uniform(.2,.992)
  if g==9:
   speed=rng.uniform(.005,.998);q=rng.uniform(-1,1)
   vt[i]=speed*np.sqrt(1-q*q);vr[i]=speed*q
 V=((east*np.cos(th)[:,None]+north*np.sin(th)[:,None])*vt[:,None]+radial*vr[:,None])*np.sqrt(2*MU/r)[:,None]
 h=np.cross(X,V)
 inc=np.degrees(np.arccos((h@rot@pole)/np.linalg.norm(h,axis=1)))
 ecc=np.linalg.norm(np.cross(V,h)/MU-radial,axis=1)
 assert np.max(vr**2+vt**2)<1 and np.max(ecc)<1
 return V,inc,ecc,vr,vt
