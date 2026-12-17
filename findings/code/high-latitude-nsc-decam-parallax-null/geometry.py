import numpy as np
from astropy import units as u
from astropy.time import Time
from astropy.coordinates import EarthLocation,get_body_barycentric
from astropy.utils import iers
iers.conf.auto_download=False
S=206264.80624709636
MU=0.01720209895**2
def axes(ra,dec):
 a,d=np.deg2rad([ra,dec])
 return np.array([[-np.sin(a),np.cos(a),0],[-np.cos(a)*np.sin(d),-np.sin(a)*np.sin(d),np.cos(d)],[np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)]])
def unit(ra,dec):
 a,d=np.deg2rad([ra,dec])
 return np.column_stack([np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)])
def project(r):
 return S*r[...,:2]/r[...,2:]
def radec(v):
 x,y,z=np.moveaxis(v,-1,0)
 return np.stack([np.degrees(np.arctan2(y,x))%360,np.degrees(np.arctan2(z,np.hypot(x,y)))],axis=-1)
def obs(mjd,north=False):
 t=Time(mjd,format='mjd',scale='utc')
 site=EarthLocation.from_geodetic(*((-111.6,31.96,2100) if north else (-70.8065,-30.169,2207)))
 xyz=site.get_gcrs_posvel(t)[0].xyz.to_value(u.au)
 return (get_body_barycentric('earth',t).xyz.to_value(u.au)+xyz).T
def pos(x,v,t):
 # Keplerian propagation using universal variables (elliptic and near parabolic)
 x=np.asarray(x);v=np.asarray(v);t=np.asarray(t)
 r=np.linalg.norm(x,axis=-1);rv=np.sum(x*v,axis=-1);alpha=2/r-np.sum(v*v,axis=-1)/MU
 chi=np.sqrt(MU)*t/r
 for _ in range(5):
  z=alpha*chi**2
  C=.5+z*(-1/24+z*(1/720+z*(-1/40320+z/3628800)))
  D=1/6+z*(-1/120+z*(1/5040+z*(-1/362880+z/39916800)))
  f=rv/np.sqrt(MU)*chi**2*C+(1-alpha*r)*chi**3*D+r*chi-np.sqrt(MU)*t
  chi-=f/(rv/np.sqrt(MU)*chi*(1-z*D)+(1-alpha*r)*chi**2*C+r)
 return (1-chi**2*C/r)[...,None]*x+(t-chi**3*D/np.sqrt(MU))[...,None]*v
