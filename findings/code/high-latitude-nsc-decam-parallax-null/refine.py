"""Independent dynamical check with reception to emission delay, topocentric Earth, barycentric inverse-square field."""
from tmeta import *
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares
from astropy.coordinates import get_body_barycentric_posvel
from scipy.stats import chi2
from pathlib import Path
_,_,_,_,_,X,Y,Z,vx,vy,vz,_=json.load(open('checks/S011_exception13/fit.json')).values()
R=axes(53.20129,-54.3007)
u0=np.array([X,Y,Z,vx,vy,vz])
ta=Time(b.mid.to_numpy(),format='mjd',scale='utc')
E=obs(b.mid.values)@R.T
dep0=ta.tdb.mjd[0]-np.linalg.norm(u0[:3]-E[0])/173.14463267
sun=get_body_barycentric_posvel('sun',Time(dep0,format='mjd',scale='tdb'))
Sun=np.array([sun[0].xyz.to_value(u.au),sun[1].xyz.to_value(u.au/u.day)])@R.T
observed=project(unit(b.ra,b.dec)@R.T)
errors=np.hypot(b[['raerr','decerr']].values,.055)
units=np.array([.001,.001,.05,1e-6,1e-6,2e-5])
def trajectory(par,ts=ta,earth=E):
 state=u0+par*units
 def rhs(t,y):return np.r_[y[3:],-MU*1.00134*y[:3]/np.linalg.norm(y[:3])**3]
 dt=ts.tdb.mjd-dep0
 integ=solve_ivp(rhs,[0,2400],state,rtol=2.e-12,atol=1.e-14,method='DOP853',dense_output=True)
 light=.88
 for i in range(4):
  delta=integ.sol(dt-light).T[:,:3]-earth
  light=np.linalg.norm(delta,axis=1)/173.14463267
 return project(delta)
def quantities(par):
 X,V=(u0+par*units).reshape(2,3)-Sun
 r=np.linalg.norm(X);conv=149597870.7/86400
 vr=X@V/r*conv;vt=np.linalg.norm(np.cross(X,V))/r*conv;esc=np.sqrt(2*MU/r)*conv
 return np.array([r,vt,vr,np.hypot(vt,vr),esc,vt/esc])
def jac(fun,a):
 da=np.eye(len(a))*.001
 return np.array([(fun(a+k)-fun(a-k))/.002 for k in da]).T
def solve(keep):
 def fun(par):return ((trajectory(par)-observed)/errors)[keep].ravel()
 z=least_squares(fun,np.zeros(6),jac=lambda a:jac(fun,a),xtol=1.e-9,max_nfev=16)
 c=np.linalg.inv(z.jac.T@z.jac)
 return z.x,c,z.fun@z.fun
def main():
 residuals=[];orbits=[];fits=[]
 for omit in [-1,4,0,1,2,3]:
  keep=np.arange(5)!=omit
  par,c,Q=solve(keep)
  fits.append((par,c,Q))
  dof=int(2*keep.sum()-6)
  q=quantities(par);J=jac(quantities,par)
  err=np.sqrt(np.diag(J@c@J.T))
  pred=trajectory(par);delta=observed-pred
  sigma=np.sqrt(Q/dof)
  print(omit,round(Q,3),np.round(q,6),np.round(err,6),np.round(np.linalg.norm(delta,axis=1),3),flush=True)
  names='r_AU vt_kms vr_kms speed_kms escape_kms ratio'.split()
  orbits.append(dict(omit=omit,chi2=Q,dof=dof,p_chi2=chi2.sf(Q,dof),inflate=sigma,**dict(zip(names,q)),**dict(zip(['se_'+k for k in names],err)),**dict(zip(['scaled_'+k for k in names],sigma*err))))
  if omit==-1:
   x=b[['id','expnum','ra','dec','raerr','decerr','mid','band','mag','err']].copy()
   x['utc']=ta.utc.isot;x['dx']=delta[:,0];x['dy']=delta[:,1];x['radial']=np.linalg.norm(delta,axis=1)
   x.to_csv(p/'astrometry.csv',index=False)
  else:
   i=omit
   j=jac(lambda v:trajectory(v)[i],par)
   cv=j@c@j.T+np.diag(errors[i]**2)
   xy=radec(np.r_[pred[i],S]@R)
   residuals.append(dict(omitted_row=i+1,exposure=b.expnum[i],pred_ra=xy[0],pred_dec=xy[1],east=delta[i,0],north=delta[i,1],miss=np.linalg.norm(delta[i]),major=np.sqrt(np.linalg.eigvalsh(cv).max()),minor=np.sqrt(np.linalg.eigvalsh(cv).min()),mahal=np.sqrt(delta[i]@np.linalg.solve(cv,delta[i]))))
 pd.DataFrame(residuals).sort_values('omitted_row').to_csv(p/'loo.csv',index=False)
 pd.DataFrame(orbits).to_csv(p/'solutions.csv',index=False)
 par,c,Q=fits[0]
 np.savez(p/'orbit.npz',par=par,cov=c,ref=dep0,state=u0+par*units)
 # Find unlinked exposures in the archive before downloading their chips.
 d=pd.read_csv('cache/S011_chips.csv')
 e=pd.read_csv('exp2.csv').merge(d,on='exposure',suffixes=('_e','')).sort_values('mjd')
 e=e[(e.mjd>b.mid.min())&(e.mjd<58803)&(e['filter'].isin(['g','r','i']))&(e.fwhm<1.5)]
 for t in b.mid:e=e[np.abs(e.mjd-t)>2.]
 times,ii=np.unique(e.mjd.values+e.exptime.values/172800,return_inverse=True)
 ts=Time(times,format='mjd',scale='utc')
 earth=obs(times)@R.T
 v=trajectory(par,ts,earth)
 V=project(unit(e[[f'vertex_ra{j}' for j in range(1,5)]].values.ravel(),e[[f'vertex_dec{j}' for j in range(1,5)]].values.ravel())@R.T).reshape(-1,4,2)
 l=np.roll(V,-1,axis=1)-V
 a=v[ii,None,:]-V;z=(l[:,:,0]*a[:,:,1]-l[:,:,1]*a[:,:,0])/np.linalg.norm(l,axis=2)
 use=(z.min(axis=1)>45)|(z.max(axis=1)<-45)
 co=radec(np.c_[v,np.full(len(v),S)]@R)
 e['predict_ra']=co[ii,0];e['predict_dec']=co[ii,1]
 unc=jac(lambda a:trajectory(a,ts,earth).ravel(),par).reshape(-1,2,6)
 e['position_sigma']=np.sqrt(np.linalg.eigvalsh(unc@c@unc.transpose(0,2,1))[:,1]*Q/4)[ii]
 e=e[use]
 e['priority']=e.depth10sig-.35*e.fwhm+e['filter'].map({'r':.35,'g':-.45,'i':.20})
 e=e.sort_values('priority',ascending=False)
 e=e.drop_duplicates('expnum')
 e[['expnum','mjd','filter','exptime','ccdnum','fwhm','depth10sig','predict_ra','predict_dec','position_sigma','priority']].to_csv(p/'predictions.csv',index=False)
if __name__=='__main__':main()
