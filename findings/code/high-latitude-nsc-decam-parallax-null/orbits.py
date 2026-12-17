"""Model-dependent catalog injection. Does not measure NSC detection efficiency."""
from finalvet import *
from directions import labels,motion
from dl import get
from catalog import cone
import tempfile,os
from scipy.spatial.distance import pdist,squareform
def chips(name):
 info=json.loads((base/(name+'.json')).read_text())
 sql=('select ra,dec,exposure,depth10sig,fwhm,ccdnum,'+','.join(f'vertex_{a}{j}' for a in ('ra','dec') for j in range(1,5))+
      ' from nsc_dr2.chip where '+cone(info['ra'],info['dec'],info['r']+.5)+' and nmeas>0')
 p=get(str(base/(name+'_chips')),sql)
 c=pd.read_csv(p)
 assert len(c)%50000!=0
 return info,c
def simulate(name,n=800,seed=5311):
 info,c=chips(name)
 e=meta().merge(c,on='exposure',suffixes=('_ex','')).sort_values('mjd')
 e=e[(e.depth10sig>17)&(e.depth10sig<26)].reset_index(drop=True)
 rot=axes(info['ra'],info['dec'])
 V=project(unit(e[[f'vertex_ra{j}' for j in range(1,5)]].values.ravel(),e[[f'vertex_dec{j}' for j in range(1,5)]].values.ravel())@rot.T).reshape(-1,4,2)
 a=np.roll(V,-1,axis=1)-V
 t,first,ii=np.unique(e.mjd.values+e.exptime.values/172800,return_index=True,return_inverse=True)
 E=obs(t,name.startswith('N'))@rot.T
 radius=info['r']*3600
 rng=np.random.default_rng(seed+int(name[1:])+(10000 if name.startswith('N') else 0))
 results=[]
 key='stress'+name
 mcols=e['filter'].map(solar).values
 for k in range(n):
  bounds=[100,500,1000,6000,100000]
  cls=k%10;band=k//10%4
  D=np.exp(rng.uniform(*np.log(bounds[band:band+2])))
  mag=[18.5,20.,21.5,23.][k//40%4]
  ang=rng.uniform(0,2*np.pi);rho=radius*np.sqrt(rng.uniform())
  X=np.array([rho*np.cos(ang),rho*np.sin(ang),S]);X*=D/np.linalg.norm(X)
  v,inc,ecc,vr,vt=motion(X[None,:],rot,[cls],rng)
  v=v[0]
  x=project(pos(X,v,t-np.median(t))-E)
  q=x[ii,None,:]-V
  z=a[:,:,0]*q[:,:,1]-a[:,:,1]*q[:,:,0]
  ok=((np.min(z,axis=1)>=0)|(np.max(z,axis=1)<=0))&(np.sum(x[ii]**2,axis=1)<radius**2)
  j=np.where(ok)[0]
  j=j[np.unique(ii[j],return_index=True)[1]]
  sn=10*10**(.4*(e.depth10sig.values[j]-mag-mcols[j]))
  meas=sn+rng.standard_normal(len(j))
  det=(meas>5.)
  j=j[det];sn=sn[det];meas=meas[det]
  err=np.hypot(.055,.65*e.fwhm.values[j]/sn)
  coord=x[ii[j]]+rng.normal(size=(len(j),2))*err[:,None]
  mr=mag-2.5*np.log10(meas/sn)
  # Any synthetic detection sharing 0.7 arcsec with another is omitted.
  R=squareform(pdist(coord)) if len(j) else np.zeros((0,0))
  mask=(np.sum(R<.7,axis=1)==1)&(err<.25)&(mr+mcols[j]>15)&(mr+mcols[j]<25)&(meas<1085)
  u=ii[j[mask]]
  y=coord[mask];et=E[u]
  nb=len(u);n4=False;passed=False;est=np.nan
  if nb>=6:
   b=pd.DataFrame(dict(mid=t[u],mr=mr[mask]))
   count,rows=link(key,b,y,et)
   for sub in np.array_split(rows[:min(12,len(rows))],min(12,len(rows))) if len(rows) else []:
    f=select(b,y,et,sub)
    if len(f):
     n4=True
     ls=vet(b,y,et,f)
     if len(ls):
      g=ls[(ls.n>=6)&ls.valid]
      if len(g):
       passed=True;est=g.au.iloc[0];break
  results.append([name,k,D,mag,labels[cls],inc[0],ecc[0],vr[0],vt[0],int(ok.sum()),len(j),nb,n4,passed,est])
 out=pd.DataFrame(results,columns='field trial distance r group inc e vr vt chip_hits detect usable four_in_first12 six_in_first12 estimate'.split())
 out.to_csv('run/'+name+'_direction.csv',index=False)
 print(name,len(e),len(t),out.six_in_first12.sum(),flush=True)
if __name__=='__main__':
 for name in sys.argv[1:]:
  if not Path('run/'+name+'_direction.csv').exists():
   try:simulate(name)
   except Exception:traceback.print_exc()
