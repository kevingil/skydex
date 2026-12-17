from search import *
from scipy.spatial import cKDTree
import traceback
# Predict to epochs not included in quadruplet, test without updating, then joint fit.
def vet(b,x,E,f,rmin=100):
 idx=np.arange(len(b))
 t=b.mid.values
 mr=b.mr.values
 tlist,first,which=np.unique(t,return_index=True,return_inverse=True)
 sky=cKDTree(x)
 result=[]
 for z in f.itertuples():
  sub=np.array([z.a,z.b,z.c,z.d],dtype=int)
  state=np.array([z.X,z.Y,z.Z]);v=np.array([z.vx,z.vy,z.vz])
  proj=project(pos(state,v,tlist-t[z.a])-E[first])
  lists=sky.query_ball_point(proj,1.25)
  nearby=[m for k,l in enumerate(lists) for m in l if which[m]==k and abs(mr[m]-np.median(mr[sub]))<.65 and np.min(np.abs(t[m]-t[sub]))>=1.]
  ds=[]
  for m in sorted(nearby,key=lambda m:np.linalg.norm(x[m]-proj[which[m]])):
   if not ds or np.min(np.abs(t[m]-t[ds]))>=1.:ds.append(m)
  if not ds:continue
  allidx=np.r_[sub,ds]
  err=np.linalg.norm(x[ds]-proj[which[ds]],axis=1)
  r=fit(t[allidx],x[allidx],E[allidx],z.par,z.vz/z.Z)
  dist,sd,frac,rms,lin=r[:5]
  ok=dist>=rmin and dist<=100000 and frac<1 and rms<=.4 and lin>=.8 and r[-1]>0 and np.ptp(mr[allidx])<=1
  result.append([z.Index,' '.join(map(str,allidx)),len(allidx),err.max(),ok,*r])
 return pd.DataFrame(result,columns='seed rows n maxoffset valid au sdAu vesc rms linear X Y Z vx vy vz par'.split())
def vet_field(name):
 info=json.loads((base/(name+'.json')).read_text())
 b,x,E=prep(name,clean(name),info)
 rmin=85 if name=='Eris' else 100
 for sign,sgn in [('pos',1),('rev',-1)]:
  key='run/'+name+'_'+sign
  f=pd.read_csv(key+'.csv')
  good=f[(f.au.between(rmin,1.e5))&(f.par>0)&(f.vesc<1)&(f.rms<=.4)&(f.linear>=.8)]
  v=vet(b,x,E*sgn,good,rmin)
  v.to_csv(key+'_ext.csv',index=False)
  if len(v):
   use=np.unique(np.array((' '.join(v.rows)).split(),int))
   b.iloc[use].to_csv(key+'_extobs.csv')
   print(key,len(good),len(v),v.valid.sum(),v.n.max(),flush=True)
if __name__=='__main__':
 for file in sorted(Path('run').glob('*_rev.json')):
  name=file.name.split('_')[0]
  if Path('run/'+name+'_rev_ext.csv').exists():continue
  try:vet_field(name)
  except Exception:traceback.print_exc()
