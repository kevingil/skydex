from stack import *
from directions import motion,labels
from scores import score
def seeds(label='fake',rlo=6000,rhi=100000,seed=652913):
 rng=np.random.default_rng(seed)
 path=Path(label);path.mkdir(exist_ok=True)
 tab=layout()
 dt,P=factors(tab)
 E=obs(tab.mid.values)@rot.T
 mean=E[~tab.hold].mean(axis=0)
 # Stationary sky grid coverage includes edge losses. One random object per cell.
 y,x=np.mgrid[0:24,0:40]
 x=(x.ravel()+rng.uniform(.15,.85,x.size))*W/40
 y=(y.ravel()+rng.uniform(.15,.85,y.size))*H/24
 n=len(x); d=np.exp(rng.uniform(np.log(rlo),np.log(rhi),n))
 # One effective magnitude per source. Solar optical colours.
 sample=rng.permutation(n)
 mag=np.array([22.5,23.,23.5,24.,24.5,25.])[sample%6]
 group=sample//6%10
 ray=unit(*sky(x,y).T)@rot.T
 # position at mean emission epoch, exactly d AU barycentric
 dot=ray@mean
 X=mean+ray*(np.sqrt(d*d-mean@mean+dot**2)-dot)[:,None]
 V,inc,ecc,vr,vt=motion(X,rot,group,rng)
 s=pos(X,V,dt[:,None]*365.25)
 t=project(s-E[:,None,:])
 xx=(t[:,:,0]-cx)/scale+W/2
 yy=(t[:,:,1]-cy)/scale+H/2
 truth=np.stack([xx,yy,np.broadcast_to(mag,xx.shape)],axis=-1)
 pole=np.array([0,-np.sin(np.deg2rad(23.43929)),np.cos(np.deg2rad(23.43929))])
 h=np.cross(X,V)@rot
 inc=np.rad2deg(np.arccos(h@pole/np.linalg.norm(h,axis=1)))
 pd.DataFrame(dict(group=np.array(labels)[group],vr=vr,vt=vt,e=ecc,x=x,y=y,distance=d,inc=inc,r=mag,vx=V[:,0],vy=V[:,1],vz=V[:,2])).to_csv(path/'plants.csv',index=False)
 np.save(path/'truth.npy',truth)
 return truth
def recover(label,rlo=6000):
 path=Path(label)
 f=pd.read_csv(path/'plants.csv')
 q=pd.read_csv(path/f'peaks1_{rlo}.csv')
 t=np.load(path/'truth.npy')
 values=np.load(path/f'values1_{rlo}.npz')
 xx=values['xx'];yy=values['yy']
 f['found']=False;f['peak']=False;f['idx']=-1
 tree=cKDTree(np.c_[xx.mean(axis=1),yy.mean(axis=1)])
 for i in range(len(f)):
  for j in tree.query_ball_point(t[:,i,:2].mean(axis=0),6):
   ds=scale*np.hypot(xx[j]-t[:,i,0],yy[j]-t[:,i,1])
   if np.median(ds)<=1.2 and np.percentile(ds,90)<=2.:
    f.loc[i,'peak']=True;f.loc[i,'idx']=j
    if q.passed[j]:
     f.loc[i,'found']=True;break
 f.to_csv(path/'recovery.csv',index=False)
 print('Recovery',label)
 print(f.groupby('r').agg({'found':['sum','size'],'peak':'sum'}))
 print('in unmatched peaks',sum(q.passed)-f.found.sum())
 return f
def trial(label,seed,rlo=6000,rhi=100000):
 path=Path(label)
 if not (path/'cal.csv').exists():reduce(label,seeds(label,rlo,rhi,seed))
 if not (path/'stats.csv').exists():score(label)
 search(label,1,rlo=rlo,rhi=rhi)
 recover(label,rlo)
if __name__=='__main__':trial(sys.argv[1],int(sys.argv[2]),*map(int,sys.argv[3:]))
