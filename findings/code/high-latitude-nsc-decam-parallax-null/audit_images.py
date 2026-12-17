from imagecheck import *
def verify(root,lo,hi,scale):
 path=Path(root)
 f=pd.read_csv(path/'efficiency.csv');f=f[f.distance.between(lo,hi)]
 truth=np.load(path/'truth.npy')[:,f.index,:2]
 q=pd.read_csv(path/f'peaks1_{lo}.csv')
 v=np.load(path/f'values1_{lo}.npz')
 a=np.stack([v['xx'][q.passed],v['yy'][q.passed]],axis=-1)
 # Multiple shifted maxima can belong to one source. Match the whole path.
 tree=cKDTree(a.mean(axis=1))
 def match(u):
  matches=set();n=0
  for i,js in enumerate(tree.query_ball_point(u.mean(axis=0),6)):
   if not js:continue
   d=scale*np.linalg.norm(a[js]-u[:,i],axis=-1)
   passed=(np.median(d,axis=1)<=1.2)&(np.percentile(d,90,axis=1)<=2.)
   if np.any(passed):
    n+=1;matches.update(np.array(js)[passed].tolist())
  return n,len(matches)
 n,m=match(truth)
 assert n==int(f.passed.sum())
 # Null position matching using large constant displacements of planted paths.
 neg=[match(truth+offset)[0] for offset in [(73,49),(-114,50),(66,-134),(-57,-84)]]
 nearest=cKDTree(truth.mean(axis=0)).query(a.mean(axis=1))[0]*scale
 return dict(run=str(path),lo=lo,hi=hi,planted=len(f),passed_peaks=len(a),unique_plants=n,matching_peaks=m,unassigned=len(a)-m,within5arcsec=int((nearest<5).sum()),shifted_controls=sum(neg),shifted_trials=4*len(f))
def audit(roots):
 rows=[]
 for root in roots:
  far=root.startswith('fake') or root.endswith('slowinj')
  scale=.4 if root.startswith("fake") else (.45 if root.startswith('planted') else .39)
  for lo,hi in [(6000,100000)] if far else [(100,500),(500,1000),(1000,6000)]:
   rows.append(verify(root,lo,hi,scale))
 return pd.DataFrame(rows)
if __name__=='__main__':
 a=audit(sys.argv[1:])
 print(a.to_string(index=False));a.to_csv('run/image_audit.csv',index=False)
