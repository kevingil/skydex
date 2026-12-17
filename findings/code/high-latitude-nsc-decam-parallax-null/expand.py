from field import *
def more(north):
 t=pd.read_csv('north.csv' if north else 'exp2.csv')
 t=t[(t.glat.abs()>24)&(t.depth10sig>20.1)&(t.nmeas<(21000 if north else 115000))&(t.elat.abs()>(60.86 if north else 51))&(t.fwhm<1.65)]
 if not north:t=t[t.elat<0]
 t=t.reset_index(drop=True)
 p=unit(t.ra,t.dec);tree=cKDTree(p)
 prior=pd.concat([pd.read_csv('fields.csv'),pd.read_csv('northcam.csv')])
 centers=np.vstack([unit(prior.ra,prior.dec),unit([72,214.5],[-49,53.5])]);dist,_=cKDTree(centers).query(p)
 q=[]
 for i in np.flatnonzero(dist>np.deg2rad(1.705)):
  idx=tree.query_ball_point(p[i],np.deg2rad(.81))
  time=t.mjd.values[idx];n=len(np.unique(time.astype(int)))
  if n<(7 if north else 10) or np.ptp(time)<350:continue
  span=np.ptp(time);med=np.median(t.depth10sig.values[idx]);phase=np.abs(np.mean(np.exp(2j*np.pi*time/365.25)))
  rank=2*np.log(n)+.18*min(64,abs(t.elat[i]))+med-2*phase-.5*np.median(t.fwhm.values[idx])
  q.append((rank,i,len(idx),n,span,med))
 rows=[];used=[]
 for rank,i,num,n,span,dep in sorted(q,reverse=True):
  if used and np.min(np.linalg.norm(p[used]-p[i],axis=1))<np.deg2rad(1.71):continue
  used.append(i)
  rows.append([('N' if north else 'S')+str(301+len(rows)),round(t.ra[i],5),round(t.dec[i],5),.85,round(t.elat[i],3),round(t.glat[i],3),num,n,round(span),round(dep,2),round(rank,2)])
  if len(used)>=120:break
 return pd.DataFrame(rows,columns='name ra dec r elat glat num nights baseline depth score'.split())
if __name__=='__main__':
 n,s=more(True),more(False)
 print(len(n),len(s));print(n.head(2));print(s.head(3))
 pd.concat([n,s]).sort_index(kind='stable').to_csv('expand.csv',index=False)
