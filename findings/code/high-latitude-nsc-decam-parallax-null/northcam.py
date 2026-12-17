from field import *
a=pd.read_csv('exp2.csv')
a=a[(a.elat>45.9)&(a.glat.abs()>26)&(a.depth10sig>20.7)&(a.nmeas<130000)].reset_index(drop=True)
p=unit(a.ra,a.dec);tree=cKDTree(p)
rows=[]
for i in range(len(a)):
 j=tree.query_ball_point(p[i],np.radians(.85))
 t=a.mjd.values[j];n=len(np.unique(t.astype(int)))
 if n<6 or np.ptp(t)<365:continue
 phase=abs(np.mean(np.exp(2j*np.pi*t/365.25)))
 score=n-2*phase+np.median(a.depth10sig.values[j])+.25*a.elat[i]
 rows.append((score,i,len(j),n,np.ptp(t),np.median(a.depth10sig.values[j])))
out=[];used=[]
for s,i,num,n,span,depth in sorted(rows,reverse=True):
 if used and np.min(np.linalg.norm(p[used]-p[i],axis=1))<np.deg2rad(1.71):continue
 used.append(i)
 out.append(['D'+str(len(used)).zfill(3),round(a.ra[i],5),round(a.dec[i],5),.85,round(a.elat[i],3),round(a.glat[i],3),num,n,round(span),round(depth,2),round(s,3)])
d=pd.DataFrame(out,columns='name ra dec r elat glat num nights baseline depth score'.split())
print(len(d));print(d.head().to_string(index=False))
d.to_csv('northcam.csv',index=False)
