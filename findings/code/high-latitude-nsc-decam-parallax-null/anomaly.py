"""Post-hoc audit for transverse motion above escape in the already seeded links.
No interstellar claim. A nearest unconstrained fit is sensitive to measurement error."""
from search import *
from scipy.spatial import cKDTree
import csv
def collect():
 for file in sorted(Path('run').glob('[SND]*_rev_confirm.csv')):
  name=file.name.split('_')[0]
  out=Path('run/'+name+'_excess.csv')
  if out.exists():continue
  rows=[]
  for sign in ['pos','rev']:
   key='run/'+name+'_'+sign
   for r in csv.DictReader(open(key+'.csv')):
    if not(100<=float(r['au'])<=100000 and float(r['rms'])<=.4 and float(r['linear'])>=.8 and float(r['par'])>0 and float(r['vesc'])>1):continue
    X=np.array([float(r[z]) for z in ['X','Y','Z']]);V=np.array([float(r[z]) for z in ['vx','vy','vz']])
    ratio=np.linalg.norm(np.cross(X,V))/np.sqrt(2*MU*np.linalg.norm(X))
    if ratio<=1:continue
    rows.append(dict(field=name,sign=sign,vt_escape=ratio,**r))
  tab=pd.DataFrame(rows,columns='field sign vt_escape a b c d au sdAu vesc rms linear X Y Z vx vy vz par'.split())
  if len(tab):
   info=json.loads((base/(name+'.json')).read_text())
   b,x,E=prep(name,clean(name),info)
   times=b.mid.values
   ts,first,inv=np.unique(times,return_index=True,return_inverse=True)
   tree=cKDTree(x)
   for j,r in enumerate(rows):
    state=np.array([float(r[z]) for z in ['X','Y','Z']]);v=np.array([float(r[z]) for z in ['vx','vy','vz']])
    sub=np.array([int(r[q]) for q in 'abcd'])
    e=E*(1 if r['sign']=='pos' else -1)
    pred=project(pos(state,v,ts-times[sub[0]])-e[first])
    other=[m for k,indices in enumerate(tree.query_ball_point(pred,1.25)) for m in indices if inv[m]==k and np.min(abs(times[sub]-times[m]))>=1.]
    tab.loc[j,'extra_nights']=len(set(int(times[m]) for m in other))
    tab.loc[j,'extra_rows']=' '.join(map(str,other))
    tab.loc[j,'ids']=' '.join(b.id.values[sub])
    if other:
     b.iloc[list(sub)+other].to_csv(f'run/{name}_exception{j}.csv')
  tab.to_csv(out,index=False)
def report():
 collect()
 f=[pd.read_csv(p) for p in sorted(Path('run').glob('[SND]*_excess.csv')) if p.stat().st_size>150]
 if not f:print('no high transverse velocity links');return
 a=pd.concat(f,ignore_index=True);a.to_csv('run/exploratory.csv',index=False)
 print(a.groupby('sign').agg({'vt_escape':['count','max','median'],'extra_nights':['max','sum']}).round(4))
if __name__=='__main__':report()
