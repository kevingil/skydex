import extend
from extend import *
from constrained import bound_fit
extend.fit=bound_fit
def select(b,x,E,rows,rmin=100,quick=False):
 rec=[]
 for k,row in enumerate(rows):
  i=row[:4].astype(int)
  r=bound_fit(b.mid.values[i],x[i],E[i],*row[4:])
  if rmin<=r[0]<=1.e5 and r[2]<1 and r[3]<=.4 and r[4]>=.8 and r[-1]>0:
   rec.append([k,*i,*r])
   if quick and len(rec)>=3:break
 return pd.DataFrame(rec,columns='index a b c d au sdAu vesc rms linear X Y Z vx vy vz par'.split()).set_index('index')
def process(name):
 info=json.loads((base/(name+'.json')).read_text())
 b,x,E=prep(name,clean(name),info)
 rmin=85 if name=='Eris' else 100
 for sign,sgn in [('pos',1),('rev',-1)]:
  key='run/'+name+'_'+sign
  rows=np.fromfile(key+'.dat').reshape(-1,6)
  f=select(b,x,E*sgn,rows,rmin)
  f.to_csv(key+'_orbit.csv')
  v=vet(b,x,E*sgn,f,rmin)
  if len(v):
   use=np.unique(np.array((' '.join(v.rows)).split(),int))
   b.iloc[use].to_csv(key+'_added.csv')
   print(key,len(f),len(v),v.valid.sum(),v.n.max(),flush=True)
  v.to_csv(key+'_confirm.csv',index=False)
if __name__=='__main__':
 for file in sorted(Path('run').glob('*_rev.json')):
  name=file.name.split('_')[0]
  if Path('run/'+name+'_rev_confirm.csv').exists():continue
  try:process(name)
  except Exception:traceback.print_exc()
