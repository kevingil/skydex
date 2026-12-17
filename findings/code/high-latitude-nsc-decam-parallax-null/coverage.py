"""Recompute exact distinct exposure count for selected NSC rows, including exposures crossing two cones."""
from inspectcat import *
from pathlib import Path
from functools import lru_cache
import inspectcat
import csv,sys
inspectcat.meta=lru_cache(maxsize=1)(inspectcat.meta)
from geometry import *
def measure():
 e=inspectcat.meta()
 for f in sorted(Path('run').glob('[NSD]*_rev_confirm.csv')):
  name=f.name.split('_')[0]
  d=Path('run/'+name+'_used.csv')
  if d.exists():continue
  b=clean(name)
  m=b.groupby('exp').size().rename('count')
  a=e.loc[m.index,['exposure','expnum','mjd','exptime','filter','ra','dec','depth10sig','fwhm']].copy()
  a['nsel']=m;a['mid']=a.mjd+a.exptime/172800.
  info=json.load(open(base/(name+'.json')))
  assert m.sum()==json.load(open('run/'+name+'_pos.json'))['nsel']
  a['field']=name
  a.to_csv(d,index=False)
def totals():
 d=pd.concat([pd.read_csv(f) for f in sorted(Path('run').glob('[NSD]*_used.csv'))])
 e=d.drop_duplicates('exposure').copy()
 e['nsel']=e.exposure.map(d.groupby('exposure').nsel.sum())
 e=e.drop(columns='field')
 Path('summary').mkdir(exist_ok=True)
 e.to_csv('summary/exposures.csv',index=False)
 g=d.groupby('field').agg(first=('mid','min'),last=('mid','max'),nexp=('exposure','size'),ndet=('nsel','sum'))
 g.to_csv('summary/epochs.csv')
 print(len(g),len(e),d.nsel.sum(),len(d),e.groupby(e.exposure.str[:3]).size().to_dict(),e.mid.min(),e.mid.max())
if __name__=='__main__':
 measure();totals()
