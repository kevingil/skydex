"""Tables used in the report. Rebuild from paired controls and image peak files."""
import json,sys,hashlib,platform,os
from pathlib import Path
import numpy as np,pandas as pd
from geometry import *
from imagecheck import summarize
from audit_images import audit
from scipy.spatial.distance import pdist,squareform
from angles import report
from deepfetch import tile
from astropy.time import Time
out=Path('summary')
out.mkdir(exist_ok=True)
bounds=[100,500,1000,6000,100000]
def classify(d):
 return np.clip(np.searchsorted(bounds,d,side='right')-1,0,3)
def catalog():
 rows=[]
 parts=[]
 for file in sorted(Path('run').glob('[SND]*_rev_confirm.csv')):
  name=file.name.split('_')[0]
  row=dict(field=name)
  for sign in ('pos','rev'):
   key='run/'+name+'_'+sign
   info=json.load(open(key+'.json'))
   if sign=='pos':
    for k in ('ra','dec','r','n','nsel','nights','sha256'):row[k]=info[k]
    v=unit([info['ra']],[info['dec']])[0]
    row['beta']=np.rad2deg(np.arcsin(v@np.array([0.,-np.sin(np.deg2rad(23.43929)),np.cos(np.deg2rad(23.43929))])))
    row['cap_deg2']=2*np.pi*(1-np.cos(np.radians(row['r'])))*(180/np.pi)**2
   else:assert all(row[k]==info[k] for k in ('ra','dec','n','nsel','nights','sha256'))
   for k in ['pairs','triples','quads']:row[sign+'_'+k]=info[k]
   a=pd.read_csv(key+'_orbit.csv');v=pd.read_csv(key+'_confirm.csv')
   row[sign+'_bound']=len(a);row[sign+'_extra']=len(v)
   g=v[v.valid==True]
   row[sign+'_five_plus']=len(g);row[sign+'_six_plus']=int(sum(g.n>=6))
   for i,lo in enumerate(bounds[:-1]):
    s=classify(a.au.values)==i
    row[f'{sign}_{lo}']=int(s.sum())
   for q in g.itertuples():
    parts.append(dict(field=name,sign=sign,**q._asdict()))
  rows.append(row)
 a=pd.DataFrame(rows)
 a.to_csv(out/'fields.csv',index=False)
 pd.DataFrame(parts,columns=['field','sign','seed','rows','n','maxoffset','au','sdAu','vesc','rms','linear','X','Y','Z','vx','vy','vz','par']).to_csv(out/'extensions.csv',index=False)
 D=2*np.degrees(np.arcsin(.5*squareform(pdist(unit(a.ra,a.dec)))))
 R=a.r.values
 assert np.min(D-R[None,:]-R[:,None]+1000*np.eye(len(R)))>0
 assert (a.beta.abs()>45).all()
 counts=a.groupby(a.field.str[0])[['n','nsel','cap_deg2']+[k for k in a.columns if k.startswith(('pos_','rev_'))]].sum()
 counts.insert(0,'fields',a.groupby(a.field.str[0]).size())
 counts.to_csv(out/'catalog.csv')
 return counts
def images():
 p=[('real','fake',72.,-49.,.4,2304,1344),('close','planted',99.85,-51.035,.45,1920,1024)]
 for file in sorted(Path('deep').glob('*/done.json')):
  a=json.loads(file.read_text())
  p.append((str(file.parent/'sky'),str(file.parent/'inj'),a['ra'],a['dec'],.39,2560,1280))
  if (file.parent/'slow').exists():p.append((str(file.parent/'slow'),str(file.parent/'slowinj'),a['ra'],a['dec'],.39,2560,1280))
 intervals=[];frames=[];sources=[]
 for sky,inj,ra,dec,scale,w,h in p:
  child=Path(sky)
  s=pd.read_csv(child/'stats.csv')
  s['grid']=sky;s['ra0']=ra;s['dec0']=dec;s['scale']=scale;s['w']=w;s['h']=h
  s['xc']=-80 if sky=='real' else 0;s['yc']=-30 if sky=='real' else 0
  frames.append(s)
  f=pd.DataFrame(columns=['band','passed'])
  if (Path(inj)/'efficiency.csv').exists():
   f=pd.read_csv(Path(inj)/'efficiency.csv')
   f['program']='long' if sky=='real' else ('week' if sky=='close' else ('slow' if sky.endswith('/slow') else 'deep'))
   f['area']=w*h*(scale/3600.)**2
   sources.append(f)
  for i,lo in enumerate(bounds[:-1]):
   if (lo==6000)!=(sky=='real' or sky.endswith('/slow')):continue
   a=f[f.band==lo]
   entry=dict(grid=sky,ra=ra,dec=dec,lo=lo,hi=bounds[i+1],nominal_deg2=w*h*(scale/3600.)**2,frames=len(s),nights=s.night.nunique(),discovery=int(sum(~s.hold)),held=int(sum(s.hold)),span=s.mid.max()-s.mid.min(),injected=len(a),recovered=int(a.passed.sum()))
   for sign,sg in [('pos','1'),('rev','-1')]:
    b=pd.read_csv(child/('peaks'+sg+'_'+str(lo)+'.csv'))
    entry[sign+'_peaks']=len(b);entry[sign+'_passed']=int(b.passed.sum())
   intervals.append(entry)
 t=pd.DataFrame(intervals);t.to_csv(out/'grids.csv',index=False)
 fm=pd.concat(frames,ignore_index=True);fm.to_csv(out/'frames.csv',index=False)
 z=t.groupby(['lo','hi'])[['nominal_deg2','injected','recovered','pos_peaks','pos_passed','rev_peaks','rev_passed']].sum()
 z.to_csv(out/'pixels.csv')
 v=pd.concat(sources,ignore_index=True);v.to_csv(out/'plants.csv',index=False)
 for keys,nam in [(['band','r'],'by_magnitude'),(['program','band','r'],'by_program'),(['band','group'],'directions'),(['program','band','group'],'direction_by_program'),(['band','r','group'],'by_angle_and_mag')]:
  res=summarize(v,keys).drop(columns='covered')
  res.to_csv(out/(nam+'.csv'),index=False)
 # Area-weighted sum only where a magnitude was injected on the whole sub-search.
 ea=[]
 for lo,sub in v.groupby('band'):
  for m,mag in sub.groupby('r'):
   frac=mag.groupby('run').passed.mean();area=mag.groupby('run').area.first()
   ea.append([lo,m,mag.run.nunique(),area.sum(),float(frac@area),float((frac@area)/area.sum())])
 pd.DataFrame(ea,columns='band r grids sampled_deg2 recovered_deg2 weighted_fraction'.split()).to_csv(out/'weighted.csv',index=False)
 audit([x[1] for x in p if (Path(x[1])/'efficiency.csv').exists()]).to_csv(out/'aliases.csv',index=False)
 return z
def controls():
 d=pd.read_csv('eris_hits.csv');p=pd.read_csv('erispix/controls.csv')
 rows=[]
 for sign in ['pos','rev']:
  key='run/Eris_'+sign
  g=pd.read_csv(key+'_confirm.csv');a=pd.read_csv(key+'_orbit.csv')
  j=a[['a','b','c','d']].isin(d.iloc[:,0].tolist()).all(axis=1)
  rows.append(dict(sign=sign,n_hits=len(d),min_sep=d.offset.min(),max_sep=d.offset.max(),median_sep=d.offset.median(),quad=len(a),eris_quads=int(j.sum()),six=int(((g.n>=6)&(g.valid==True)).sum()),max_n=int(max(g.n.tolist()+[0])),n_ccd=len(p),ccd_max=p.offset_arcsec.max()))
 pd.DataFrame(rows).to_csv(out/'eris.csv',index=False)
def main():
 a=catalog();z=images();controls()
 from geoarea import measure
 measure()
 import anomaly
 anomaly.report()
 import coverage
 coverage.measure();coverage.totals()
 for grp in [['band','north','r'],['band','group'],['band','group','r'],['band','north'],['group']]:
  report(grp).to_csv(out/('model_'+'_'.join(grp)+'.csv'),index=False)
 print(a[['fields','n','nsel','cap_deg2','pos_bound','rev_bound','pos_five_plus','rev_five_plus','pos_six_plus','rev_six_plus']].round(3).to_string())
 print(z.round(5).to_string())
if __name__=='__main__':main()
