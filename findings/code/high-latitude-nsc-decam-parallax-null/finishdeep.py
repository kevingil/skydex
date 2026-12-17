from imagecheck import *
from deepfetch import tile
from geometry import *
import json
def stamps(label,ra,dec,scale):
 path=Path(label)
 stats=pd.read_csv(path/'stats.csv')
 c=np.load(path/'maps.npy',mmap_mode='r')
 h,w=c.shape[1:]
 far=label=='real'
 dx,dy=(-80.,-30.) if far else (0.,0.)
 rows=[]
 for f in sorted(path.glob('peaks*.csv')):
  key=f.stem[5:]
  a=pd.read_csv(f)
  if not len(a):continue
  zz=np.load(path/('values'+key+'.npz'))
  study=a.sort_values(['passed','test_score','score'],ascending=False)
  for j in study.index:
   row=a.iloc[j];stamp=j in study.index[:2] or row.passed
   v=[]
   for i,s in enumerate(stats.itertuples()):
    x=zz['xx'][j,i];y=zz['yy'][j,i]
    ang=radec(np.array([(x-w/2)*scale+dx,(y-h/2)*scale+dy,S])@axes(ra,dec))
    fn=f'{key}_{j}.npz' if stamp else ''
    rows.append([key,j,bool(row.passed),fn,s.expnum,s.utc,s.mid,s.band,x,y,*ang,zz['used'][j,i],zz['z'][j,i],s.hold])
    if stamp:
     sub=np.full((41,41),np.nan,'f4')
     if 20<=y<h-20 and 20<=x<w-20:
      sub[:]=np.load(path/f'{i}.npy',mmap_mode='r')[y-20:y+21,x-20:x+21]
     v.append(sub)
   if stamp:np.savez_compressed(path/fn,images=v)
 pd.DataFrame(rows,columns='search peak passed stamps expnum utc mid band x y ra dec used score held'.split()).to_csv(path/'tracks.csv',index=False)
def finish(ccd,prune=False):
 folder=Path('deep')/ccd
 sky=folder/'sky';inj=folder/'inj'
 _,ra,dec=tile(ccd)
 f=assess(str(inj),False) if (inj/'plants.csv').exists() else None
 stamps(str(sky),ra,dec,.39)
 counts=[int(pd.read_csv(p).passed.sum()) for p in sorted(sky.glob('peaks*.csv'))]
 assert len(counts)==6 and (f is None or len(f)==1200)
 if (folder/'slow').exists():
  stamps(str(folder/'slow'),ra,dec,.39)
  slow=[int(pd.read_csv(p).passed.sum()) for p in sorted((folder/'slow').glob('peaks*.csv'))]
  assert len(slow)==2
  from direct import direct
  ap=direct(ccd)
  counts+=slow
 print(ccd,counts,flush=True)
 (folder/'done.json').write_text(json.dumps(dict(ra=ra,dec=dec,pass_counts=counts,nrecovered=(int(f.passed.sum()) if f is not None else None))))
 if prune and not any(counts[:6]) and (len(counts)==6 or not ap.passed.any()):
  # Reclaim only the bulky reproducible cache generated for this run.
  for fn in folder.glob('[0-9]*.fits.gz'):fn.unlink()
  for sub in [sky,inj,folder/'slow',folder/'slowinj']:
   for pat in ['[0-9]*.npy','maps.npy','part*.npz']:
    for fn in sub.glob(pat):fn.unlink()
if __name__=='__main__':
 if sys.argv[1]=='pilots':
  stamps('real',72,-49,.4)
  stamps('close',99.85,-51.035,.45)
 else:finish(sys.argv[1],len(sys.argv)>2 and sys.argv[2]=='prune')
