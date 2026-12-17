"""New multi-season pixel search. No stationary-catalogue veto or same-season reference."""
import stack as st,reduce as red
from reduce import *
from directions import labels,motion
from deepfetch import tile
from scipy.ndimage import maximum_filter
import requests,time
H,W,scale=1280,2560,.39
def setup(ccd):
 global root,rot
 root=Path('deep')/ccd
 _,ra,dec=tile(ccd)
 rot=axes(ra,dec)
 for module in [st,red]:
  module.rot=rot;module.scale=scale;module.H=H;module.W=W;module.cx=module.cy=0.
def frames(ccd):
 a=pd.read_csv('exp2.csv')
 ls=[x['name'].split()[1].split('-') for x in json.load(open('raw/mosaic.json'))['polys']]
 d=pd.DataFrame(ls,columns=['expnum','ccd','band']);d.expnum=d.expnum.astype(int)
 t=d[(d.ccd==ccd)&(d.band=='i')].merge(a)
 t['night']=np.floor(t.mjd).astype(int)
 t['score']=t.depth10sig-1.4*t.fwhm
 raw=pd.read_csv(root/'frames.csv')
 log=[]
 for nt,n in [(57388,3),(57408,3),(57450,3),(57794,3),(57796,3),(57822,2),(57825,2)]:
  sub=t[(t.night==nt)&(t.fwhm<1.48)]
  if nt in [57794,57796]:sub=sub[sub.expnum.isin(raw.expnum)]
  for row in sub.sort_values('score',ascending=False).itertuples():
   if sum(e['night']==nt for e in log)>=n:break
   fn=root/f'{row.expnum}.fits.gz'
   link=f'https://www.legacysurvey.org/viewer/image-data/ls-dr10-south/decam-{row.expnum}-{ccd}'
   if not fn.exists():
    for j in range(2):
     try:
      r=requests.get(link,timeout=100);r.raise_for_status()
      assert r.content[:2]==b'\x1f\x8b'
      fn.write_bytes(r.content);time.sleep(3);break
     except Exception as e:print(e,flush=True);time.sleep(12)
   if not fn.exists():continue
   with fits.open(fn) as f:
    h=f[0].header
    assert h['EXPNUM']==row.expnum and abs(h['MJD-OBS']-row.mjd)<1/86400 and h['FILTER'][0]=='i'
    log.append(dict(expnum=row.expnum,ccd=ccd,band='i',utc=h['DATE-OBS'],exptime=h['EXPTIME'],mid=h['MJD-OBS']+h['EXPTIME']/172800.,night=nt,hold=nt in (57822,57825),seeing=row.fwhm,file=fn.name,url=link,sha256=sha256(fn.read_bytes()).hexdigest(),program=h['PROPID'],observer=h.get('OBSERVER')))
   print('slow',ccd,row.expnum,flush=True)
 tab=pd.DataFrame(log)
 assert len(tab)==19 and tab.hold.sum()==4
 tab.to_csv(root/'epochs.csv',index=False)
 return tab
def bank(rlo=6000,rhi=100000):
 # adaptive inverse-distance spacing, velocity disc in angular units
 from math import ceil
 dt,P=st.factors(pd.read_csv(root/'epochs.csv'))
 last=S/rlo;first=S/rhi
 pars=[first]
 while pars[-1]<last:pars.append(min(last,pars[-1]+min(.52,.14*pars[-1])))
 result=[];seen=set()
 step=.68
 for p in pars:
  radius=365.25*np.sqrt(2*MU*p/S)*p
  n=int(ceil(radius/step))
  velocities=[[0.,0.]]
  if radius*np.max(abs(dt))>.16:
   for j in range(1,n+1):
    r=radius*j/n*.999
    m=max(6,2*int(ceil(np.pi*r/step)))
    velocities.extend([[r*np.cos(th),r*np.sin(th)] for th in np.arange(m)*2*np.pi/m])
  for vx,vy in velocities:
   key=np.rint((p*P+dt[:,None]*[vx,vy])/scale).astype('i4').tobytes()
   if key in seen:continue
   seen.add(key);result.append([p,vx,vy])
 return np.array(result)
def plantset(out,tab):
 rng=np.random.default_rng(89419)
 n=600
 order=rng.permutation(n);group=order%10
 d=np.exp(rng.uniform(np.log(6000),np.log(100000),n));d[:100]=100000
 x=rng.uniform(0,W,n);y=rng.uniform(0,H,n)
 mag=np.array([22,23,23.5,24,24.5])[order//10%5]
 dt,P=st.factors(tab)
 E=obs(tab.mid.values)@rot.T;origin=E[:15].mean(0)
 ray=unit(*red.sky(x,y).T)@rot.T;dot=ray@origin
 X=origin+ray*(np.sqrt(d*d-origin@origin+dot**2)-dot)[:,None]
 V,inc,ecc,vr,vt=motion(X,rot,group,rng)
 tags=np.array(labels,dtype=object)[group]
 V[:100]=0.;tags[:100]='pure_parallax';inc[:100]=np.nan;vr[:100]=0;vt[:100]=0;ecc[:100]=1.
 p=project(pos(X,V,dt[:,None]*365.25)-E[:,None,:])
 truth=np.stack([p[:,:,0]/scale+W/2,p[:,:,1]/scale+H/2,np.broadcast_to(mag,p.shape[:2])],axis=-1)
 pd.DataFrame(dict(group=tags,x=x,y=y,distance=d,r=mag,inc=inc,e=ecc,vr=vr,vt=vt,vx=V[:,0],vy=V[:,1],vz=V[:,2])).to_csv(out/'plants.csv',index=False)
 np.save(out/'truth.npy',truth)
 return truth
def maps(out,tab,inject):
 out.mkdir(exist_ok=True)
 if inject:
  truth=plantset(out,tab);original=pd.read_csv(root/'slow/stats.csv')
 ref=pd.read_csv(root/'refs.csv');ref['mag_auto_i']=ref.imag;ref['spread_model_r']=np.where(ref.class_star>.75,0.,1.)
 a=[];rec=[]
 for i,row in enumerate(tab.itertuples()):
  with fitsio.FITS(str(root/row.file)) as f:
   im=f[1].read().astype('f4');wcs=WCS(fits.Header.fromstring(str(f[1].read_header()),sep='\n'))
  if inject:
   c=original.iloc[i];t=truth[i]
   x,y=pixels(t[:,0],t[:,1],(wcs,c.dx,c.dy))
   plant(im,x,y,c.f24*10**(.4*(24-t[:,2])),row.seeing/.263)
  c=calibrate(im,wcs,ref,row);rec.append(c)
  v=reproject(im,wcs,c)
  np.save(out/f'{i}.npy',v.astype('f4'))
  a.append(gaussian_filter(v,np.sqrt(1.78**2-row.seeing**2)/(2.355*scale)))
 a=np.stack(a)
 dt,P=st.factors(tab)
 values=np.zeros_like(a,dtype='i2')
 # Construct reference far away in Earth's projected position, even when
 # observations are several years apart at the same annual phase.
 for i in range(len(tab)):
  sep=np.linalg.norm(P[:15]-P[i],axis=1)
  js=np.argsort(-sep)[:5]
  with warnings.catch_warnings():
   warnings.simplefilter('ignore')
   refim=np.nanmedian(a[js],axis=0)
  v=a[i]-refim
  use=np.isfinite(v)&(np.isfinite(a[js]).sum(0)>=2)&(maximum_filter(np.nan_to_num(refim),size=5)<.4)
  bg,sig=stats(v[use]);rec[i].update(noise_map=sig,usable=use.mean(),ref_phase_min=sep[js].min(),refs=' '.join(map(str,js)))
  values[i][use]=2048+np.rint(12*np.clip((v[use]-bg)/sig,-5.5,5.5)).astype('i2')
 pd.concat([tab,pd.DataFrame(rec)],axis=1).to_csv(out/'stats.csv',index=False)
 np.save(out/'maps.npy',values)
def run(ccd):
 setup(ccd)
 tab=frames(ccd) if not (root/'epochs.csv').exists() else pd.read_csv(root/'epochs.csv')
 st.templates=bank
 np.savetxt(root/'parallax.csv',bank(),delimiter=',',header='parallax,vx,vy',comments='')
 for inject in ([False,True] if ccd=='S14' else [False]):
  out=root/('slowinj' if inject else 'slow')
  if not (out/'stats.csv').exists():maps(out,tab,inject)
  for sign in ([1] if inject else [1,-1]):
   if not (out/f'peaks{sign}_6000.csv').exists():st.search(out,sign)
  if inject:
   from imagecheck import assess
   assess(str(out),True)
if __name__=='__main__':run(sys.argv[1])
