from tmeta import *
import matplotlib.pyplot as plt
from astropy.io import fits
from scipy.ndimage import gaussian_filter,map_coordinates
from scipy.stats import median_abs_deviation
from matplotlib.colors import AsinhNorm
import warnings
s=.262;xx,yy=np.meshgrid(np.arange(-50,51),np.arange(-50,51))
def norm(v):
 d=np.hypot(xx,yy)
 a=v[(d>17)&(d<35)]
 return (v-np.nanmedian(a))/median_abs_deviation(a,scale='normal',nan_policy='omit')
def at(v,x=50,y=50):
 return map_coordinates(v,np.array([[y],[x]],float),order=1)[0]
def mf(v,F):
 a=gaussian_filter(v,F/2.355/s,mode='nearest',truncate=3)
 ann=gaussian_filter(v,2.5*F/2.355/s,mode='nearest',truncate=3)
 return (a-ann)*4*np.pi*(F/2.355/s)**2/(1-2/(1+2.5**2))
def process(tag,seed,locations=None):
 files=sorted(p.glob(tag+'_*.fits'))
 files=sorted(files,key=lambda f: int(f.name.split('_')[1])!=seed)
 if not files or seed!=int(files[0].name.split('_')[1]):return
 h=[fits.getheader(f) for f in files];F=max(1.38,max(v['SEEING'] for v in h)+.04)
 sources=[];desc=[];stamps=[]
 x,y=(50,50)
 if locations is not None and len(locations):
  dx=(locations.ra-h[0]['RA0'])*np.cos(np.radians(h[0]['DEC0']))*3600
  dy=(locations.dec-h[0]['DEC0'])*3600
  j=np.argmin(np.hypot(dx,dy).values)
  if np.hypot(dx[j],dy[j])<1.1:x=50-dx[j]/s;y=50+dy[j]/s
 for f,r in zip(files,h):
  v=fits.getdata(f).astype('f8');v-=np.nanmedian(v)
  v=gaussian_filter(v,np.sqrt(F**2-r['SEEING']**2)/2.355/s,truncate=3)
  a=mf(v,F);good=np.hypot(xx,yy)
  noise=median_abs_deviation(a[(good>17)&(good<35)],scale='normal',nan_policy='omit')
  desc.append(dict(tag=tag,expnum=r['EXPNUM'],mid=r['MJD-OBS']+r['EXPTIME']/172800,utc_start=r['DATE-OBS'],band=r['BAND'],ccd=r['CCD'],program=r['PROPID'],seeing=r['SEEING'],common=F,flux24=at(a),err24=noise,sn=at(norm(a)),des_sn=at(norm(a),x,y),url=r['URL'],sha256=r['SHA256']))
  sources.append(v);stamps.append(a)
 m=np.array(sources);on=m[0];w=np.array([d['err24'] for d in desc])**-2
 if len(files)<2:return
 ref=np.average(m[1:],axis=0,weights=w[1:])
 diff=on-ref
 maps=[mf(q,F) for q in (on,ref,diff)]
 z=[norm(q) for q in maps]
 ann=(np.hypot(xx,yy)>17)&(np.hypot(xx,yy)<35)
 lim=np.hypot(xx,yy)*s<1.4
 best=np.nanargmax(np.where(lim,z[1],-np.inf))
 k,l=np.unravel_index(best,z[1].shape)
 res=dict(tag=tag,n_ref=len(files)-1,des_x=x,des_y=y,on=at(z[0]),other=at(z[1]),excess=at(z[2]),other_at_des=at(z[1],x,y),ref_peak=at(z[1],l,k),ref_peak_offset=s*np.hypot(l-50,k-50),ref_peak_to_des=s*np.hypot(l-x,k-y),max_excess=np.nanmax(z[2][lim]),flux24=at(maps[2]),err24=median_abs_deviation(maps[2][ann],scale='normal',nan_policy='omit'))
 fits.writeto(p/(tag+'-comparison.fits'),np.stack([on,ref,diff,*z]).astype('f4'),overwrite=True)
 return res,desc
def make(targets):
 a=[];frames=[]
 det=pd.read_csv('checks/S011_exception13/des.csv')
 for tag,num in targets:
  result=process(tag,num,det)
  if result is not None:a.append(result[0]);frames.extend(result[1])
 q=pd.DataFrame(a)
 q.to_csv(p/'photometry.csv',index=False);pd.DataFrame(frames).to_csv(p/'manifest.csv',index=False)
 print(q[['tag','n_ref','on','other','excess','other_at_des','ref_peak','ref_peak_offset','ref_peak_to_des','max_excess']].round(2).to_string(index=False))
def graphic():
 fig,axs=plt.subplots(5,4,figsize=(8.2,10.4),facecolor='white')
 fig.subplots_adjust(left=.19,right=.985,bottom=.055,top=.89,hspace=.09,wspace=.07)
 fig.text(.045,.961,'Five positions, tested against separate nights',fontsize=17,weight='bold',color='#12263a')
 fig.text(.045,.932,'DECam  /  North up, east left  /  12.8 arcsec across each panel',fontsize=10,color='#405569')
 q=pd.read_csv(p/'photometry.csv')
 for i,r in enumerate(b.itertuples()):
  row=q[q.tag=='L'+str(i)].iloc[0]
  m=fits.getdata(p/f'L{i}-comparison.fits')
  label=Time(r.mid,format='mjd').isot[:10]
  v=fits.getdata(next(p.glob(f'L{i}_{r.expnum}_*.fits')))
  for j,img in enumerate([v,*m[:3]]):
   ax=axs[i,j]
   sv=np.nanmedian(abs(img-np.nanmedian(img)))*1.4826
   ax.imshow(img,cmap='gray',vmin=-2.7*sv,vmax=5.5*sv,origin='lower',interpolation='nearest')
   ax.set(xlim=(26,74),ylim=(26,74),xticks=[],yticks=[])
   ax.plot([40,45,55,60],[50]*4,'-',lw=0)
   for u in [-1,1]:ax.plot([50+u*5,50+u*9],[50,50],lw=1.25,c='#ffb864')
   if j==0:ax.set_ylabel(f'{i+1}   {label}\n{r.band}   {r.expnum}',rotation=0,ha='right',va='center',labelpad=10,fontsize=9.1,color='#12263a')
   if i==0:ax.set_title(['Detection night','PSF matched','Other nights','Difference'][j],fontsize=10.5,color='#12263a')
   if j==3:ax.text(.06,.08,f'{row.excess:+.1f} σ',transform=ax.transAxes,c='white',size=9,bbox=dict(facecolor='black',alpha=.6,edgecolor='none',pad=2))
 fig.text(.05,.02,'Ticks mark NSC positions. Each panel uses its own noise scale. Difference scores use the local sky scatter.',fontsize=8.5,color='#405569')
 fig.savefig(p/'positions.png',dpi=145);plt.close()
if __name__=='__main__':
 a=pd.read_csv(p/'predictions.csv')
 make([('L'+str(i),int(r.expnum)) for i,r in b.iterrows()]+[('P'+str(i),int(a.expnum[i])) for i in range(13)])
 graphic()
