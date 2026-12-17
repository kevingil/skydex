from reduce import *
from scipy.ndimage import maximum_filter,minimum_filter
def score(label):
 d=Path(label)
 tab=pd.read_csv(d/'cal.csv')
 sigs=np.zeros(len(tab));areas=np.zeros(len(tab))
 maps=np.zeros((len(tab),H,W),np.int16)
 for band in 'gri':
  ii=tab.index[tab.band==band]
  a=[]
  for i in ii:
   v=np.load(d/f'{i}.npy')
   # Smooth to the same effective FWHM, including an extra matched filter
   sig=(1.92**2-tab.seeing[i]**2)**.5/(2.355*scale)
   a.append(gaussian_filter(v,sig))
  a=np.stack(a)
  refs=a[~tab.hold.values[ii]]
  with warnings.catch_warnings():
   warnings.simplefilter('ignore')
   template=np.nanmedian(refs,axis=0)
  n=np.isfinite(refs).sum(axis=0)
  # mask bright sources and edges with poor template coverage
  bad=(maximum_filter(np.nan_to_num(template,nan=0.),size=9)>.22)|(n<2)
  for j,i in enumerate(ii):
   z=a[j]-template
   use=(~bad)&np.isfinite(z)&(z!=0)
   if not tab.hold[i]:
    # leave out the target exposure to avoid zeros in odd-numbered medians
    with warnings.catch_warnings():
     warnings.simplefilter('ignore')
     z=a[j]-np.nanmedian(a[(ii!=i)&(~tab.hold.values[ii])],axis=0)
    use=(~bad)&(n>=3)&np.isfinite(z)
   bg,sig=stats(z[use])
   sigs[i]=sig;areas[i]=use.mean()
   maps[i][use]=2048+np.rint(12*np.clip((z[use]-bg)/sig,-5.5,5.5)).astype('i2')
   print(i,band,round(areas[i],3),round(sig,4),round(np.mean((z[use]-bg)>sig*4),5),flush=True)
 tab['score_noise']=sigs;tab['usable']=areas
 tab.to_csv(d/'stats.csv',index=False)
 np.save(d/'maps.npy',maps)
if __name__=='__main__':score(sys.argv[1])
