from catalog import *
from scipy.spatial import cKDTree
def clean(name,verbose=False):
 d=pd.read_pickle(base/(name+'.pkl.gz'))
 d=d.copy()
 d['band']=np.array(list('griz'))[np.argmin(d[['gmag','rmag','imag','zmag']].values,axis=1)]
 d['mag']=d[['gmag','rmag','imag','zmag']].min(axis=1);d['err']=d[['gerr','rerr','ierr','zerr']].min(axis=1)
 e=meta();ex=e.mjd.values
 v,idx=cKDTree(ex[:,None]).query(d.mjd.values[:,None])
 d['exp']=idx; d['seeing']=e.fwhm.values[idx]
 a=d[(v*86400<0.5)&(d.band==e['filter'].values[idx])].copy()
 a['ratio']=a.fwhm/a.seeing
 b=a[(a.mag.between(15,25))&(a.err.between(0.001,0.22))&(a.ratio.between(.64,1.5))&(a.bsemi>.5*a.asemi)&(a.raerr<0.25)&(a.decerr<0.25)]
 if verbose:
  print(name,len(d),len(a),len(b),b.mjd.nunique(),b.mjd.astype(int).nunique());print(b.groupby('band').mag.describe().round(1));print(b.groupby('mjd').size().sort_values().tail(4))
 return b
if __name__=='__main__':
 for f in sorted(base.glob('*.pkl.gz')):clean(f.name.split('.')[0],True)
