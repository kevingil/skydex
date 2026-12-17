import pandas as pd,numpy as np,glob
from astropy.io import fits
from astropy.time import Time
from pathlib import Path
m=pd.read_csv('target/manifest.csv');p=pd.read_csv('target/photometry.csv')
a=pd.read_csv('target/predictions.csv')
k=m.drop_duplicates('tag').merge(p,on='tag')
z=k.merge(a,on='expnum')
z['utc']=Time(z.mid.values,format='mjd').utc.isot
z['lim5approx']=24-2.5*np.log10(5*z.err24_y)
z[['expnum','ccd','utc','band','predict_ra','predict_dec','position_sigma','excess','max_excess','lim5approx']].to_csv('target/new_nights.csv',index=False)
print(z[['utc','band','excess','lim5approx']].round(2))
d=pd.read_csv('checks/S011_exception13/des.csv');a=pd.read_csv('target/astrometry.csv');out=[]
for i,r in a.iterrows():
 dist=np.hypot((d.ra-r.ra)*np.cos(np.radians(r.dec)),d.dec-r.dec)*3600
 if dist.min()>1:continue
 other=m[m.tag.eq('L'+str(i))&m.expnum.ne(r.expnum)]
 out.append([i+1,d.coadd_object_id.iloc[dist.argmin()],dist.min(),p.other_at_des[i],p.ref_peak_to_des[i],p.excess[i],' '.join(other.utc_start.str[:10]),' '.join(other.des_sn.round(2).astype(str))])
pd.DataFrame(out,columns='site DES_ID offset ref_sn ref_offset difference other_dates other_scores'.split()).to_csv('target/persistence.csv',index=False)
print('stamps',len(m),m.expnum.nunique(),'exp')
s=pd.read_csv('summary/frames.csv')
print('original images',s.groupby('grid').usable.mean().round(3).to_dict())
print('catalog exps',pd.read_csv('summary/exposures.csv').exposure.nunique())
print('unique chip footprints',len(pd.read_csv('cache/S011_chips.csv')))
print('rms',np.sqrt((a.radial**2).mean()))
