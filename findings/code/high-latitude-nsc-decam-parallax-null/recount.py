"""Recount the null from field, grid and planted-source ledgers. Offline."""
from pathlib import Path
import pandas as pd,numpy as np
base=Path(__file__).resolve().parent/'baseline'
def read(s):return pd.read_csv(base/(s+'.csv'))
f=read('fields');h=read('frames');g=read('grids');a=read('areas')
print('fields, selected detections, unique nominal square degrees',len(f),sum(f.nsel),sum(f.cap_deg2)+sum(a.deg2[~a.in_catalog_cone]))
print('images, exposures, detectors',len(h.drop_duplicates(['expnum','ccd'])),h.expnum.nunique(),h.ccd.nunique())
print(f.filter(regex='_(bound|five_plus|six_plus)$').sum())
print('unique five-position sets',read('extensions').assign(ids=lambda x:x.rows.apply(lambda r:tuple(sorted(r.split())))).drop_duplicates(['field','sign','ids']).groupby('sign').size())
print(g.groupby('lo')[['nominal_deg2','pos_peaks','rev_peaks','pos_passed','rev_passed']].sum())
print('additional aperture review',read('aperture_counts').groupby('sign').passed.sum())
q=read('final_mag').groupby('band')[['n','recovered']].sum()
print(q.assign(fraction=q.recovered/q.n))
print('above escape',read('equivalents').groupby('sign').fifth_arcsec.agg(['size','min']))
a=read('astrometry')
print('S011 days, RMS arcsec',a.mid.max()-a.mid.min(),np.sqrt(np.mean(a.dx**2+a.dy**2)))
assert f.pos_six_plus.sum()==0 and f.rev_six_plus.sum()==0
assert (q.recovered.values==read('final_bin').recovered.values).all()

t=read('injections')
for key,columns in [('bin',['band']),('direction',['group','band']),('mag',['band','r'])]:
 measures=t.groupby(columns).passed.agg(['size','sum'])
 stored=read('final_'+key).set_index(columns).loc[measures.index,['n','recovered']]
 assert np.array_equal(measures.values,stored.values)
print('Injection-tested areas by search interval',g[g.injected>0].groupby('lo').nominal_deg2.sum())
print('Exposure-weighted mean usable fraction by grid',h.groupby('grid').usable.mean())
print('Above-escape seeds and fifth hits',read('excess_counts').groupby('sign')[['size','sum']].sum())
print('Six-night model only',read('model_band_group').groupby('band')[['trials','six']].sum())
assert np.allclose(h.zp-24-2.5*np.log10(h.f24), h.band.map({'g':.46,'r':0.,'i':-.12}))
assert np.isclose((4*np.pi*np.sin(np.deg2rad(f.r)/2)**2*(180/np.pi)**2).sum(),f.cap_deg2.sum())
assert read('epochs').ndet.sum()==f.nsel.sum()
print('Checks passed')
