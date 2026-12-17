from choose import *
p=Path('raw/mosaic.json')
if not p.exists():
 r=requests.get('https://www.legacysurvey.org/viewer/ccds/',params=dict(ralo=99.15,rahi=101.65,declo=-51.8,dechi=-50.15,layer='ls-dr10'),timeout=100);r.raise_for_status()
 p.write_bytes(r.content)
a=pd.read_csv('exp2.csv')
a=a[(a.mjd.between(57794,57799))&(a['filter']=='i')&(a.ra.between(100,101))].sort_values('mjd')
sel=[]
for t,n in [(57794,8),(57795,8),(57796,8),(57798,6)]:
 b=a[a.mjd.astype(int)==t].copy()
 b['score']=b.depth10sig-1.4*b.fwhm
 sel.extend(b.nlargest(n,'score').expnum.tolist())
rows=[]
d=axes(100.412,-50.974)
for c in json.loads(p.read_bytes())['polys']:
 cam,other=c['name'].split()
 num,ccd,band=other.split('-')
 if int(num) not in sel:continue
 v=np.array(c['radecs'])
 z=project(unit(*v.T)@d.T)
 rows.append([int(num),ccd,*z.mean(axis=0)])
f=pd.DataFrame(rows,columns='expnum ccd x y'.split()).merge(a).sort_values('mjd')
f.to_csv('raw/deepopt.csv',index=False)
print(len(rows),len(sel))
g=f.groupby('ccd').agg({'x':['mean','std'],'y':['mean','std'],'expnum':'size'})
print(g[g.expnum['size']>=29].round(1).head(32))
print(f.groupby(f.mjd.astype(int)).agg({'mjd':['min','max'],'depth10sig':'mean','fwhm':'mean'}))
