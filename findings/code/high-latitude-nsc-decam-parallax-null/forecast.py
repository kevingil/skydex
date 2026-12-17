from tcut import *
def test(j):
 row=pd.read_csv(p/'predictions.csv').iloc[j]
 ra,dec=row.predict_ra,row.predict_dec
 tag='P'+str(j)
 try:
  d=cc(ra,dec,tag).merge(pd.read_csv('exp2.csv'))
  refs=reference(tag,ra,dec)
  sel=d[(d['filter']==row['filter'])&(d.margin>27)].copy()
  sel['priority']=sel.depth10sig-.45*sel.fwhm
  sel.loc[sel.expnum==row.expnum,'priority']=99
  sel=sel.sort_values('priority',ascending=False)
  sel=sel[~sel.expnum.isin(b.expnum)]
  sel=sel.drop_duplicates('expnum')
  sel.to_csv(p/(tag+'_epochs.csv'),index=False)
  for r in sel.iloc[:3].itertuples():
   try:extract(tag,r.expnum,r.ccd,ra,dec,r.band,refs)
   except Exception as ex:print(tag,r.expnum,ex,flush=True)
   time.sleep(1)
 except Exception as ex:print(tag,ex,flush=True)
if __name__=='__main__':
 with concurrent.futures.ThreadPoolExecutor(2) as pool:list(pool.map(test,[0,1,2,4,5,6,7]))
