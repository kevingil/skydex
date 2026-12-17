from forecast import *
def run(j):
 row=pd.read_csv(p/'predictions.csv').iloc[j]
 ra,dec=row.predict_ra,row.predict_dec
 tag='P'+str(j)
 d=cc(ra,dec,tag).merge(pd.read_csv('exp2.csv'))
 refs=reference(tag,ra,dec)
 sel=d[(d['filter']==row['filter'])&(d.margin>27)].copy()
 sel['priority']=sel.depth10sig-.45*sel.fwhm
 sel=sel[~sel.expnum.isin(b.expnum)].sort_values('priority',ascending=False).drop_duplicates('expnum')
 sel.to_csv(p/(tag+'_epochs.csv'),index=False)
 if row.expnum not in sel.expnum.values:return
 for r in pd.concat([sel[sel.expnum==row.expnum],sel[abs(sel.mjd-row.mjd)>2].iloc[:3]]).itertuples():
  try:extract(tag,r.expnum,r.ccd,ra,dec,r.band,refs)
  except Exception as ex:print(tag,r.expnum,ex,flush=True)
  time.sleep(1)
if __name__=='__main__':
 with concurrent.futures.ThreadPoolExecutor(2) as pool:list(pool.map(run,[3,8,9,10,11,12]))
