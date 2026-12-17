import requests, pathlib, time,sys,concurrent.futures
def get(name,sql):
 path=pathlib.Path(name+'.csv')
 if path.exists():return path
 path.with_suffix('.sql').write_text(sql)
 t=time.time()
 r=requests.get('https://datalab.noirlab.edu/query/query',params={'sql':sql,'ofmt':'csv','async':'False','out':'','drop':'False'},headers={'X-DL-AuthToken':'anonymous.0.0.anon_access'},timeout=170)
 print(name, r.status_code, round(time.time()-t,1),len(r.content),r.content[:110],flush=True)
 if not r.ok or r.content[:5] in [b'Error',b'<!DOC']:return
 path.write_bytes(r.content)
 return path
if __name__=='__main__':
 qs={'meas2':'select * from nsc_dr2.meas limit 2','meas3':'select * from nsc_dr3.meas limit 2','nsc3':'select * from nsc_dr3.exposure limit 2','exp2':"select ra,dec,elat,glat,mjd,expnum,exptime,filter,fwhm,depth95,depth10sig,nmeas,exposure from nsc_dr2.exposure where abs(elat)>40 and abs(glat)>20 and exptime>=50 and fwhm<1.8 and filter in ('g','r','i','z') and instrument='c4d'"}
 with concurrent.futures.ThreadPoolExecutor(3) as pool:list(pool.map(lambda k:get(k,qs[k]),qs))
