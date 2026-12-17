import requests,sys
def eph(obj,start='2013-01-01',end='2023-01-01',step='30d',site='W84'):
 p={'COMMAND':obj,'CENTER':site,'EPHEM_TYPE':'OBSERVER','START_TIME':start,'STOP_TIME':end,'STEP_SIZE':step,'QUANTITIES':'1,9,19,20','CSV_FORMAT':'YES','ANG_FORMAT':'DEG','EXTRA_PREC':'YES','OBJ_DATA':'NO'}
 r=requests.get('https://ssd.jpl.nasa.gov/api/horizons.api',params=dict(format='text',**{k:"'"+v+"'" for k,v in p.items()}),timeout=60)
 return r.text
if __name__=='__main__':
 for obj in sys.argv[1:]:
  s=eph(obj);open(obj.replace(' ','_')+'.txt','w').write(s); print(obj,s.split('$$SOE')[-1][:180])
