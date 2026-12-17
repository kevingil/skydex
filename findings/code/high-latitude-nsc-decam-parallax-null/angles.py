from imagecheck import *
import json
dirs=list(Path('run').glob('*_direction.csv'))
a=pd.concat([pd.read_csv(p) for p in sorted(dirs)],ignore_index=True)
a['band']=pd.cut(a.distance,[100,500,1000,6000,100000],labels=[100,500,1000,6000]).astype(int)
a['selected6']=a.usable>=6
a['north']=a.field.str.startswith('N')
def report(columns):
 t=a.groupby(columns).agg(trials=('field','size'),six_usable=('selected6','sum'),four=('four_in_first12','sum'),six=('six_in_first12','sum'),fraction=('six_in_first12','mean'))
 return t.reset_index()
if __name__=='__main__':
 print(len(dirs),len(a));print(report(['band','north']).round(3).to_string(index=False))
 print(report('group').round(3).to_string(index=False))
 for grp in [['band','north','r'],['band','group'],['band','group','r']]:
  report(grp).to_csv('run/geometry_'+'_'.join(grp)+'.csv',index=False)
