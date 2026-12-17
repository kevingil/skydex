"""From the directory of these scripts, run python replay.py STEP. See README.md."""
from pathlib import Path
import sys,os,subprocess,hashlib,time
import pandas as pd,requests
from dl import get
os.chdir(Path(__file__).resolve().parent)
os.environ['OPENBLAS_NUM_THREADS']='1'
for d in ('raw','summary','cache','deep','checks','target','run'):Path(d).mkdir(exist_ok=True)
def python(*args):subprocess.run([sys.executable,*map(str,args)],check=True)
def prepare():
 for name in ['link','fast','deepstack','stack']:
  flags=['-O3','-std=c++17','-march=native','-shared','-fPIC']
  if name!='link':flags+=['-ffast-math','-fopenmp-simd']
  subprocess.run(['g++',*flags,name+'.cpp','-o',('lib' if name=='stack' else '')+name+'.so'],check=True)
 for label in ['exp2','north','control','desrefs','Brefs']:
  assert get(label,Path(label+'.sql').read_text())
def catalog():
 from catalog import download
 from search import run
 for x in pd.read_csv('baseline/fields.csv').itertuples():
  if Path('run/'+x.field+'_rev.json').exists():continue
  download(x.field,x.ra,x.dec,x.r);run(x.field);time.sleep(8)
 download('Eris',25,-3.2,1.5);run('Eris')
 python('finalvet.py');python('anomaly.py');python('follow.py');python('s407.py')
 python('check_eris.py');python('erispix.py')
 python('orbits.py',*'N057 S041 N001 S009 N000 S057 S049 N033 N025 N049 S000 S033 S017 N009 N041 S001 N017 S025'.split())
def pixels():
 frames=pd.read_csv('baseline/frames.csv')
 for x in frames[frames.grid.isin(['real','close'])].itertuples():
  f=Path('raw')/x.file
  if not f.exists():
   r=requests.get(x.url,timeout=120);r.raise_for_status()
   assert hashlib.sha256(r.content).hexdigest()==x.sha256
   f.write_bytes(r.content);time.sleep(3)
 python('reduce.py');python('scores.py','real')
 for sign in [1,-1]:python('stack.py','real',sign)
 python('injection.py','fake',652913);python('near.py','close');python('near.py','planted',506147)
 python('imagecheck.py','fake','planted');python('finishdeep.py','pilots')
 frozen=Path('raw/deepopt.csv').read_bytes()
 python('deeppick.py')
 Path('raw/deepopt.csv').write_bytes(frozen)
 for c in 'N25 S21 N14 S14 S8 N8 S25 N26 N1'.split():
  python('deep.py',c,74000+int(c[1:])+100*(c[0]=='N'))
  if c=='S14':python('direct.py',c,'slowinj')
  python('finishdeep.py',c)
def target():
 assert list(pd.read_csv('run/S011_exception13.csv').id)==list(pd.read_csv('baseline/astrometry.csv').id)
 from orbits import chips
 chips('S011')
 for step in ('refine','tmeta','tcut','forecast','extraepoch','photo','auxiliary'):python(step+'.py')
def totals():
 python('aggregate.py');python('verifyfinal.py')
if __name__=='__main__':
 for arg in sys.argv[1:]:dict(prepare=prepare,catalog=catalog,pixels=pixels,target=target,totals=totals)[arg]()
