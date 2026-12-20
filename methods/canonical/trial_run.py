import sys,random,subprocess,os
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from launch import cases
J=(0,1,2,4,5,6,7,8)
policies=(0,1,2)
def tasks():
 for j in J:
  for p in policies:
   for r in range(16 if j in (6,8) else 12):
    yield j,p,r
def command(j,p,r,cal=False):
 L,N,B=cases[j]
 seed=11100000+10000*j+1000*p+r
 if cal:return ['./trial',L,N,B,seed+500,16,8192,p,0,64]
 return ['./trial',L,N,B,seed,80,65536 if j in [6,7,8] else 32768,p,2,64]
def execute(arg):
 name,cmd=arg;f=Path(name+'.dat')
 if f.exists():return
 z=subprocess.run(list(map(str,cmd)),text=True,capture_output=True,check=True)
 assert len(z.stdout.splitlines())==cmd[7 if cmd[0]=='./cycle' else 5]
 f.with_suffix('.log').write_text(' '.join(map(str,cmd))+'\n'+z.stderr)
 f.write_text(z.stdout)
def cycle_controls():
 for j in [6,8,10]:
  L,N,B=cases[j]
  for r in range(16):
   yield f'denom/{j}_cycle_{r+16}',['./cycle',L,N,B,14100000+j*100+r,120,150000,.65]
def long_job(task):
 j,p,r=task
 return f'factorial/{j}_{p}_{r}',command(j,p,r)
def calibration():
 Path('serial_new').mkdir(exist_ok=True)
 os.sched_setaffinity(0,{min(os.sched_getaffinity(0))})
 t=[]
 for j in J:
  for r in range(5):
   for p in policies:
    for m in (0,1,2):
     a=command(j,p,r,True);a[8]=m
     t.append((f'serial_new/{j}_{p}_{r}_{m}',a))
    if p==0:
     a=command(j,p,r,True);a[9]=16
     t.append((f'serial_new/{j}_{p}_{r}_16',a))
 random.Random(238618).shuffle(t)
 for a in t:execute(a)
if __name__=='__main__':
 if sys.argv[1]=='cal':calibration()
 else:
  for d in ['factorial','denom']:Path(d).mkdir(exist_ok=True)
  jobs=[long_job(v) for v in tasks()]
  for name,c in cycle_controls():
   c[4:4]=[.6,.45]
   jobs.append((name,c))
  random.Random(3175).shuffle(jobs)
  with ThreadPoolExecutor(8) as pool:list(pool.map(execute,jobs))
