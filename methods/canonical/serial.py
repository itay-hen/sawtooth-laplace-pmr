from run import cases,run
from pathlib import Path
import json,subprocess, numpy as np
from stats import results
import csv,os
methods=['pmr','hen','opitz','trace','factor','cycle']
def calibrate():
 if hasattr(os,'sched_setaffinity'):os.sched_setaffinity(0,{min(os.sched_getaffinity(0))})
 Path('paired').mkdir(exist_ok=True)
 jobs=[]
 for i,(a,L,N,B,p,c) in enumerate(cases):
  for r in range(3):
   for method in methods:
    block={'pmr':15000,'hen':15000,'opitz':15000,'trace':10000,'factor':15000,'cycle':30000}[method]
    jobs.append((a,L,N,B,method,r,block,i))
 np.random.default_rng(8311).shuffle(jobs)
 for a,L,N,B,method,r,block,i in jobs:
  out=Path('paired')/(a+'_'+method+'_'+str(r)+'.txt')
  if out.exists():continue
  proc=subprocess.run(list(map(str,['./'+method,L,N,B,.6,.45,3829+18*i+r,20,block,.65 if method=='cycle' else 2])),capture_output=True,text=True,check=True)
  if method in ('hen','pmr','opitz'):
   x=np.array([[float(n) for n in line.split()[:9]] for line in proc.stdout.splitlines()])
   for other in ('hen','pmr','opitz'):
    f=out.with_name(f'{a}_{other}_{r}.txt')
    if f.exists():
     y=np.loadtxt(f,skiprows=1)[:,:9]
     assert abs(x-y).max()<1e-8, (out,f,abs(x-y).max())
  t=sum(float(line.split()[-1]) for line in proc.stdout.splitlines())
  out.write_text(str(t/(20*block))+'\n'+proc.stdout)
def analyze():
 rows=[]
 for i,(a,L,N,B,p,c) in enumerate(cases):
  ctimes={};v={};s={}
  for method in methods:
   t=np.array([float(Path(f'paired/{a}_{method}_{j}.txt').read_text().splitlines()[0]) for j in range(3)])
   ctimes[method]=np.median(t)
   d=results(a,'hen' if method=='opitz' else method);v[method]=d['v']*ctimes[method]/d['rate']*1.e6
   s[method]=d['bs']*ctimes[method]/d['rate']*1.e6
  print(a,L,N,B)
  for method in methods:
   if method=='opitz': continue  # calibration control only, no production estimates
   r=v[method][:2]/v['cycle'][:2];h=s[method][:2]/s['cycle'][:2]
   print(method,'us %.3f'%(ctimes[method]*1e6),'V',*['%.3g'%n for n in v[method][:2]], 'ratios',r.round(2),'alt',h.round(2))
   rows.append([a,L,N,B,method,1e6*ctimes[method],*v[method][:2],*r,*h])
 with open('calibrated.csv','w') as f:
  w=csv.writer(f,lineterminator="\n");w.writerow('case L N beta method us_per_attempt cost_m cost_density ratio_m ratio_density alt_ratio_m alt_ratio_density'.split());w.writerows(rows)
if __name__=='__main__':
 calibrate();analyze()
