import os,subprocess,time,json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
# label, cells, excitations, beta t, pmr attempts per block, cycle attempts per block
cases=[('a',4,2,1,80000,40000),('b',4,4,2,80000,40000),('c',6,3,2,80000,40000),('d',6,3,4,120000,60000),('e',8,8,2,80000,40000),('f',16,16,2,100000,50000),('g',32,32,2,100000,50000),('h',64,64,2,80000,50000),('i',16,16,4,100000,60000)]
def run(job):
 label,L,N,B,ns,alg,seed,nb,par=job
 path=Path('data')/f'{label}_{alg}_{seed}'
 if path.with_suffix('.txt').exists():return
 args=['./'+alg,L,N,B,.6,.45,seed,nb,ns,par]
 with path.with_suffix('.tmp').open('w') as f, path.with_suffix('.log').open('w') as err:
  start=time.perf_counter()
  subprocess.run(list(map(str,args)),check=True,stdout=f,stderr=err)
  cost=time.perf_counter()-start
 path.with_suffix('.json').write_text(json.dumps({'args':args,'wall':cost}))
 path.with_suffix('.tmp').rename(path.with_suffix('.txt'))
def jobs():
 for j,(a,l,n,b,p,c) in enumerate(cases):
  for z in range(6):
   seed=579900+209*j+z
   yield a,l,n,b,p,'pmr',seed,80,2
   yield a,l,n,b,c,'cycle',seed+100000,80,.65
if __name__=='__main__':
 Path('data').mkdir(exist_ok=True)
 with ThreadPoolExecutor(7) as ex:list(ex.map(run,jobs()))
